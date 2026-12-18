use super::{Pair, model::Scheme};
use std::{ffi::c_void, ptr::NonNull, slice};

pub(super) const SCORE: i32 = 1;
pub(super) const RIGHT: i32 = 2;
pub(super) const APPROX: i32 = 8;
pub(super) const EXT: i32 = 64;
pub(super) const REV: i32 = 128;

#[derive(Clone, Copy, Debug)]
pub(super) struct Params {
    pub w: i32,
    pub z: i32,
    pub bonus: i32,
    pub flags: i32,
}
pub(super) const EXACT: Params = Params { w: -1, z: -1, bonus: -1, flags: 0 };

impl Params {
    // Bound arithmetic and allocation before entering the native kernels.
    pub(super) fn limit(self, n: usize, m: usize, path: bool) -> Option<&'static str> {
        let short = n.min(m);
        if short == 0 || n + m > 1_000_000 {
            return Some("input-length");
        }
        let w = if self.w < 0 { n.max(m) } else { self.w as usize };
        let cells = (n * m).min((2 * w + 1) * short);
        let bytes = (n + m - 1) * (16 * (short.min(w + 1).div_ceil(16) + 1) + 8);
        if path && bytes > 224 * 1024 * 1024 {
            Some("trace-budget")
        } else if cells > 110_000_000 {
            Some("cell-budget")
        } else {
            None
        }
    }
}

unsafe extern "C" {
    fn bf_ksw_new(pooled: i32, scheme: *const i32) -> *mut c_void;
    fn bf_ksw_free(ws: *mut c_void);
    fn bf_ksw_run(
        ws: *mut c_void,
        n: i32,
        q: *const u8,
        m: i32,
        t: *const u8,
        w: i32,
        z: i32,
        bonus: i32,
        flags: i32,
    ) -> i32;
    fn bf_ksw_local(ws: *mut c_void, n: i32, q: *const u8, m: i32, t: *const u8) -> i32;
    fn bf_ksw_result(ws: *const c_void, fields: *mut i32) -> *const u32;
}

pub(super) struct Ksw(NonNull<c_void>);

impl Ksw {
    pub fn new(s: Scheme, pooled: bool) -> Self {
        // SAFETY: native.c copies seven integers and owns all retained state.
        Self(NonNull::new(unsafe { bf_ksw_new(pooled.into(), s.0.as_ptr()) }).unwrap())
    }
    pub fn run(&mut self, p: &Pair, cfg: Params) -> i32 {
        let (q, t) = p.encoded.split_at(p.query.len());
        self.run_encoded(q, t, cfg)
    }
    pub(super) fn run_encoded(&mut self, q: &[u8], t: &[u8], cfg: Params) -> i32 {
        // SAFETY: Both callers supply bounded nt4 slices from Pair::encode; the exclusive workspace
        // outlives the call, which never keeps either sequence pointer.
        unsafe {
            bf_ksw_run(
                self.0.as_ptr(),
                q.len() as i32,
                q.as_ptr(),
                t.len() as i32,
                t.as_ptr(),
                cfg.w,
                cfg.z,
                cfg.bonus,
                cfg.flags,
            )
        }
    }
    pub fn local(&mut self, p: &Pair) -> i32 {
        let (q, t) = p.encoded.split_at(p.query.len());
        // SAFETY: same bounded nt4 buffers as run; profile is freed before returning.
        unsafe { bf_ksw_local(self.0.as_ptr(), q.len() as i32, q.as_ptr(), t.len() as i32, t.as_ptr()) }
    }
    pub fn result(&self) -> ResultView<'_> {
        let mut fields = [0; 9];
        // SAFETY: nine ints; the CIGAR borrow prevents running or freeing the workspace.
        let ptr = unsafe { bf_ksw_result(self.0.as_ptr(), fields.as_mut_ptr()) };
        let n = usize::try_from(fields[8]).unwrap();
        let cigar = if n == 0 { &[] } else { unsafe { slice::from_raw_parts(ptr, n) } };
        ResultView { fields: fields[..8].try_into().unwrap(), cigar }
    }
}

impl Drop for Ksw {
    fn drop(&mut self) {
        // SAFETY: the unique handle returned by bf_ksw_new is freed once.
        unsafe { bf_ksw_free(self.0.as_ptr()) }
    }
}

pub(super) struct ResultView<'a> {
    pub fields: [i32; 8],
    pub cigar: &'a [u32],
}

impl ResultView<'_> {
    pub fn endpoint(&self, p: &Pair, cfg: Params) -> (usize, usize, i32) {
        let [score, dropped, max, mq, mt, mqe, mqe_t, reach] = self.fields;
        if dropped == 0 && cfg.flags & EXT == 0 {
            (p.query.len(), p.target.len(), score)
        } else if reach != 0 {
            (p.query.len(), (mqe_t + 1) as usize, mqe)
        } else {
            ((mq + 1) as usize, (mt + 1) as usize, max)
        }
    }
    pub fn replay(&self, p: &Pair, cfg: Params) -> Option<i32> {
        let (i, j, _) = self.endpoint(p, cfg);
        let (q, t) = (p.query.get(..i)?, p.target.get(..j)?);
        let words = self.cigar.iter().copied();
        if cfg.flags & REV != 0 { p.scheme.replay(q, t, words.rev()) } else { p.scheme.replay(q, t, words) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ksw2::model::{DUAL, SINGLE};

    // Narrow bands can return a complete CIGAR with a score it doesn't earn.
    // Only the unbanded recovery is required to equal the scalar optimum.
    #[test]
    fn narrow_band_recovery_against_scalar() {
        use crate::ksw2::inputs::synthetic;
        use crate::workload::HELD_OUT;
        for (n, kind, seed) in
            [(1000, "structural", HELD_OUT[0]), (2000, "cluster", HELD_OUT[0]), (10000, "mixed", 0)]
        {
            let mut found = false;
            synthetic(n, |g| {
                if g.kind != kind
                    || g.seed != seed
                    || !g.scheme().dual()
                    || (kind == "mixed" && g.rate != 3000)
                {
                    return Ok(());
                }
                found = true;
                let p = &g.inputs[0];
                let optimum = DUAL.oracle(&p.query, &p.target).global;
                // A complete path in a speculative band can still miss the
                // optimum. Check cost, replay and both neighboring cutoffs.
                let mut engine = crate::ksw2::engine::Job::Bitfront.engine(&g, true, true);
                for path in [false, true] {
                    assert_eq!(engine.run::<true>(crate::ksw2::engine::Job::Bitfront, path, p), optimum);
                }
                let mut aligner = DUAL.bitfront();
                let (q, t) = (&p.query, &p.target);
                let mode = bitfront::affine::Mode::Global;
                let cost = DUAL.cost(p.total(), optimum) as usize;
                let hit = aligner.align(q, t, mode).unwrap();
                assert_eq!(hit.score, cost);
                assert_eq!(aligner.score_at_most(q, t, mode, cost - 1), Ok(None));
                assert_eq!(aligner.align_at_most(q, t, mode, cost - 1), Ok(None));
                for k in [cost, cost + 1] {
                    assert_eq!(aligner.score_at_most(q, t, mode, k), Ok(Some(cost)));
                    assert_eq!(aligner.align_at_most(q, t, mode, k).unwrap().as_ref(), Some(&hit));
                }
                for pooled in [true, false] {
                    let mut a = Ksw::new(DUAL, pooled);
                    for w in [32, 64, -1] {
                        for flags in [APPROX, 0] {
                            let cfg = Params { w, flags, ..EXACT };
                            let score = a.run(p, cfg);
                            let v = a.result();
                            let replay = v.replay(p, cfg).expect("CIGAR must consume both inputs");
                            let mut drift = 0_i32;
                            let max_drift = v.cigar.iter().map(|word| {
                                let len = (word >> 4) as i32;
                                drift += match word & 15 { 1 => len, 2 => -len, _ => 0 };
                                drift.abs()
                            }).max().unwrap();
                            println!("band-audit,{kind},{n},{pooled},{w},{flags},{score},{replay},{optimum},{max_drift}");
                            assert!(replay <= optimum);
                            if w == -1 {
                                assert_eq!((score,replay), (optimum,optimum));
                            }
                        }
                    }
                }
                Ok(())
            }).unwrap();
            assert!(found);
        }
    }

    // The timing panel won't allocate a multi-GiB unbanded traceback.
    // An untimed, linear-memory control can still certify the maximum.
    #[test]
    #[ignore = "30 billion cells; run explicitly in release mode for the full panel"]
    fn large_extension_control() {
        let mut a = Ksw::new(DUAL, true);
        for n in [20000, 50000] {
            super::super::inputs::synthetic(n, |g| {
                if !g.scheme().dual() || g.events > 1600 {
                    return Ok(());
                }
                let p = &g.inputs[0];
                assert!(p.cells() <= 2_510_000_000);
                a.run(p, Params { flags: SCORE, ..EXACT });
                let best = a.result().fields[2];
                let cfg = Params { w: 751, z: 400, bonus: -1, flags: EXT };
                a.run(p, cfg);
                let v = a.result();
                let (i, j, score) = v.endpoint(p, cfg);
                assert_eq!(v.replay(p, cfg), Some(score));
                assert_eq!(score, best, "n={n} seed={} rate={}", g.seed, g.rate);
                println!("extension-audit,{n},{},{},{i},{j},{score},{best}", g.rate, g.seed);
                Ok(())
            })
            .unwrap();
        }
    }

    #[test]
    fn reuse_across_score_trace_rev_drop_and_query_end_bonus() {
        for scheme in [SINGLE, DUAL, Scheme([1, 4, 6, 2, 26, 1, 1])] {
            let mut a = Ksw::new(scheme, true);
            for (q, t) in [
                (&b"ACTTGAA"[..], &b"ACGAA"[..]),
                (b"ACN", b"ACN"),
                (b"TT", b"GG"),
                (b"ATACG", b"ATACCAAAAA"),
            ] {
                let p = Pair::new(q.to_vec(), t.to_vec(), scheme);
                let opt = scheme.oracle(q, t);
                assert_eq!(a.run(&p, Params { flags: SCORE, ..EXACT }), opt.global);
                assert!(a.result().cigar.is_empty());
                for flags in [0, RIGHT | REV, EXT, EXT | RIGHT | REV] {
                    let cfg = Params { flags, bonus: 10, ..EXACT };
                    a.run(&p, cfg);
                    let v = a.result();
                    let score = if flags & EXT == 0 {
                        opt.global
                    } else if opt.query_end + 10 > opt.best {
                        opt.query_end
                    } else {
                        opt.best
                    };
                    assert_eq!(v.endpoint(&p, cfg).2, score);
                    assert_eq!(v.replay(&p, cfg), Some(score));
                }
            }
            let mut q = vec![b'A'; 200];
            q[50..].fill(b'C');
            let p = Pair::new(q, vec![b'A'; 200], scheme);
            let cfg = Params { z: 10, ..EXACT };
            a.run(&p, cfg);
            assert_eq!(a.result().fields[1], 1);
            assert_eq!(a.result().replay(&p, cfg), Some(50 * scheme.0[0]));
        }
    }
}
