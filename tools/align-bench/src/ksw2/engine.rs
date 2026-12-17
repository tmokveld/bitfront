use super::{
    Group, Pair,
    inputs::mapper,
    native::{EXACT, EXT, Ksw, Params, SCORE},
};
use bitfront::{
    Op,
    affine::{Aligner, Mode},
};
use rust_wfa2::aligner::{AlignmentStatus, WFAligner};
use std::hint::black_box;

#[derive(Clone, Copy)]
pub(super) enum Job {
    Bitfront,
    Bridge,
    Encode,
    Wfa,
    Native(&'static str, Params),
    Captured,
}

impl Job {
    pub fn name(self) -> &'static str {
        match self {
            Self::Bitfront => "bf",
            Self::Bridge => "bridge",
            Self::Encode => "encode",
            Self::Wfa => "wfa",
            Self::Native(name, _) => name,
            Self::Captured => "captured",
        }
    }
    pub fn params(self, p: &Pair, path: bool) -> Params {
        match self {
            Self::Captured => p.capture.as_ref().unwrap().cfg,
            Self::Native("uncut", cfg) if p.capture.is_some() => {
                let actual = p.capture.as_ref().unwrap().cfg;
                Params { flags: actual.flags, bonus: actual.bonus, ..cfg }
            }
            Self::Native(_, mut cfg) => {
                if !path {
                    cfg.flags |= SCORE;
                }
                cfg
            }
            _ => EXACT,
        }
    }
    pub fn key(self) -> String {
        let band = match self {
            Self::Native(_, cfg) => cfg.w,
            _ => -1,
        };
        format!("{},{band}", self.name())
    }
    pub fn engine(self, g: &Group, path: bool, pooled: bool) -> Engine {
        let s = g.scheme();
        match self {
            Self::Captured if g.local() => Engine::Striped(Ksw::new(s, pooled)),
            Self::Bitfront if g.local() => {
                let [a, b, o, e, _, _, _] = s.0.map(|v| v as usize);
                Engine::Local(bitfront::local::Aligner::new(a, b, o, e).unwrap())
            }
            Self::Bitfront | Self::Bridge => {
                Engine::Bf(s.bitfront(), matches!(self, Self::Bridge).then(Vec::new))
            }
            Self::Wfa => Engine::Wfa(s.wfa(path, g.bin.ends_with(":high-cost") || g.events > 500)),
            Self::Encode => Engine::Encode(Vec::new()),
            Self::Native(..) | Self::Captured => Engine::Ksw(Ksw::new(s, pooled)),
        }
    }

    // Admission is deterministic, not a timeout inferred from missing output.
    pub fn limit(self, g: &Group, path: bool) -> Option<&'static str> {
        match self {
            Self::Bitfront | Self::Bridge | Self::Wfa => {
                if g.bin.ends_with(":N") {
                    return Some("alphabet");
                }
                if g.length > 10000 && g.events > 1600 {
                    return Some("wavefront-budget");
                }
            }
            Self::Native(_, cfg) => {
                for p in &g.inputs {
                    let short = p.query.len().min(p.target.len());
                    let w = if cfg.w < 0 { short } else { cfg.w as usize };
                    let cells = p.cells().min((2 * w + 1) * short);
                    let bytes = (p.total() - 1) * (16 * (short.min(w + 1).div_ceil(16) + 1) + 8);
                    if path && bytes > 224 * 1024 * 1024 {
                        return Some("trace-budget");
                    }
                    if cells > 110_000_000 {
                        return Some("cell-budget");
                    }
                    if g.length > 10000 && g.events > 1600 {
                        return Some("no-reference");
                    }
                }
            }
            // The mapper has already limited the area of actual calls to 100M cells.
            Self::Captured => assert!(g.inputs.iter().all(|p| p.cells() <= 100_000_000)),
            Self::Encode => (),
        }
        None
    }
}

pub(super) fn jobs(g: &Group, path: bool) -> Vec<Job> {
    use Job::*;
    if g.local() {
        return vec![Captured, Bitfront];
    }
    if g.real() && !g.global() {
        return vec![Captured, Native("uncut", Params { flags: EXT, ..EXACT })];
    }
    let mut jobs = vec![Bitfront, Native("ksw", EXACT), Wfa];
    if g.real() {
        jobs.extend([Captured, Bridge, Encode]);
    } else if path && g.scheme().dual() {
        jobs.push(Encode);
        for w in [32, 64, 128, 151, 256, 512, 751, 30001] {
            jobs.push(Native("mapper", mapper(w)));
        }
        jobs.push(Native("zdrop", Params { w: 30001, z: 400, ..EXACT }));
        jobs.push(Native("extension", Params { w: 751, z: 400, flags: EXT, ..EXACT }));
        jobs.push(Native("uncut", Params { flags: EXT, ..EXACT }));
    }
    jobs
}

pub(super) enum Engine {
    Local(bitfront::local::Aligner),
    Striped(Ksw),
    Bf(Aligner, Option<Vec<u32>>),
    Wfa(WFAligner),
    Ksw(Ksw),
    Encode(Vec<u8>),
}

fn op_code(op: Op) -> u32 {
    match op {
        Op::Match => 7,
        Op::Mismatch => 8,
        Op::Insert => 1,
        Op::Delete => 2,
    }
}

impl Engine {
    // Validation is monomorphized away from timing and heap measurements. No
    // transformation is needed on the timed BF cost except in the bridge row.
    pub fn run<const CHECK: bool>(&mut self, job: Job, path: bool, p: &Pair) -> i32 {
        let p = black_box(p);
        let s = p.scheme;
        let (q, t) = (p.query.as_slice(), p.target.as_slice());
        match self {
            Self::Bf(a, packed) => {
                if !path {
                    let cost = black_box(a.score(q, t, Mode::Global).unwrap()) as i32;
                    return if CHECK { s.similarity(p.total(), cost) } else { cost };
                }
                let hit = black_box(a.align(q, t, Mode::Global).unwrap());
                let cost = hit.score as i32;
                if CHECK {
                    assert_eq!(hit.query, 0..q.len());
                    assert_eq!(hit.target, 0..t.len());
                    let words = hit.runs.iter().map(|r| (r.len as u32) << 4 | op_code(r.op));
                    assert_eq!(s.replay(q, t, words), Some(s.similarity(p.total(), cost)));
                }
                if let Some(out) = packed {
                    out.clear();
                    for r in &hit.runs {
                        let op = if matches!(r.op, Op::Match | Op::Mismatch) { 0 } else { op_code(r.op) };
                        let len = (r.len as u32) << 4;
                        if let Some(last) = out.last_mut().filter(|v| **v & 15 == op) {
                            *last += len;
                        } else {
                            out.push(len | op);
                        }
                    }
                    black_box(&out);
                    let score = s.similarity(p.total(), cost);
                    if CHECK {
                        assert_eq!(s.replay(q, t, out.iter().copied()), Some(score));
                    }
                    score
                } else if CHECK {
                    s.similarity(p.total(), cost)
                } else {
                    cost
                }
            }
            Self::Wfa(a) => {
                assert_eq!(a.align_end_to_end(q, t).status, AlignmentStatus::StatusAlgCompleted);
                let cost = black_box(-a.score());
                if path {
                    let cigar = black_box(a.sam_packed_cigar(true));
                    if CHECK {
                        assert_eq!(s.replay(q, t, cigar), Some(s.similarity(p.total(), cost)));
                    }
                }
                if CHECK { s.similarity(p.total(), cost) } else { cost }
            }
            Self::Striped(a) => black_box(a.local(p)),
            Self::Local(a) => black_box(a.score(q, t).unwrap()) as i32,
            Self::Ksw(a) => black_box(a.run(p, job.params(p, path))),
            Self::Encode(out) => {
                Pair::encode(q, t, out);
                black_box(&out);
                0
            }
        }
    }
}
