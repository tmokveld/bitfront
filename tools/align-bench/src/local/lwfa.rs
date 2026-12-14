//! The published kernels produce one byte per column, including both
//! pairs of clipped ends. Decode that representation only for validation.

use std::{ffi::c_void, hint::black_box, ptr::NonNull, slice};

pub(super) const COSTS: [usize; 4] = [2, 6, 5, 3];

unsafe extern "C" {
    fn bf_lwfa_new(bidirectional: bool) -> *mut c_void;
    fn bf_lwfa_free(workspace: *mut c_void);
    fn bf_lwfa_run(
        workspace: *mut c_void, query: *const u8, n: i32, target: *const u8, m: i32,
        trace: bool, path: *mut *const u8, length: *mut usize,
    ) -> i32;
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kernel { Score, Path, Bidirectional }

pub(super) struct Aligner {
    raw: NonNull<c_void>,
    kernel: Kernel,
}

impl Aligner {
    pub fn new(kernel: Kernel) -> Self {
        // SAFETY: the C++ constructor transfers sole ownership to this value.
        let raw = unsafe { bf_lwfa_new(kernel == Kernel::Bidirectional) };
        Self { raw: NonNull::new(raw).unwrap(), kernel }
    }

    pub fn run(&mut self, q: &[u8], t: &[u8], expected: Option<usize>) {
        // Front indexes the concatenated wave history with signed int32_t.
        // There are at most 2*(n+m) score rows of at most n+m+1 diagonals.
        assert!(q.len() + t.len() <= 32_767, "lWFA needs combined length <= 32767");
        let (mut path, mut len) = (std::ptr::null(), 0);
        let trace = self.kernel != Kernel::Score;
        // SAFETY: the inputs outlive the call, the workspace is exclusive,
        // and both output arguments are writable for their declared types.
        let score = unsafe {
            bf_lwfa_run(self.raw.as_ptr(), q.as_ptr(), q.len() as i32, t.as_ptr(), t.len() as i32,
                trace, &mut path, &mut len)
        };
        black_box((score, path, len));
        if let Some(want) = expected {
            assert_eq!(score, want as i32, "{:?} on {}x{}", self.kernel, q.len(), t.len());
            if trace {
                assert!(!path.is_null() && len <= q.len() + t.len());
                // SAFETY: the workspace owns this string until the next call.
                replay(q, t, unsafe { slice::from_raw_parts(path, len) }, want);
            }
        }
    }
}

impl Drop for Aligner {
    fn drop(&mut self) {
        // SAFETY: raw was returned by bf_lwfa_new and has not been freed.
        unsafe { bf_lwfa_free(self.raw.as_ptr()) }
    }
}

fn replay(q: &[u8], t: &[u8], path: &[u8], expected: usize) {
    let [reward, mismatch, open, extend] = COSTS.map(|v| v as i64);
    let (mut i, mut j, mut score) = (0, 0, 0);
    let (mut started, mut finished) = (false, false);
    let mut previous = 0;
    for &op in path {
        if matches!(op, b'S' | b'N') {
            finished = started;
        } else {
            assert!(!finished, "interior clipping");
            started = true;
            match op {
                b'M' => score += if q[i] == t[j] { reward } else { -mismatch },
                b'I' | b'D' => score -= extend + if previous != op { open } else { 0 },
                _ => panic!("unknown upstream path byte {op}"),
            }
        }
        if matches!(op, b'M' | b'I' | b'S') { i += 1; }
        if matches!(op, b'M' | b'D' | b'N') { j += 1; }
        previous = op;
    }
    assert_eq!((i, j, score), (q.len(), t.len(), expected as i64));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fresh_tables_on_unequal_lengths_and_reused_gap_paths() {
        for k in [Kernel::Score, Kernel::Path, Kernel::Bidirectional] {
            for (q, t) in [(b"A".as_slice(), b"TTTTT".as_slice()), (b"TTTTT", b"A")] {
                let mut a = Aligner::new(k);
                a.run(q, t, Some(0));
                a.run(b"xxABCDEFGHIJKL!", b"_ABCDEF?GHIJKL__", Some(16));
                a.run(t, q, Some(0));
            }
        }
    }
}
