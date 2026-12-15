//! Single-pair Smith–Waterman calls. Both libraries accept encoded sequences;
//! charge encoding to each call, just like construction of the SSW profile.

use std::hint::black_box;

unsafe extern "C" {
    #[cfg(feature = "seqan3")]
    fn bf_seqan3(q: *const u8, n: usize, t: *const u8, m: usize, costs: *const i32, trace: bool, verify: bool) -> i32;
    #[cfg(feature = "ssw")]
    fn bf_ssw(q: *const u8, n: usize, t: *const u8, m: usize, costs: *const i32, trace: bool, verify: bool) -> i32;
}

#[derive(Clone, Copy, Debug)]
pub(super) enum Kernel {
    #[cfg(feature = "seqan3")]
    SeqAn3,
    #[cfg(feature = "ssw")]
    Ssw,
}

impl Kernel {
    pub fn run(self, q: &[u8], t: &[u8], costs: [usize; 6], trace: bool, expected: Option<usize>) {
        let [r, b, o, e, _, _] = costs;
        let run = match self {
            #[cfg(feature = "seqan3")]
            Self::SeqAn3 => {
                assert!(q.len() + t.len() <= i32::MAX as usize / r.max(b).max(o + e), "SeqAn3 score limit exceeded");
                bf_seqan3
            }
            #[cfg(feature = "ssw")]
            Self::Ssw => {
                assert!(r.max(b) <= i8::MAX as usize && o + e <= u8::MAX as usize,
                    "SSW needs signed byte substitutions and unsigned byte gap costs");
                assert!(!q.is_empty() && !t.is_empty() && q.len().max(t.len()) <= i16::MAX as usize
                    && q.len().min(t.len()) * r <= i16::MAX as usize, "SSW 16-bit panel limit exceeded");
                bf_ssw
            }
        };
        let costs = [r, b, o, e].map(|c| c as i32);
        // SAFETY: the byte slices and four costs live through the call. Neither
        // library retains input pointers after the native result is destroyed.
        let score = unsafe {
            run(q.as_ptr(), q.len(), t.as_ptr(), t.len(), costs.as_ptr(), trace, expected.is_some())
        };
        assert!(black_box(score) >= 0, "{self:?} failed or returned an invalid path on {}x{}", q.len(), t.len());
        if let Some(want) = expected {
            assert_eq!(score as usize, want, "{self:?} on {}x{}, trace={trace}", q.len(), t.len());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::local::oracle::{affine_score, single_piece};

    #[test]
    fn zero_score_distinct_flanks_and_internal_gap() {
        let costs = [2, 6, 5, 3];
        for kernel in [
            #[cfg(feature = "seqan3")]
            Kernel::SeqAn3,
            #[cfg(feature = "ssw")]
            Kernel::Ssw,
        ] {
            for (q, t) in [(b"AAAA".as_slice(), b"TTTT".as_slice()),
                (b"XXXAAAAAACCGGGGGGXX", b"YAAAAAAGGGGGGYYY")]
            {
                let want = affine_score::<false>(q, t, costs) as usize;
                for trace in [false, true] {
                    kernel.run(q, t, single_piece(costs), trace, Some(want));
                    kernel.run(t, q, single_piece(costs), trace, Some(want));
                }
            }
        }
    }
}
