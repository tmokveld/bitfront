//! Replace an overcharged substitution for scores and locations only.

use super::{Gap, Scoring};
use crate::affine::gcd;

impl<const N: usize> Scoring<N> {
    // In either orientation and at any fixed endpoints a mismatch can be
    // replaced by two opposing length-one gaps. Combining adjacent gaps
    // cannot increase their price. Lowering the mismatch to this sum thus
    // preserves the minimum at every endpoint, including free ends.
    pub(super) fn reprice(self, limit: usize) -> Option<(Self, usize)> {
        let price = self.gaps.iter().filter_map(|g| g.cost(1)).min()?.checked_mul(2)?;
        if price >= self.mismatch { return None; }
        // Removing an odd or coprime penalty can expose a new common unit.
        // Every reachable price is divisible by it, so round the inclusive
        // cap down. Multiplying a successful score back stays within limit.
        let unit = self.gaps.iter().fold(price, |d, g| gcd(d, gcd(g.open, g.extend)));
        let gaps = self.gaps.map(|g| Gap { open: g.open / unit, extend: g.extend / unit });
        Some((Self::new(price / unit, gaps, limit / unit), unit))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::affine::{Mode, tests::oracle::{Costs, optimum}};

    #[test]
    fn only_strictly_dominated_substitutions_change_the_score_unit() {
        let gaps = [Gap { open: 120, extend: 20 }, Gap { open: 0, extend: 40 }];
        for x in [79, 80] {
            assert!(Scoring::new(x, gaps, usize::MAX).reprice(200).is_none());
        }
        let model = Scoring::new(81, gaps, usize::MAX);
        for k in [0, 19, 20, 21, 79, 80, 81, usize::MAX] {
            let (new, unit) = model.reprice(k).unwrap();
            assert_eq!((unit, new.mismatch, new.min_extend), (20, 4, 1));
            assert_eq!((new.gaps[0].open, new.gaps[1].extend, new.limit), (6, 2, k / unit));
        }
        for open in [usize::MAX / 2, usize::MAX] {
            let expensive = [Gap { open, extend: 1 }];
            assert!(Scoring::new(usize::MAX, expensive, usize::MAX).reprice(100).is_none());
        }
    }

    #[test]
    fn overcharged_substitutions_keep_free_end_ties_and_real_trace_prices() {
        let modes = [Mode::Global, Mode::Prefix, Mode::Suffix, Mode::Infix, Mode::EndsFree {
            query_prefix: 1, query_suffix: 4, target_prefix: 3, target_suffix: 2,
        }];
        let q = b"aaaaabcccccccccccddeeeaaa";
        let t = b"ddeeeaaaaaceeeaaabcccccccccccdde";
        for costs in [
            Costs { mismatch: 131, gaps: &[(12, 2), (0, 4)] },
            Costs { mismatch: 81, gaps: &[(120, 20), (0, 40)] },
            Costs { mismatch: usize::MAX, gaps: &[(4, 2)] },
        ] {
            let mut aligner = costs.aligner();
            for mode in modes {
                for (q, t) in [(q.as_slice(), t.as_slice()), (t.as_slice(), q.as_slice())] {
                    let want = optimum(q, t, mode, costs).unwrap();
                    let d = want.score;
                    for k in [usize::MAX, d.saturating_sub(1), d, d + 1, 1] {
                        assert_eq!(aligner.score_at_most(q, t, mode, k), Ok((k >= d).then_some(d)));
                        assert_eq!(aligner.locate_at_most(q, t, mode, k), Ok((k >= d).then(|| want.clone())));
                    }
                    let traced = aligner.align(q, t, mode).unwrap();
                    assert_eq!(traced.score, d);
                    assert_eq!((traced.query.end, traced.target.end), (want.query.end, want.target.end));
                    assert!(traced.runs.iter().all(|run| run.op != crate::Op::Mismatch));
                }
            }
        }
    }
}
