//! Replace an overcharged substitution for scores and locations only.

use super::{Band, Gap, Scoring, Search};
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

    // Count each repriced mismatch as two one-byte gaps. With one family
    // b paid gap bytes cost b * extend plus 1..=b openings. Through
    // h = floor(extend / 2) bytes there are at most h(h+1)/2 positive
    // prices. The dense guard bounds extend by 32.
    // Free clips cost zero and do not add price levels. Limit the extra
    // row width to half the trial radius. For each root reserve half
    // that nominal radius for edits beyond its nearest end. Apply the
    // same estimate in reverse, since location can need both searches.
    pub(super) fn sparse_prefix(self, search: &Search<'_>, pad: usize) -> Option<Self> {
        if N != 1 { return None; }
        let radius = self.min_extend / 2;
        let through = self.min_extend * radius;
        let span = |edge: Band| edge.hi.abs_diff(edge.lo) as usize;
        let width = span(search.starts).max(span(search.ends));
        if width == 0 {
            // For fixed ends compare with the dense meeting threshold.
            if through < 4 * pad { return None; }
        } else {
            // At radius eight and above, at most 9/32 of the positive
            // prices are reachable. Before clipping to the caller's
            // limit the horizon spans two full dense lags (16 * 8 >= 2 * 64).
            // The largest nearest-edge displacement in either direction
            // occurs at a pair of corresponding interval endpoints.
            let left = search.starts.lo.abs_diff(search.ends.lo) as usize;
            let right = search.starts.hi.abs_diff(search.ends.hi) as usize;
            if radius < 8 || width.max(left).max(right) > radius / 2 { return None; }
        }
        let limit = through.min(self.limit);
        // Keep the caller's roots and first reach. Their full-limit band
        // includes every root that could finish at the reduced price.
        // Intersect only to decide whether to try, never to rebase
        // that saved reach or discard a tied endpoint.
        let roots = search.starts.intersect(search.feasible(limit / self.min_extend));
        (roots.lo <= roots.hi).then_some(Self { limit, ..self })
    }
}

#[cfg(test)]
mod tests {
    use super::super::dense;
    use super::*;
    use crate::affine::{Mode, tests::oracle::{Costs, check, optimum}};

    #[test]
    fn sparse_prefix_preserves_repriced_hits_misses_and_restarts() {
        let q: Vec<_> = (0..11).collect();
        let mut nearby = q.clone();
        for i in [0, 5, 10] { nearby[i] = 255; }
        for unit in [1, 3] {
            let model = Scoring::new(157, [Gap { open: unit, extend: 24 * unit }], usize::MAX);
            let (trial, scale) = model.reprice(500 * unit).unwrap();
            assert_eq!(scale, unit);
            let costs = Costs { mismatch: 157, gaps: &[(unit, 24 * unit)] };
            let mut aligner = costs.aligner();
            // Alternate a sparse hit and a miss requiring wider score rows.
            for t in [&nearby[..], &[255; 11], &nearby[..]] {
                let search = Search::new(&q, t, Mode::Global).unwrap();
                let pad = dense::guard(&trial, &search, trial.limit).unwrap();
                let prefix = trial.sparse_prefix(&search, pad).unwrap().limit * unit;
                let free = Search::new(&q, t, Mode::Prefix).unwrap();
                assert!(trial.sparse_prefix(&free, pad).is_none());
                let want = optimum(&q, t, Mode::Global, costs).unwrap();
                let d = want.score;
                assert_eq!(d <= prefix, t == nearby);
                for k in [d - 1, d, d + 1, prefix - 1, prefix, prefix + 1, usize::MAX] {
                    assert_eq!(aligner.score_at_most(&q, t, Mode::Global, k), Ok((d <= k).then_some(d)));
                    assert_eq!(aligner.locate_at_most(&q, t, Mode::Global, k), Ok((d <= k).then(|| want.clone())));
                }
            }
        }
    }

    #[test]
    fn sparse_prefix_reserves_room_beyond_the_nearest_free_edges() {
        let scoring = Scoring::new(127, [Gap { open: 3, extend: 26 }], usize::MAX);
        let (trial, _) = scoring.reprice(1000).unwrap();
        let policy = |prefix, suffix, drift: usize| {
            let mode = Mode::EndsFree {
                query_prefix: 0, target_prefix: prefix, query_suffix: 0, target_suffix: suffix,
            };
            let t = vec![1; 41 + drift];
            let search = Search::new(&[0; 41], &t, mode).unwrap();
            let pad = dense::guard(&trial, &search, trial.limit).unwrap();
            let check = |s| trial.sparse_prefix(s, pad).map(|p| p.limit);
            let limit = check(&search);
            assert_eq!(limit, check(&search.reversed()));
            limit
        };
        // The cost radius is 13. With six free diagonals on either
        // edge, a difference of 12 gives [0, 6] and [6, 12]. Each
        // outer tip is six steps from its nearest opposite diagonal.
        // At 13 the tips need seven steps although the gap is only one.
        assert_eq!(policy(0, 0, 13), Some(338));
        assert_eq!(policy(0, 0, 14), None);
        assert_eq!(policy(6, 6, 12), Some(338));
        assert_eq!(policy(6, 6, 13), None);
        assert_eq!(policy(6, 1, 7), Some(338));
        assert_eq!(policy(6, 1, 8), None);
        assert_eq!(policy(1, 6, 8), None);
        assert_eq!(policy(6, 6, 18), None);
        assert_eq!(policy(6, 6, 19), None);
        assert_eq!(policy(6, 6, 25), None);
        assert_eq!(policy(6, 6, 26), None);
        assert_eq!(policy(7, 6, 1), None);
        assert_eq!(policy(6, 7, 1), None);
        assert_eq!(policy(1, 2, 1), Some(338));
    }

    #[test]
    fn narrow_free_edges_can_use_sparse_prices_below_the_meeting_threshold() {
        let mode = Mode::EndsFree {
            query_prefix: 1, target_prefix: 2, query_suffix: 3, target_suffix: 1,
        };
        let q = b"abcdefghijklmnopqrstuvwx";
        let t = b"ab!defghijkl?no!qrstuvwx";
        for e in [15, 16, 17] {
            let scoring = Scoring::new(83, [Gap { open: 1, extend: e }], usize::MAX);
            let (trial, _) = scoring.reprice(500).unwrap();
            let search = Search::new(q, t, mode).unwrap();
            let pad = dense::guard(&trial, &search, trial.limit).unwrap();
            assert!(e * (e / 2) < 4 * pad);
            assert_eq!(trial.sparse_prefix(&search, pad).is_some(), e >= 16);
            let fixed = Search::new(q, t, Mode::Global).unwrap();
            assert!(trial.sparse_prefix(&fixed, pad).is_none());
            let costs = Costs { mismatch: 83, gaps: &[(1, e)] };
            check(&mut costs.aligner(), q, t, mode, costs);
        }
    }

    #[test]
    fn free_sparse_prices_preserve_tied_ends_and_restart_at_the_original_limit() {
        let q = b"ababababababab";
        let mut near = q.to_vec();
        for i in [3, 7, 10] { near[i] = 255; }
        let far = [254; 14];
        for scale in [1, 3] {
            let costs = Costs { mismatch: 191, gaps: &[(3 * scale, 26 * scale)] };
            let mut aligner = costs.aligner();
            let boundary = 338 * scale;
            for (qp, tp, qs, ts) in [(1, 2, 3, 1), (3, 3, 0, 1), (0, 0, 2, 3), (2, 3, 0, 0)] {
                let mode = Mode::EndsFree {
                    query_prefix: qp, target_prefix: tp, query_suffix: qs, target_suffix: ts,
                };
                for t in [&near[..], &far[..], &near[..]] {
                    let want = optimum(q, t, mode, costs).unwrap();
                    let d = want.score;
                    assert_eq!(d <= boundary, t == near);
                    for k in [d - 1, d, d + 1, boundary - 1, boundary, boundary + 1, usize::MAX] {
                        assert_eq!(aligner.score_at_most(q, t, mode, k), Ok((k >= d).then_some(d)));
                        assert_eq!(aligner.locate_at_most(q, t, mode, k), Ok((k >= d).then(|| want.clone())));
                    }
                    check(&mut aligner, q, t, mode, costs);
                }
            }
        }
    }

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
