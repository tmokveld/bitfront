//! Selection for global and free-end searches. Continue means
//! the regular wavefront search still has to run. Only a proof or a
//! completed exact search can break with a caller-visible miss.

use super::{Aligner, Error, Hit, Path, Scoring, Search, dense::Bound, span};
use crate::affine::grid::{self, MAX_SPAN, Model, Region, SIMD};
use crate::wavefront::matching_ends;
use std::ops::ControlFlow::{self, Break, Continue};

type Decision = ControlFlow<Result<Option<Hit>, Error>>;

// The grid and wavefront can choose different optimal paths. A repeatable
// storage limit can choose a solver, a transient allocation failure cannot.
// Cost and preferred coordinates are independent of the chosen traceback.
fn declined<const TRACE: bool>(reason: grid::Decline) -> Decision {
    if TRACE && reason == grid::Decline::Allocation {
        Break(Err(Error::InputTooLong))
    } else {
        Continue(())
    }
}

// Work at price s grows roughly as s² / extend. Compare with the area
// after cancelling common ends, capped by a narrower estimate for the
// tiled search. Two independent gap pieces cost more per wavefront cell.
// All quantities here are scheduling hints, never exclusion bounds.
fn crossover(n: usize, m: usize, model: Model, dual: bool) -> usize {
    let extend = model.extend();
    let span = n.max(m);
    let scale = (n as u64 * m as u64 * extend as u64).isqrt() as usize;
    let full = (scale * if dual { 5 } else { 7 } / 12).saturating_sub(18);
    let tiles = (span as u64 * extend as u64 * 96).isqrt() as usize;
    let allowance = if dual { (span / 12).min(tiles / 2) } else { (span / 4).min(tiles) };
    // No wavefront widens until it can pay for the first gap.
    // Limit the adjustment on small trimmed rectangles.
    let delay = model.gap(1) as usize;
    (full + delay.min(full / 3)).min(tiles + allowance)
}

impl Aligner {
    // A free end can be far from the corner. Use an unpruned grid only
    // when many words in a mandatory span are absent from the other input.
    // Keep the seeded infix search and its pinned recovery on long targets.
    pub(super) fn free_grid<const TRACE: bool, const REVERSE: bool>(
        &mut self, search: &Search<'_>, cutoff: usize,
    ) -> Decision {
        const CHEAP: usize = 16;
        let (q, t) = (search.query, search.target);
        let (n, m) = (q.len(), t.len());
        if !SIMD || cutoff <= CHEAP || n.min(m) < 96 || n.saturating_mul(m) > 8 << 20
            || n.max(m) > 2 * n.min(m) || search.seedable()
        {
            return Continue(());
        }
        let Some(model) = Model::new(self) else { return Continue(()); };
        let qp = (-search.starts.lo) as usize;
        let tp = search.starts.hi as usize;
        let qs = (search.ends.hi - search.delta()) as usize;
        let ts = (search.delta() - search.ends.lo) as usize;
        let (a, b) = search.spans();
        if a.max(b) < (n.min(m) / 2) as i32 { return Continue(()); }
        // Skip the word index if only a short middle remains. With
        // free ends equal flanks are a hint, never a reason to trim.
        let (prefix, suffix) = matching_ends(q, t);
        if n.min(m) - prefix - suffix <= 8 { return Continue(()); }
        let (core, other) = if a >= b {
            (span::<REVERSE>(q, qp..n - qs), t)
        } else {
            (span::<REVERSE>(t, tp..m - ts), q)
        };
        let unit = model.extend().min(self.mismatch);
        if grid::skip_index(core, other, unit, cutoff) { return Continue(()); }
        let (missing, words) = grid::disjoint(core, other);

        // An insertion between letters can disrupt just one disjoint
        // word. Other edits each consume a letter of that word. Hence
        // no winning path through CHEAP can ever change solver on a tie.
        let lower = missing * unit;
        if lower > cutoff { return Break(Ok(None)); }
        if lower <= CHEAP || 2 * missing <= words { return Continue(()); }
        let (score, i, j) = match self.workspace.grid.free::<TRACE, REVERSE>(model, q, t, [qp, qs, tp, ts]) {
            Ok(hit) => hit,
            Err(reason) => return declined::<TRACE>(reason),
        };
        if score > cutoff { return Break(Ok(None)); }
        Break(Ok(Some(if TRACE {
            let region = Region::Free { starts: [qp, tp], end: [i, j] };
            Hit { score, path: Path::Grid { model, region } }
        } else {
            Hit::wavefront(score, i, j)
        })))
    }

    fn forecast<const WIDE: bool>(&self, search: &Search<'_>, cap: usize) -> Bound {
        if let Some(s) = self.second {
            search.script_bound::<2, WIDE>(0, &Scoring::new(self.mismatch, [self.first, s.gap], cap))
        } else {
            search.script_bound::<1, WIDE>(0, &Scoring::new(self.mismatch, [self.first], cap))
        }
    }

    pub(super) fn adaptive<const TRACE: bool>(
        &mut self, search: &Search<'_>, cutoff: usize, required: usize, flanks: Option<(usize, usize)>,
    ) -> Decision {
        // Equal inputs and the single exact gap have already returned.
        if cutoff == 0 { return Break(Ok(None)); }
        let (query, target) = (search.query, search.target);
        if !SIMD || query.len() + target.len() > MAX_SPAN {
            return Continue(());
        }
        let Some(model) = Model::new(self) else { return Continue(()); };
        let (prefix, suffix) = flanks.unwrap_or_else(|| matching_ends(query, target));
        let q = &query[prefix..query.len() - suffix];
        let t = &target[prefix..target.len() - suffix];
        let (n, m) = (q.len(), t.len());
        if let Break(hit) = self.simple::<TRACE>(search, model, cutoff, prefix, q, t) {
            return Break(Ok(hit));
        }

        let extend = model.extend();
        let cross = crossover(n, m, model, self.second.is_some());
        let mut script = usize::MAX;
        if cross != 0 {
            // Stop pricing once the estimate is decisive. A clipped
            // estimate cannot be used as a feasible price.
            let cap = (2 * cross).max(required + cross / 8);
            let core = Search { query: q, target: t, ..*search };
            let bound = self.forecast::<false>(&core, cap);
            let threshold = if n.min(m) > 256 { cross.max(required + cross / 10) } else { cross };
            if bound.limit < threshold { return Continue(()); }

            // Beyond the mandatory drift every additional unit edit
            // costs at least min(X, e). An inconclusive probe is harmless.
            if cutoff <= cross.min(256) {
                let extra = (cutoff - required) / extend.min(self.mismatch);
                if let Ok(None) = rust_edlib::distance_at_most(q, t, n.abs_diff(m) + extra) {
                    return Break(Ok(None));
                }
            }

            let uncertain = !bound.likely_tight && n.min(m) >= 24;
            let mut estimate = bound.limit;
            if uncertain {
                estimate = estimate.min(self.forecast::<true>(&core, cap).limit);
                if estimate < threshold { return Continue(()); }
            }
            if estimate < cap { script = estimate; }

            // Short shifts can fool both estimates. A bounded weighted
            // search may finish cheaply, including history if required.
            // Never expose a failed trial as a miss above its own ceiling.
            let trial = (3 * n.max(m).isqrt()).clamp(80, 384);
            if uncertain && n.min(m) >= 512 && required <= trial {
                let (small, big) = if n < m { (q, t) } else { (t, q) };
                let (missing, _) = grid::disjoint(small, big);
                let lower = n.abs_diff(m) * extend + missing * model.disruption();
                if lower > cutoff { return Break(Ok(None)); }
                if lower <= trial {
                    let hit = if let Some(s) = self.second {
                        let prices = Scoring::new(self.mismatch, [self.first, s.gap], trial);
                        self.workspace.run::<2, TRACE, false>(search, prices, cutoff)
                    } else {
                        let prices = Scoring::new(self.mismatch, [self.first], trial);
                        self.workspace.run::<1, TRACE, false>(search, prices, cutoff)
                    };
                    match hit {
                        Ok(hit) if hit.is_some() || cutoff <= trial => return Break(Ok(hit)),
                        Err(err) if TRACE => return Break(Err(err)),
                        _ => {}
                    }
                }
            }
        }

        let result = self.workspace.grid.compute::<TRACE>(model, q, t, cutoff, script);
        if !TRACE || !matches!(result, Ok(Some(_))) { self.workspace.grid.release(); }
        let result = match result {
            Ok(hit) => hit,
            Err(reason) => return declined::<TRACE>(reason),
        };
        Break(Ok(result.map(|score| if TRACE {
            Hit { score, path: Path::Grid { model, region: Region::Global { prefix, suffix } } }
        } else {
            Hit::wavefront(score, query.len(), target.len())
        })))
    }
}

#[test]
fn only_deterministic_limits_can_change_traceback() {
    use grid::Decline::{Allocation, CheckpointLimit};

    let error = Vec::<u8>::new().try_reserve_exact(usize::MAX).unwrap_err();
    let reason = grid::Decline::from(error);
    assert_eq!(reason, Allocation);
    assert!(matches!(declined::<true>(reason), Break(Err(Error::InputTooLong))));
    assert!(matches!(declined::<false>(reason), Continue(())));
    assert!(matches!(declined::<true>(CheckpointLimit), Continue(())));
    assert!(matches!(declined::<false>(CheckpointLimit), Continue(())));
}
