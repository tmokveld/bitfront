//! Selection for global and free-end searches. Continue means
//! the regular wavefront search still has to run. Only a proof or a
//! completed exact search can break with a caller-visible miss.

use super::{Aligner, Error, Flanks, Hit, Path, Scoring, Search, cuts::Pieces, dense::{self, Bound}, span};
use crate::affine::grid::{self, MAX_SPAN, Model, Region, SIMD};
use crate::wavefront::matching_ends;
use std::ops::ControlFlow::{self, Break, Continue};

type Decision = ControlFlow<Result<Option<Hit>, Error>>;

// The grid and wavefront can choose different optimal paths. A repeatable
// storage limit can choose a solver, a transient allocation failure cannot.
// Cost and preferred coordinates are independent of the chosen traceback.
pub(super) fn declined<const TRACE: bool>(reason: grid::Decline) -> Decision {
    if TRACE && reason == grid::Decline::Allocation {
        Break(Err(Error::InputTooLong))
    } else {
        Continue(())
    }
}

fn trial_limit(span: usize) -> usize {
    (3 * span.isqrt()).clamp(80, 384)
}

// Work at price s grows roughly as s² / extend. Compare with the area
// after cancelling common ends, capped by a narrower estimate for the
// tiled search. Two independent gap pieces cost more per wavefront cell.
// All quantities here are scheduling hints, never exclusion bounds.
fn crossover<const TRACE: bool>(a: &Aligner, search: &Search<'_>, n: usize, m: usize, model: Model) -> usize {
    let dual = a.second.is_some();
    let extend = model.extend();
    let span = n.max(m);
    // No wavefront widens until it can pay for the first gap.
    // Limit the adjustment on small trimmed rectangles.
    let adjust = |price: usize| {
        let full = price.saturating_sub(18);
        full + (model.gap(1) as usize).min(full / 3)
    };
    let mut area = n as u64 * m as u64;
    let mut trace_ceiling = usize::MAX;
    if !dual && let Some((padded, lanes)) = grid::direct_shape(n, m) {
        // Count work in 16-byte units, including tail and skew padding.
        // For a packable strip or a diagonal this also prices the trace
        // bytes. Compare the cone at that price with half the history.
        let work = padded / (lanes / 16);
        let price = || (work * extend).isqrt() * 7 / 12;
        let history = || dense::compact_history(search, &Scoring::new(a.mismatch, [a.first], price()));
        if lanes == 32 && n.min(m) >= 2 * lanes {
            if !TRACE {
                area = area.min(work as u64);
            } else if 2 * model.gap(1) as usize + model.mismatch() < 16
                && history().is_some_and(|bytes| bytes >= work / 2)
            {
                // Keep the measured crossover for these prices even
                // though more expensive schemes can now pack history.
                // Don't pull work already affordable as a wavefront
                // trial into the grid just for wider lanes. That leaves
                // both histories live across otherwise sparse batches.
                trace_ceiling = adjust(price()).max(trial_limit(span));
            }
        }
    }
    let scale = (area * extend as u64).isqrt() as usize;
    let direct = adjust(scale * if dual { 5 } else { 7 } / 12).min(trace_ceiling);
    let tiles = (span as u64 * extend as u64 * 96).isqrt() as usize;
    let allowance = if dual { (span / 12).min(tiles / 2) } else { (span / 4).min(tiles) };
    direct.min(tiles + allowance)
}

impl Hit {
    pub(super) fn global_grid<const TRACE: bool>(
        score: usize, model: Model, (n, m): (usize, usize), (prefix, suffix): (usize, usize),
    ) -> Self {
        if TRACE {
            Self { score, path: Path::Grid { model, region: Region::Global { prefix, suffix } } }
        } else {
            Self::wavefront(score, prefix + n + suffix, prefix + m + suffix)
        }
    }
}

impl Aligner {
    // A free end can be far from the corner. Use an unpruned grid only
    // when many words in a mandatory span are absent from the other input.
    // Keep the seeded infix search and its pinned recovery on long targets.
    pub(super) fn free_grid<const TRACE: bool, const REVERSE: bool>(
        &mut self, search: &Search<'_>, cutoff: usize,
    ) -> Decision {
        // So cheap a search never takes the time of an index.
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

    // The forecast prices an entire script without checked arithmetic.
    // Use the grid's bounded price: any clipped substitution can be
    // realized for less by opposite gaps under the original prices.
    fn forecast<const WIDE: bool>(&self, search: &Search<'_>, model: Model, cap: usize) -> (Bound, usize) {
        if let Some(s) = self.second {
            search.script_bound::<2, WIDE>(0, &Scoring::new(model.mismatch(), [self.first, s.gap], cap))
        } else {
            search.script_bound::<1, WIDE>(0, &Scoring::new(model.mismatch(), [self.first], cap))
        }
    }

    fn linear<const TRACE: bool>(&self) -> bool {
        !TRACE && (self.first.open == 0 || self.second.is_some_and(|s| s.gap.open == 0))
    }

    // A zero-opening family must win throughout the affordable length
    // domain. Every substitution can then become two opposite unit gaps.
    // No script or preferred free endpoint is transferred by this reduction.
    fn indel(&mut self, q: &[u8], t: &[u8], cutoff: usize) -> ControlFlow<Option<usize>> {
        let (q, t) = if q.len() > t.len() { (q, t) } else { (t, q) };
        let slope = if let Some(second) = self.second {
            let r = second.reduction;
            if r.gap.open != 0 { return Continue(()); }
            let cost = |n| self.first.cost(n).into_iter().chain(second.gap.cost(n)).min();
            if r.through(cutoff, q.len(), q.len() - t.len(), cost) < cutoff {
                return Continue(());
            }
            r.gap.extend * r.unit
        } else {
            if self.first.open != 0 { return Continue(()); }
            self.first.extend
        };
        if self.mismatch / 2 < slope { return Continue(()); }
        let limit = (cutoff / slope).min(q.len() + t.len());
        if limit < q.len() - t.len() { return Break(None); }
        match self.workspace.grid.indel(q, t, limit) {
            Ok(hit) => Break(hit.map(|score| score * slope)),
            Err(_) => Continue(()),
        }
    }

    // Prove a script with one or two events before setting up a choice
    // between larger solvers.
    #[inline(always)]
    pub(super) fn adaptive<const TRACE: bool>(
        &mut self, search: &Search<'_>, upper: &mut usize, required: usize, flanks: Option<Flanks>,
        plan: Option<&mut Option<Pieces>>,
    ) -> Decision {
        let cutoff = *upper;
        // Equal inputs and the single exact gap have already returned.
        if cutoff == 0 { return Break(Ok(None)); }
        let (query, target) = (search.query, search.target);
        let grid = SIMD || self.portable_grid;
        let model = if grid && query.len() + target.len() <= MAX_SPAN { Model::new(self) } else { None };
        if model.is_none() && !self.linear::<TRACE>() && query.len().abs_diff(target.len()) < 128 {
            return Continue(());
        }
        // Without a grid model the next fixed-end test already settles
        // a single piece with less than one extra opening to spend.
        // A multi-run proof could only rediscover the same miss.
        if model.is_none() && self.second.is_none() && cutoff - required < self.first.open {
            return Continue(());
        }
        let (prefix, suffix) = flanks.unwrap_or_else(|| matching_ends(query, target));
        let q = &query[prefix..query.len() - suffix];
        let t = &target[prefix..target.len() - suffix];
        // `near` has already tried pairs with a plan, unless its rules
        // do not fit the prices.
        if let Some(model) = model && (plan.is_none() || !self.repairs(model))
            && let Break(hit) = self.simple::<TRACE>(search, model, cutoff, prefix, q, t)
        {
            return Break(Ok(hit));
        }
        self.choose::<TRACE>(search, upper, required, (prefix, suffix), model, plan)
    }

    // One long gap, or a few between exact runs. Large displacements only.
    fn long_runs<const TRACE: bool>(&mut self, search: &Search<'_>, q: &[u8], t: &[u8], cutoff: usize) -> Decision {
        let (query, target) = (search.query, search.target);
        let (short, drift) = (query.len().min(target.len()), query.len().abs_diff(target.len()));
        // Test the full inputs. Trimming a flank can hide a tied shift
        // across its boundary. Only a unique script can replace traceback.
        if TRACE && short >= 64 && drift >= 128.max(short / 2)
            && let Some(hit) = self.separated_script(query, target)
        {
            return Break(Ok((hit.score <= cutoff).then_some(hit)));
        }
        // Both endpoints are fixed. A price certificate cannot supply a traceback.
        let short = q.len().min(t.len());
        let hit = if !TRACE && short >= 64 && drift >= 128.max(short / 2)
            && let Break(hit) = self.insertion_groups(q, t, cutoff)
        {
            hit
        } else if self.linear::<TRACE>() && let Break(hit) = self.indel(q, t, cutoff) {
            hit
        } else {
            return Continue(());
        };
        Break(Ok(hit.map(|score| Hit::wavefront(score, query.len(), target.len()))))
    }

    // A tight cutoff can make the rolling cone much cheaper than a direct
    // fill. Try it for a single piece at no more than half the projected
    // work. Never use its hit to choose a traceback: wider budgets must
    // produce the same ties.
    fn rolling<const TRACE: bool>(&mut self, search: &Search<'_>, cutoff: usize) -> Decision {
        let prices = Scoring::new(self.mismatch, [self.first], cutoff);
        if dense::guard(&prices, search, cutoff).is_some()
            && let Ok(hit) = self.workspace.run::<1, false, false>(search, prices, cutoff)
            && (!TRACE || hit.is_none())
        {
            return Break(Ok(hit));
        }
        Continue(())
    }

    // Short shifts can fool both estimates. A bounded weighted search may
    // finish cheaply, including history if required. Never expose a failed
    // trial as a miss above its own ceiling.
    fn bounded<const TRACE: bool>(
        &mut self, search: &Search<'_>, model: Model, q: &[u8], t: &[u8], cutoff: usize, required: usize,
    ) -> Decision {
        let (small, big) = if q.len() < t.len() { (q, t) } else { (t, q) };
        let (n, m, extend) = (small.len(), big.len(), model.extend());
        // On a long pair a bounded cone can cost less than one linear
        // scan. Keep the disjoint-word rejection before allocating it.
        let mut trial = trial_limit(m);
        if !TRACE && cutoff > trial && m - n < 128 && cutoff.saturating_mul(cutoff) <= 2 * n * extend
            && self.mismatch <= dense::MAX_LAG && self.first.open + self.first.extend < dense::MAX_LAG
            && self.second.is_none_or(|s| s.gap.open + s.gap.extend < dense::MAX_LAG)
        {
            trial = cutoff;
        }
        if required > trial { return Continue(()); }
        let (missing, _) = grid::disjoint(small, big);
        let lower = (m - n) * extend + missing * model.disruption();
        if lower > cutoff { return Break(Ok(None)); }
        if lower > trial { return Continue(()); }
        let hit = if let Some(s) = self.second {
            let prices = Scoring::new(self.mismatch, [self.first, s.gap], trial);
            self.workspace.run::<2, TRACE, false>(search, prices, cutoff)
        } else {
            let prices = Scoring::new(self.mismatch, [self.first], trial);
            self.workspace.run::<1, TRACE, false>(search, prices, cutoff)
        };
        match hit {
            Ok(hit) if hit.is_some() || cutoff <= trial => Break(Ok(hit)),
            Err(err) if TRACE => Break(Err(err)),
            _ => Continue(()),
        }
    }

    // The attempts, from cheap to dear. Any of them can settle the pair.
    // 1. Few long gaps between exact runs, or a periodic longer input.
    // 2. A forecast: the price of a real script. If it is too dear for
    //    wavefronts, a rolling trial and the unit distance test the cutoff,
    //    and a wider forecast looks for shifts.
    // 3. Cuts at words that an optimal script must match, then each piece.
    // 4. Wavefronts, for a cheap forecast or a pair that suits no strip.
    // 5. A bounded wavefront trial, if the forecast may be far off.
    // 6. The grid: one table, a strip, a corridor or a band.
    #[inline(never)]
    fn choose<const TRACE: bool>(
        &mut self, search: &Search<'_>, upper: &mut usize, required: usize, (prefix, suffix): (usize, usize),
        model: Option<Model>, mut plan: Option<&mut Option<Pieces>>,
    ) -> Decision {
        let cutoff = *upper;
        let (query, target) = (search.query, search.target);
        let q = &query[prefix..query.len() - suffix];
        let t = &target[prefix..target.len() - suffix];
        let (n, m) = (q.len(), t.len());
        self.long_runs::<TRACE>(search, q, t, cutoff)?;
        let Some(model) = model else { return Continue(()); };

        if plan.is_some() && n.abs_diff(m) >= n.max(m).div_ceil(32) {
            match self.workspace.grid.period::<TRACE>(model, q, t) {
                Ok(Some(score)) => {
                    if !TRACE || score > cutoff { self.workspace.grid.release(); }
                    return Break(Ok((score <= cutoff).then(|| {
                        Hit::global_grid::<TRACE>(score, model, (n, m), (prefix, suffix))
                    })));
                }
                Ok(None) => {}
                Err(reason) => return declined::<TRACE>(reason),
            }
        }
        let extend = model.extend();
        let mut cross = crossover::<TRACE>(self, search, n, m, model);
        let usual = cross;
        if let Some(least) = grid::brisk::<TRACE>(model, n, m) { cross = cross.min(least); }
        let mut script = usize::MAX;
        if cross != 0 {
            // Prices below the dispatch threshold can lower the cutoff.
            // Keep both forecast caps at least that high, even when the
            // mandatory gap costs more than twice the usual crossover.
            let ceiling = |price: usize| (2 * price).max(required + price / 8);
            // A known price narrows a single table, so look further there.
            let cap = ceiling(if grid::compact(n, m) { usual } else { cross });
            let core = Search { query: q, target: t, ..*search };
            let limit = |cross: usize| if n.min(m) > 256 { cross.max(required + cross / 10) } else { cross };
            let threshold = limit(cross);
            let mut estimate = search.script;
            let mut uncertain = false;
            if estimate >= threshold {
                // A walk through a whole long pair can take as long as a search
                // for cuts, which only asks for a certain price. This choice
                // must not depend on the cutoff, because the path can.
                let mut enough = if plan.is_some() { self.decisive(model, n, m) } else { cap };
                // Long matching ends have already bought a local walk.
                // If it did not settle the pair, try cuts before paying
                // for two more estimates of the same prefix.
                if enough < cap && prefix + suffix >= super::cuts::ENDS
                    && let Some(slot) = plan.take()
                {
                    self.split::<TRACE>(model, (q, t), (prefix, suffix), cutoff, enough, slot)?;
                    enough = cap;
                }
                let (mut bound, mut matched) = self.forecast::<false>(&core, model, cap.min(enough));
                if plan.is_some() && n.max(m) <= 1120 {
                    match self.workspace.grid.short_band::<TRACE>(model, q, t, estimate.min(bound.limit)) {
                        Ok(Some(score)) => {
                            if !TRACE || score > cutoff { self.workspace.grid.release(); }
                            return Break(Ok((score <= cutoff).then(|| {
                                Hit::global_grid::<TRACE>(score, model, (n, m), (prefix, suffix))
                            })));
                        }
                        Ok(None) => {}
                        Err(reason) => return declined::<TRACE>(reason),
                    }
                }
                if enough < cap && bound.limit >= enough {
                    if let Some(plan) = plan.take()
                        && self.forecast::<true>(&core, model, enough).0.limit >= enough
                    {
                        self.split::<TRACE>(model, (q, t), (prefix, suffix), cutoff, enough, plan)?;
                    }
                    (bound, matched) = self.forecast::<false>(&core, model, cap);
                }
                estimate = estimate.min(bound.limit);
                if estimate >= threshold {
                    let unit = extend.min(self.mismatch);
                    let direct = self.second.is_none() && cutoff < cross && grid::direct_shape(n, m).is_some()
                        && 2 * cutoff * cutoff <= cross * cross;
                    if direct { self.rolling::<TRACE>(search, cutoff)?; }
                    // Beyond mandatory drift each extra unit edit costs at
                    // least min(X, e). Keeping the witnessed pairs and
                    // deleting/inserting every other byte caps unit cost.
                    let excluded = || {
                        if direct || cutoff > cross.min(256) || cutoff - required >= 2 * (n.min(m) - matched) * unit {
                            return false;
                        }
                        let extra = (cutoff - required) / unit;
                        matches!(rust_edlib::distance_at_most(q, t, n.abs_diff(m) + extra), Ok(None))
                    };
                    // When exact pairs already cover as many bytes as the cap
                    // could pay to edit, try a wider shift before a unit search.
                    let defer = matched * unit >= cap;
                    if !defer && excluded() { return Break(Ok(None)); }
                    uncertain = !bound.likely_tight && n.min(m) >= 24;
                    if uncertain {
                        estimate = estimate.min(self.forecast::<true>(&core, model, cap).0.limit);
                    }
                    // Keep the screen on poor forecasts. Our quadratic work estimate
                    // grows fourfold when the price doubles.
                    if defer && (estimate >= threshold || cutoff < estimate.div_ceil(2)) && excluded() {
                        return Break(Ok(None));
                    }
                }
            }
            if let Some(plan) = plan {
                self.split::<TRACE>(model, (q, t), (prefix, suffix), cutoff, estimate, plan)?;
            }
            // Below the threshold (at most cap), even a poor forecast
            // is a whole script. Restore both matching flanks for free.
            // This only lowers the cutoff of the chosen exact solver.
            if estimate < threshold {
                *upper = cutoff.min(estimate);
                return Continue(());
            }
            // Without a good strip or band keep the usual crossover, and
            // forecast again if the lower cap clipped the estimate.
            let unsuited = if cross < usual { grid::unsuited(model, q, t, estimate) } else { Ok(false) };
            let unsuited = match unsuited {
                Ok(unsuited) => unsuited,
                Err(reason) => return declined::<TRACE>(reason),
            };
            if unsuited {
                let mut price = estimate;
                if price >= cap {
                    let retry = ceiling(usual);
                    price = self.forecast::<false>(&core, model, retry).0.limit;
                    price = price.min(self.forecast::<true>(&core, model, retry).0.limit);
                }
                if price < limit(usual) {
                    *upper = cutoff.min(price);
                    return Continue(());
                }
            }
            if estimate < cap || estimate == search.script { script = estimate; }

            if uncertain && n.min(m) >= 512 { self.bounded::<TRACE>(search, model, q, t, cutoff, required)?; }
        }

        let result = self.workspace.grid.compute::<TRACE>(model, q, t, cutoff, script);
        if !TRACE || !matches!(result, Ok(Some(_))) { self.workspace.grid.release(); }
        let result = match result {
            Ok(hit) => hit,
            Err(reason) => return declined::<TRACE>(reason),
        };
        Break(Ok(result.map(|score| Hit::global_grid::<TRACE>(score, model, (n, m), (prefix, suffix)))))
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

#[test]
fn a_single_affordable_opening_precedes_multiple_group_checks() {
    use crate::affine::Mode;

    let mut a = Aligner::new(97, 64, 1).unwrap();
    assert!(Model::new(&a).is_none());
    let q = [0; 160];
    let mut t = [255; 352];
    t[96..256].copy_from_slice(&q);
    // A single length-192 gap leaves a nonmatching byte. Two gaps
    // attain the next opening premium. No substitution is affordable.
    let required = 64 + 192;
    let d = required + 64;
    for (q, t) in [(q.as_slice(), t.as_slice()), (t.as_slice(), q.as_slice())] {
        let search = Search::new(q, t, Mode::Global).unwrap();
        let mut k = d - 1;
        assert!(a.adaptive::<false>(&search, &mut k, required, Some((0, 0)), None).is_continue());
        assert_eq!(a.score_at_most(q, t, Mode::Global, d - 1), Ok(None));
        assert_eq!(a.score_at_most(q, t, Mode::Global, d), Ok(Some(d)));
        assert_eq!(a.align(q, t, Mode::Global).unwrap().score, d);
    }
}

#[test]
fn insertion_deletion_reduction_has_an_inclusive_crossover() {
    use crate::affine::{Mode, tests::oracle::{Costs, check_global}};

    let (q, t) = (b"abc", b"xyz");
    for gaps in [&[(0, 3), (4, 1)], &[(4, 1), (0, 3)]] {
        let costs = Costs { mismatch: 6, gaps };
        let mut a = costs.aligner();
        // At length two the two pieces tie. A cheaper length-three
        // gap costs seven and needs another seven to undo its drift.
        assert_eq!(a.indel(&q[..2], &t[..2], usize::MAX), Break(Some(12)));
        assert_eq!(a.indel(q, t, 13), Break(None));
        assert_eq!(a.indel(q, t, 14), Continue(()));
        assert_eq!(a.score(q, t, Mode::Global), Ok(14));
        check_global(&mut a, q, t, costs);
    }
    for costs in [
        Costs { mismatch: 5, gaps: &[(0, 3)] },
        Costs { mismatch: 6, gaps: &[(1, 3)] },
        Costs { mismatch: 6, gaps: &[(0, 3), (1, 1)] },
        Costs { mismatch: usize::MAX, gaps: &[(0, usize::MAX / 2 + 1)] },
    ] {
        let mut a = costs.aligner();
        assert_eq!(a.indel(q, t, usize::MAX), Continue(()));
    }
}

#[test]
fn keep_complete_forecasts_for_the_selected_solver() {
    use crate::affine::{Gap, Mode};

    if !SIMD { return; }
    let q: Vec<_> = (0..768).map(|i| (i % 251) as u8).collect();
    let mut t = q.clone();
    let mut one = Aligner::new(3, 5, 1).unwrap();
    for i in [0, 127, 306, 612, 767] { t[i] = 254; }
    let search = Search::new(&q, &t, Mode::Global).unwrap();
    for k in [14, 15, usize::MAX] {
        let mut upper = k;
        assert!(one.adaptive::<false>(&search, &mut upper, 0, None, None).is_continue());
        assert_eq!(upper, k.min(15));
    }

    // Only the wide forecast finds both intervening runs. This also
    // checks that the cheaper piece may change with the run length.
    let mut two = Aligner::two_piece(2, Gap { open: 5, extend: 2 }, Gap { open: 17, extend: 1 }).unwrap();
    t.clone_from(&q);
    t[0] = 254;
    t[767] = 254;
    for i in [576, 192] { t.splice(i..i, [255; 128]); }
    let search = Search::new(&t, &q, Mode::Global).unwrap();
    let d = 2 * (128 + 17) + 4;
    let model = Model::new(&two).unwrap();
    assert_eq!(two.forecast::<false>(&search, model, 512).0.limit, 512);
    for k in [d - 1, d, usize::MAX] {
        let mut upper = k;
        assert!(two.adaptive::<true>(&search, &mut upper, 256 + 17, None, None).is_continue());
        assert_eq!(upper, k.min(d));
    }
    let path = two.align(&t, &q, Mode::Global).unwrap();
    assert_eq!(path.score, d);
    assert_eq!(two.align_at_most(&t, &q, Mode::Global, d).unwrap(), Some(path));
    assert_eq!(two.align_at_most(&t, &q, Mode::Global, d - 1).unwrap(), None);
}

#[test]
fn a_clipped_second_forecast_cannot_limit_a_large_displacement() {
    use crate::affine::{Mode, tests::oracle::{Costs, check_global}};

    // The compact band is too wide. Twice the ordinary crossover
    // can be below the dispatch threshold, even below the gap price.
    let q = [b'A'; 257];
    let mut t = [b'C'; 438];
    t[0] = b'G'; // Keep the longer input aperiodic.
    for price in [4, 5] {
        let costs = Costs { mismatch: price, gaps: &[(3, price)] };
        let mut a = costs.aligner();
        // Every paired column mismatches. A single gap pays all drift.
        let score = 3 + price * t.len();
        assert_eq!(a.score_at_most(&q, &t, Mode::Global, score), Ok(Some(score)));
        check_global(&mut a, &q, &t, costs);
        check_global(&mut a, &t, &q, costs);
    }
}

#[test]
fn a_shift_can_be_cheaper_to_price_than_to_screen() {
    use crate::affine::Mode;

    if !SIMD { return; }
    let q: Vec<_> = (0..32768).map(|i| (i % 251) as u8).collect();
    let mut t = q.clone();
    for i in [0, 501, 1827, 21026, 32767] { t[i] = 255; }
    t.splice(16384..16384, [254; 8]);

    // The eight shifted bytes and five substitutions are absent
    // from q. Even unit edits need 13 operations. A single gap and
    // five substitutions attain the affine lower bound 11 + 5.
    let mut a = Aligner::new(1, 3, 1).unwrap();
    let search = Search::new(&q, &t, Mode::Global).unwrap();
    let model = Model::new(&a).unwrap();
    assert_eq!(a.forecast::<false>(&search, model, 64).0.limit, 64);
    assert_eq!(a.forecast::<true>(&search, model, 64).0.limit, 16);
    for k in [15, 16, 17, usize::MAX] {
        let mut upper = k;
        assert!(a.adaptive::<false>(&search, &mut upper, 11, None, None).is_continue());
        assert_eq!(upper, k.min(16));
        assert_eq!(a.score_at_most(&q, &t, Mode::Global, k), Ok((k >= 16).then_some(16)));
    }
}

#[test]
fn a_dense_trial_can_cover_a_long_failed_request() {
    use crate::affine::Mode;

    // Every disjoint word of the query occurs in the target. The
    // target's private bytes nevertheless force more than 512 edits.
    let q = vec![0; 1 << 17];
    let t: Vec<_> = (0..q.len()).map(|i| u8::from(i % 24 < 16)).collect();
    let mut a = Aligner::new(3, 5, 1).unwrap();
    let k = 512;
    assert_eq!(k * k, 2 * q.len());
    assert_eq!(grid::disjoint(&q, &t).0, 0);
    assert_eq!(a.score_at_most(&q, &t, Mode::Global, k), Ok(None));
}
