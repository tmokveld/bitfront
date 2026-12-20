//! Exact free-end probes. Only a complete scan and a miss in every eligible
//! interval can rule out scores through the probe budget.

use super::{Band, Error, Goal, History, Hit, Path, Scoring, Search, TRACE_CELLS, Workspace, trace_cells};
use crate::seed::{Regions, Scan};
use std::ops::ControlFlow::{self, Break, Continue};

impl Search<'_> {
    // With both target ends free, every qualifying path consumes the
    // query between its two free allowances. On a comparable rectangle
    // leave non-infix searches to the usual grid or wavefront.
    pub(super) fn regional(&self) -> bool {
        let n = self.query.len() as i32;
        self.seedable() || (self.delta() > n && self.delta() >= 256
            && self.starts.hi == self.target.len() as i32 && self.ends.lo == -n
            && self.spans().0 >= 32)
    }
}

impl<const N: usize> Scoring<N> {
    // One query-only gap touching r >= 2 disjoint seeds consumes at least
    // 2 + (r - 2) * len bytes. Charge the opening and first two extensions
    // to the outer seeds, then a full seed per interior one. A mismatch
    // or target-only gap can disrupt at most one seed.
    fn seed_price(&self, len: usize) -> usize {
        let mut price = self.mismatch;
        for g in self.gaps {
            price = price.min(g.open / 2 + g.extend).min(len * g.extend);
        }
        price
    }
}

impl Workspace {
    pub(super) fn seeded<const N: usize, const TRACE: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, pad: usize,
    ) -> Result<ControlFlow<Option<Hit>>, Error> {
        // A seed diagonal in the mandatory middle is shifted right by
        // the free query prefix. Its [0, delta] interval translates to
        // exactly the intersection of legal start and end diagonals.
        let prefix = -search.starts.lo;
        let size = search.spans().0;
        let middle = &search.query[prefix as usize..(prefix + size) as usize];
        let delta = search.target.len() as i32 - size;
        let width = (search.delta() / 2).min(512);
        let mut regions = Regions::default();
        let mut through = 0;
        // Only strict infix used an enclosing band. Remember its first
        // failed pass across both seed lengths for traceback ties. Other
        // free-end searches keep the full-width recovery choice.
        let infix = middle.len() == search.query.len();
        let mut enclosed = infix;
        // Probe one word per eight target bytes first. Denser seeds can
        // certify a larger budget if the cheaper scan falls short.
        for len in [16, 8] {
            let count = (middle.len() / len).min(u64::BITS as usize);
            let price = scoring.seed_price(len);
            let mut ceiling = count * price - 1;
            if 2 * scoring.radius(ceiling) > width {
                enclosed = false;
                // Limit drift to a third of the available width: one margin
                // on each side plus room for drift between the hits.
                ceiling = scoring.gaps.iter().map(|g| {
                    g.open + (width as usize / 3 + 1) * g.extend - 1
                }).min().unwrap();
            }
            let budget = ceiling.min(scoring.limit);
            if budget <= through { break; }
            // When unrestricted recovery could split, keep scan success
            // independent of the caller's cutoff. Otherwise a tighter scan
            // cannot change which traceback strategy resolves ties.
            let scan_budget = if TRACE && trace_cells(search, ceiling, scoring.min_extend, pad, 0) > TRACE_CELLS {
                ceiling
            } else {
                budget
            };
            let drift = scoring.radius(scan_budget);
            let span = width - 2 * drift;
            let scan = if len == 16 {
                regions.collect::<16>(middle, search.target, count, drift, span, usize::MAX)
            } else {
                regions.collect::<8>(middle, search.target, count, drift, span, usize::MAX)
            };
            let candidates = match scan {
                Scan::Exact(target_end) => {
                    if infix { return Ok(Break(Some(Hit::wavefront(0, middle.len(), target_end)))); }
                    // The earliest exact middle is the first possible
                    // zero-cost diagonal. Check its flanks too. A miss
                    // interrupted the scan, so it cannot exclude later hits.
                    let k = target_end as i32 - size - prefix;
                    if let Some(hit) = search.extend::<false>(0, k, &mut k.max(0)) {
                        return Ok(Break(Some(hit)));
                    }
                    break;
                }
                Scan::Incomplete => break,
                Scan::Complete(items) => items,
            };

            if TRACE && enclosed && candidates.len() > 1 {
                // Include weak regions too: the enclosing band was formed
                // before pruning by support or by the incumbent score.
                let mut band = Band::EMPTY;
                for &region in candidates {
                    let (lo, hi) = region.clip(drift, delta).unwrap();
                    band = band.union(Band { lo, hi });
                }
                enclosed = band.hi.abs_diff(band.lo) <= width as u32;
            }
            let mut best: Option<(Hit, Band)> = None;
            let mut replay = false;
            for &region in candidates {
                // Disjoint intervals rank ends by increasing diagonal:
                // least target end, then greatest query end.
                let limit = best.as_ref().map_or(budget, |(hit, clip)| {
                    hit.score - usize::from(search.goal == Goal::Score || region.diagonal() - prefix > clip.hi)
                });
                if region.missing(count) * price > limit { continue; }
                let Some((lo, hi)) = region.clip(scoring.radius(limit), delta) else { continue };
                let clip = Band { lo: lo - prefix, hi: hi - prefix };
                let trial = Scoring { limit, ..scoring };
                if let Some(hit) = self.region::<N, TRACE>(search, trial, pad, clip)? {
                    if hit.score == 0 { return Ok(Break(Some(hit))); }
                    best = Some((hit, clip));
                    replay = false;
                } else {
                    replay = TRACE;
                }
            }
            if let Some((hit, clip)) = best {
                // A full history and a pinned recovery can prefer different
                // tied starts. Reuse our endpoint, not the regional history,
                // when the enclosing band would have forced recovery.
                if TRACE && !enclosed && trace_cells(search, hit.score, scoring.min_extend, pad, 0) > TRACE_CELLS {
                    let Path::Wavefront { query_end, target_end, .. } = hit.path else {
                        unreachable!("a regional search returns a wavefront")
                    };
                    let exact = Scoring { limit: hit.score, ..scoring };
                    return self.recover_endpoint(search, exact, query_end, target_end).map(Break);
                }
                // Most runs retain the winner's history. Only a losing
                // trial after the winner can have overwritten those rows.
                if replay {
                    let trial = Scoring { limit: hit.score, ..scoring };
                    let recovered = self.region::<N, true>(search, trial, pad, clip)?;
                    return Ok(Break(Some(recovered.expect("the winning interval contains the optimal path"))));
                }
                return Ok(Break(Some(hit)));
            }
            if budget == scoring.limit { return Ok(Break(None)); }
            through = budget;
        }
        Ok(Continue(()))
    }

    fn region<const N: usize, const TRACE: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, pad: usize, clip: Band,
    ) -> Result<Option<Hit>, Error> {
        // At most 64 seeds x 64 mismatch units and 513 diagonals
        // plus both 64-cell guards: 4096 * 641 < TRACE_CELLS.
        let width = (clip.hi - clip.lo + 1) as usize + 2 * pad;
        let max_cells = (scoring.limit + 1) * width;
        debug_assert!(max_cells <= TRACE_CELLS);
        self.clipped::<N, TRACE>(search, scoring, History { pad, max_cells, clip })
    }
}
