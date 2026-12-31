//! At diagonal k = target - query, store the furthest consumed target offset.
//! Each gap piece has its own insertion and deletion reaches. Only M (after
//! extending equal bytes) is needed outside the forward recurrence.

use super::wavefront::{Band, Level, Rows};
use super::{Aligner, Error, Gap, Location, Mode, SecondPiece};
use crate::wavefront::{UNREACHABLE, coordinates_fit, matching_ends, matching_words};
use std::ops::{ControlFlow::{self, Break, Continue}, Range};

mod adaptive;
mod band;
mod cuts;
mod dense;
mod groups;
mod near;
mod proof;
mod reprice;
#[cfg(test)]
mod sparse_tests;

#[derive(Default)]
pub(super) struct Workspace {
    pub(super) grid: super::grid::Workspace,
    gaps: [Rows<Indels>; 2],
    scratch: dense::Scratch,
    near: near::Workspace,
}

enum SparseRows<'a> {
    Compact(&'a mut Rows<i16>),
    Wide(&'a mut Rows<i32>),
}

pub(super) enum TraceRows<'a> {
    Compact(&'a Rows<i16>),
    Wide(&'a Rows<i32>),
}

#[derive(Clone, Copy, Default, PartialEq, Eq)]
struct Indels {
    insert: i32,
    delete: i32,
}

const EMPTY: Indels = Indels { insert: UNREACHABLE, delete: UNREACHABLE };

// Lengths of the matching prefix and suffix.
type Flanks = (usize, usize);

pub(super) struct Hit {
    pub score: usize,
    pub path: Path,
}

impl Hit {
    fn wavefront(score: usize, query_end: usize, target_end: usize) -> Self {
        Self { score, path: Path::Wavefront { query_end, target_end, reduced: false, prices: false } }
    }
}

pub(super) enum Path {
    Grid { model: super::grid::Model, region: super::grid::Region },
    // A free-end meeting certifies a cost, not a preferred endpoint.
    ScoreOnly,
    // A trace joined from pieces is already in the caller's run buffer.
    Joined { matches: usize },
    // Pairing every byte is optimal on this fixed interval.
    Substitutions { start: usize },
    // Only a leaf can depend on a reduced history. Keep its units with
    // the hit, not as mutable state that the next search must reset.
    Wavefront { query_end: usize, target_end: usize, reduced: bool, prices: bool },
    // Only the left child inherits free starts. The right child ends at
    // the selected endpoint; neither pays for the whole gap between them.
    Split {
        query: Range<usize>, target: Range<usize>, left: usize, right: usize,
        starts: Band, query_end: usize, target_end: usize,
    },
    // All of the shorter span matched around one mandatory length difference.
    SingleGap { query: Range<usize>, target: Range<usize>, prefix: usize },
    // Every byte of the shorter input matches. These ranges on the longer
    // side are forced. Four gaps fit in the space already needed by Split.
    Separated([Range<usize>; 4]),
}

#[derive(Clone, Copy)]
struct Scoring<const N: usize> {
    mismatch: usize,
    gaps: [Gap; N],
    min_extend: usize,
    limit: usize,
}

impl<const N: usize> Scoring<N> {
    fn new(mismatch: usize, gaps: [Gap; N], limit: usize) -> Self {
        let min_extend = gaps.iter().map(|g| g.extend).min().unwrap();
        Self { mismatch, gaps, min_extend, limit }
    }

    // A large compulsory gap makes an unrestricted history expensive even
    // with few other edits. Try four substitutions or compensating skips
    // only when this spends at most one eighth of the available slack.
    // These prices schedule an attempt. They need not describe a script.
    fn sparse_trial(&self, search: &Search<'_>, limit: usize) -> Option<usize> {
        let short = search.query.len().min(search.target.len());
        let drift = search.delta().unsigned_abs() as usize;
        if search.goal == Goal::Recover || search.starts.lo != search.starts.hi
            || search.ends.lo != search.ends.hi || short < 64 || drift < short.div_ceil(2)
        {
            return None;
        }
        let gap = |n| self.gaps.iter().filter_map(|g| g.cost(n)).min();
        let required = gap(drift)?;
        let step = self.mismatch.min(gap(1)?.saturating_add(self.min_extend));
        let extra = step.saturating_mul(4);
        if extra > limit.checked_sub(required)? / 8 { return None; }
        Some(required + extra)
    }
}

// Only a proven cost and a fixed end permit restricted traceback. A
// caller's cutoff, even one equal to the optimum, supplies neither proof.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Goal {
    Score,
    Endpoint,
    Recover,
}

struct Search<'a> {
    query: &'a [u8],
    target: &'a [u8],
    starts: Band,
    ends: Band,
    goal: Goal,
    // The price of some script between the corners, if one is known.
    script: usize,
}

impl<'a> Search<'a> {
    fn new(query: &'a [u8], target: &'a [u8], mode: Mode) -> Result<Self, Error> {
        let (n, m) = (query.len(), target.len());
        let (qp, qs, tp, ts) = match mode {
            Mode::Global => (0, 0, 0, 0),
            Mode::Prefix => (0, 0, 0, m),
            Mode::Suffix => (0, 0, m, 0),
            Mode::Infix => (0, 0, m, m),
            Mode::EndsFree { query_prefix, query_suffix, target_prefix, target_suffix } => {
                (query_prefix, query_suffix, target_prefix, target_suffix)
            }
        };
        if qp.max(qs) > n || tp.max(ts) > m {
            return Err(Error::InvalidFreeEnds);
        }
        if !coordinates_fit(n, m) {
            return Err(Error::InputTooLong);
        }
        // Each legal start is on an axis, each legal end on the last row or
        // column. There is exactly one of each per eligible diagonal.
        let end = m as i32 - n as i32;
        Ok(Self {
            query, target,
            starts: Band { lo: -(qp as i32), hi: tp as i32 },
            ends: Band { lo: end - ts as i32, hi: end + qs as i32 },
            goal: Goal::Endpoint, script: usize::MAX,
        })
    }

    // The chosen end (or a recursive split) can precede legal starts
    // of the original problem. Only keep starts inside these prefixes.
    fn pinned(query: &'a [u8], target: &'a [u8], starts: Band, goal: Goal) -> Self {
        let end = target.len() as i32 - query.len() as i32;
        Self {
            query, target,
            starts: starts.intersect(Band { lo: -(query.len() as i32), hi: target.len() as i32 }),
            ends: Band { lo: end, hi: end },
            goal, script: usize::MAX,
        }
    }

    // At (q, t), reversing both inputs gives (n-q, m-t). In particular,
    // the reflection is about the rectangle, not one of the allowed ends.
    fn delta(&self) -> i32 {
        self.target.len() as i32 - self.query.len() as i32
    }

    fn reversed(&self) -> Self {
        let flip = |band: Band| Band { lo: self.delta() - band.hi, hi: self.delta() - band.lo };
        Self { starts: flip(self.ends), ends: flip(self.starts), ..*self }
    }

    // Minimum number of bytes on each axis after both free allowances.
    // A nonpositive span means the two free ends meet or overlap.
    fn spans(&self) -> (i32, i32) {
        let query = self.target.len() as i32 - self.ends.hi + self.starts.lo;
        let target = self.query.len() as i32 + self.ends.lo - self.starts.hi;
        (query, target)
    }

    #[inline]
    fn last(&self, k: i32) -> i32 {
        (self.target.len() as i32).min(self.query.len() as i32 + k)
    }

    // Even an already-open gap must pay at least one extension per diagonal.
    fn feasible(&self, steps: usize) -> Band {
        let slack = steps.min(i32::MAX as usize) as i32;
        Band {
            lo: self.ends.lo.saturating_sub(slack).max(-(self.query.len() as i32)),
            hi: self.ends.hi.saturating_add(slack).min(self.target.len() as i32),
        }
    }

    // With no paid moves, a path stays on one diagonal in starts ∩ ends.
    // Between 0 and delta every such diagonal spans the shorter input.
    // Search that window once instead of rescanning long repeats per root.
    fn exact<const REVERSE: bool>(&self, starts: Band) -> Result<Option<Hit>, Error> {
        let delta = self.delta();
        if starts.lo == starts.hi || starts.lo < delta.min(0) || starts.hi > delta.max(0) {
            return Ok((starts.lo..=starts.hi).find_map(|k| self.extend::<REVERSE>(0, k, &mut k.max(0))));
        }
        // Smaller k wins ties: the first target placement, but the last
        // query placement. Reversal flips that order in the original bytes.
        let (long, short, lo, hi) = if delta >= 0 {
            (self.target, self.query, starts.lo as usize, starts.hi as usize)
        } else {
            (self.query, self.target, -starts.hi as usize, -starts.lo as usize)
        };
        let window = span::<REVERSE>(long, lo..hi + short.len());
        let offset = if REVERSE != (delta < 0) {
            memchr::memmem::rfind(window, short)
        } else {
            // rust-edlib's literal zero-cutoff search returns the first
            // occurrence and filters both ends before comparing long repeats.
            // Its general, positive-cutoff locator does not promise that tie.
            rust_edlib::infix_locate_at_most(short, window, 0)
                .map_err(|_| Error::InputTooLong)?.map(|hit| hit.target.start)
        };
        Ok(offset.map(|offset| {
            let end = short.len() + if REVERSE { hi - offset } else { lo + offset };
            if delta >= 0 {
                Hit::wavefront(0, short.len(), end)
            } else {
                Hit::wavefront(0, end, short.len())
            }
        }))
    }

    /// Extend M in ascending diagonal order. At a fixed cost this visits
    /// eligible ends by increasing target end, then decreasing query end.
    // Keep the offset in a register: sparse rows call this on every live diagonal.
    #[inline(always)]
    fn extend<const REVERSE: bool>(&self, score: usize, k: i32, offset: &mut i32) -> Option<Hit> {
        let q = (*offset - k) as usize;
        let t = *offset as usize;
        let count = matching_words::<REVERSE>(
            span::<REVERSE>(self.query, q..self.query.len()),
            span::<REVERSE>(self.target, t..self.target.len()),
        );
        *offset += count as i32;
        if self.ends.contains(k) && *offset == self.last(k) {
            Some(Hit::wavefront(score, q + count, t + count))
        } else {
            None
        }
    }
}

// Keep the bytes in input order; only match extension reads them backwards.
#[inline]
fn span<const REVERSE: bool>(input: &[u8], range: Range<usize>) -> &[u8] {
    if REVERSE {
        &input[input.len() - range.end..input.len() - range.start]
    } else {
        &input[range]
    }
}

impl Aligner {
    pub(super) fn location(
        &mut self, query: &[u8], target: &[u8], mode: Mode, cutoff: usize,
    ) -> Result<Option<Location>, Error> {
        let search = Search::new(query, target, mode)?;
        let starts = search.starts;
        let pinned_start = starts.lo == starts.hi;
        let (q, t, limit) = if !pinned_start && search.ends.lo == search.ends.hi {
            // Suffix and equivalent free-end searches can start at the known end.
            (query.len(), target.len(), cutoff)
        } else {
            let Some(Hit { score, path }) = self.joined::<false>(search, cutoff, None)? else {
                return Ok(None);
            };
            let (q, t) = match path {
                Path::SingleGap { query, target, .. } => return Ok(Some(Location { score, query, target })),
                Path::Substitutions { start } => return Ok(Some(Location {
                    score, query: 0..query.len(), target: start..start + query.len(),
                })),
                Path::Wavefront { query_end, target_end, .. } => (query_end, target_end),
                Path::Separated(_) | Path::Joined { .. } | Path::Grid { .. } | Path::Split { .. } | Path::ScoreOnly => {
                    unreachable!("locations require an endpoint")
                }
            };
            if pinned_start || score == 0 {
                // Exact matches reach back to the first input axis.
                let paired = q.min(t);
                let query = if pinned_start { 0 } else { q - paired }..q;
                let target = if pinned_start { 0 } else { t - paired }..t;
                return Ok(Some(Location { score, query, target }));
            }
            (q, t, score)
        };

        // Reversal preserves the cost of every gap. With the end fixed the
        // first optimal reverse end chooses the largest original start diagonal.
        let reverse = Search::pinned(&query[..q], &target[..t], starts, Goal::Endpoint).reversed();
        let Some(Hit { score, path }) = self.solve::<false, true>(&reverse, limit)? else {
            return Ok(None);
        };
        let (n, m) = match path {
            Path::SingleGap { query, target, .. } => (query.end, target.end),
            Path::Wavefront { query_end, target_end, .. } => (query_end, target_end),
            Path::Separated(_) | Path::Joined { .. } | Path::Grid { .. } | Path::Split { .. } | Path::ScoreOnly | Path::Substitutions { .. } => {
                unreachable!("reverse endpoint")
            }
        };
        Ok(Some(Location { score, query: q - n..q, target: t - m..t }))
    }

    pub(super) fn search<const TRACE: bool>(
        &mut self, query: &[u8], target: &[u8], mode: Mode, cutoff: usize, runs: Option<&mut Vec<crate::Run>>,
    ) -> Result<Option<Hit>, Error> {
        let mut search = Search::new(query, target, mode)?;
        if !TRACE { search.goal = Goal::Score; }
        // Only cost is invariant under reversal. Start at the narrower
        // edge, so a suffix search need not launch from every target byte.
        if !TRACE && search.starts.hi - search.starts.lo > search.ends.hi - search.ends.lo {
            return self.solve::<false, true>(&search.reversed(), cutoff);
        }
        self.joined::<TRACE>(search, cutoff, runs)
    }

    pub(super) fn search_piece(
        &mut self, query: &[u8], target: &[u8], starts: Band, score: usize,
    ) -> Result<Hit, Error> {
        let search = Search::pinned(query, target, starts, Goal::Recover);
        Ok(self.solve::<true, false>(&search, score)?
            .expect("the meeting supplies an optimal path for both pieces"))
    }

    #[inline(always)]
    fn solve<const TRACE: bool, const REVERSE: bool>(
        &mut self, search: &Search<'_>, cutoff: usize,
    ) -> Result<Option<Hit>, Error> {
        match self.trivial::<REVERSE>(search, cutoff) {
            Break(hit) => Ok(hit),
            Continue((required, flanks)) => {
                self.solve_or_split::<TRACE, REVERSE>(search, cutoff, required, flanks, None)
            }
        }
    }

    // Settle equality and one exact gap before setting up any search.
    // Otherwise return the least price and, next to a gap, both flanks.
    #[inline(always)]
    fn trivial<const REVERSE: bool>(
        &self, search: &Search<'_>, cutoff: usize,
    ) -> ControlFlow<Option<Hit>, (usize, Option<Flanks>)> {
        let (query, target) = (search.query, search.target);
        // At the first legal diagonal no other zero-cost end can rank
        // earlier. Avoid setting up either scoring scheme on equal inputs.
        if search.starts.lo == 0 && query == target {
            return Break(Some(Hit::wavefront(0, query.len(), target.len())));
        }
        // The closest pair of legal diagonals needs the fewest gap bytes.
        // Charge all drift to the used piece with the smallest slope.
        // Its opening was paid at least once and every extension cost at
        // least that slope. Taking the cheaper whole-gap price is safe.
        let end = search.starts.lo.clamp(search.ends.lo, search.ends.hi);
        let start = end.clamp(search.starts.lo, search.starts.hi);
        let gap = start.abs_diff(end) as usize;
        let mut required = 0;
        let mut flanks = None;
        if gap != 0 {
            let Some(cost) = self.gap_cost(gap).filter(|&cost| cost <= cutoff) else { return Break(None) };
            required = cost;
            let h = search.last(end);
            let q = (-start).max(0) as usize..(h - end) as usize;
            let t = start.max(0) as usize..h as usize;
            let (prefix, suffix) = matching_ends(span::<REVERSE>(query, q.clone()), span::<REVERSE>(target, t.clone()));
            if prefix + suffix == q.len().min(t.len()) {
                let path = Path::SingleGap { query: q, target: t, prefix };
                return Break(Some(Hit { score: cost, path }));
            }
            flanks = Some((prefix, suffix));
        }
        Continue((required, flanks))
    }

    pub(super) fn gap_cost(&self, len: usize) -> Option<usize> {
        self.first.cost(len).into_iter().chain(self.second.and_then(|s| s.gap.cost(len))).min()
    }

    // Stop at certified cuts only with room to return them.
    fn solve_or_split<const TRACE: bool, const REVERSE: bool>(
        &mut self, search: &Search<'_>, mut cutoff: usize, required: usize, flanks: Option<Flanks>,
        plan: Option<&mut Option<cuts::Pieces>>,
    ) -> Result<Option<Hit>, Error> {
        let (query, target) = (search.query, search.target);
        if !REVERSE && search.starts.lo == 0 && search.starts.hi == 0 && search.ends.lo == search.ends.hi {
            // A complete global forecast can tighten the working cutoff.
            // Keep the original scoring limit for representation guards.
            if search.goal != Goal::Recover
                && let Break(hit) = self.adaptive::<TRACE>(search, &mut cutoff, required, flanks, plan)
            {
                return hit;
            }
            // A gap start this large rules out both dense engines.
            // A strict bound on competing scripts can also avoid retaining
            // a sparse row for every possible (but unfinishable) gap.
            if self.gap_cost(1).is_none_or(|u| u >= dense::MAX_LAG)
                && let Break(hit) = self.sparse_placement::<TRACE>(
                    search, cutoff, required, flanks.map(|f| f.0), |n| self.gap_cost(n),
                )
            {
                return Ok(hit);
            }
            // Fixed ends force this drift. With a single price, every
            // additional gap costs at least another opening, even on a tie.
            let slack = cutoff - required;
            if let Some((prefix, _)) = flanks && self.second.is_none() && slack < self.first.open {
                let hit = self.one_gap::<TRACE>(search, required, prefix, 0, slack / self.mismatch);
                // Only this cutoff-dependent route must also match the
                // gap chosen by an unrestricted wavefront traceback.
                if !TRACE || hit.as_ref().is_none_or(|h| {
                    dense::singletrack(search, &Scoring::new(self.mismatch, [self.first], h.score), h.score)
                }) {
                    return Ok(hit);
                }
            }
        }
        // Substituting every paired byte and paying that one gap is a legal
        // script. Saturation only weakens the bound; actual scores never wrap.
        let paired = query.len().min(target.len());
        let mut limit = required.saturating_add(self.mismatch.saturating_mul(paired));
        // Two opposing gaps always suffice. Without this bound an expensive
        // substitution can keep every old M row live in a score-only search.
        let query_gap = self.gap_cost(query.len()).unwrap_or(usize::MAX);
        let target_gap = self.gap_cost(target.len()).unwrap_or(usize::MAX);
        limit = limit.min(query_gap.saturating_add(target_gap));
        // If the free ends on one side meet, a single gap on the other
        // suffices. Use only the cost, not the path: optimal ties still matter.
        let (query_span, target_span) = search.spans();
        if target_span <= 0 { limit = limit.min(query_gap); }
        if query_span <= 0 { limit = limit.min(target_gap); }
        if !REVERSE && cutoff != 0 && search.is_infix() && let Break(result) = self.proof(search, cutoff) {
            return Ok(result);
        }
        if search.goal != Goal::Recover
            && (search.starts.lo != search.starts.hi || search.ends.lo != search.ends.hi)
            && let Break(hit) = self.free_grid::<TRACE, REVERSE>(search, cutoff)
        {
            return hit;
        }
        let Some(SecondPiece { gap: other, reduction }) = self.second else {
            return self.workspace.run::<1, TRACE, REVERSE>(search, Scoring::new(self.mismatch, [self.first], limit), cutoff);
        };
        let full = Scoring::new(self.mismatch, [self.first, other], limit);
        let budget = limit.min(cutoff);
        let displacement = search.ends.hi.abs_diff(search.starts.lo)
            .max(search.starts.hi.abs_diff(search.ends.lo)) as usize;
        let through = reduction.through(budget, query.len().max(target.len()), displacement, |n| self.gap_cost(n));
        let unit = reduction.unit;
        let trial = Scoring::new(self.mismatch / unit, [reduction.gap], through / unit);
        // A miss on a smaller bound needs a full restart. Keep probes
        // short and skip them when the requested bound is already within
        // one mismatch of the crossover (especially tight indel cutoffs).
        let speculate = trial.limit <= 48 && paired <= 512 && required <= through
            && budget - through > self.mismatch;
        if (through == budget || speculate) && (!TRACE || (search.goal != Goal::Recover
            && dense::singletrack(search, &full, through) && dense::singletrack(search, &trial, trial.limit)))
        {
            if let Some(mut hit) = self.workspace.run::<1, TRACE, REVERSE>(search, trial, trial.limit)? {
                if TRACE {
                    let Path::Wavefront { reduced, .. } = &mut hit.path else {
                        unreachable!("reduction requires a single traceback history")
                    };
                    *reduced = true;
                }
                hit.score *= unit;
                return Ok(Some(hit));
            }
            if through == budget { return Ok(None); }
        }
        self.workspace.run::<2, TRACE, REVERSE>(search, full, cutoff)
    }
}

// Each transition reads its source rows once, in order, with a constant
// score lag. Merge these sorted streams rather than walking empty scores
// or sizing a ring by a potentially enormous user-supplied penalty.
#[derive(Clone, Copy)]
struct Event {
    score: usize,
    source: Level,
}

impl Event {
    fn next<T: Copy + Eq>(
        rows: &Rows<T>, cursor: &mut usize, cost: Option<usize>, limit: usize,
    ) -> Option<Self> {
        let source = rows.level(*cursor)?;
        if let Some(score) = cost.and_then(|c| source.score.checked_add(c)).filter(|&s| s <= limit) {
            Some(Self { score, source })
        } else {
            // No later row can afford this transition either. Do not let an
            // unused penalty pin otherwise dead rows in a rolling search.
            *cursor = rows.len();
            None
        }
    }

    fn consume(event: Option<Self>, score: usize, cursor: &mut usize) -> Level {
        if let Some(e) = event.filter(|e| e.score == score) {
            *cursor += 1;
            e.source
        } else {
            Level::EMPTY
        }
    }
}

impl Workspace {
    fn run<const N: usize, const TRACE: bool, const REVERSE: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, cutoff: usize,
    ) -> Result<Option<Hit>, Error> {
        let Scoring { min_extend, .. } = scoring;
        let limit = scoring.limit.min(cutoff);
        let starts = search.starts.intersect(search.feasible(limit / min_extend));
        if limit == 0 { return search.exact::<REVERSE>(starts); }
        // An exact first root needs no workspace, even with a loose cutoff.
        let mut first = starts.lo.max(0);
        if let Some(hit) = search.extend::<REVERSE>(0, starts.lo, &mut first) {
            return Ok(Some(hit));
        }
        // Only the dense search can split a path. A cutoff must not switch
        // traceback from sparse to dense just by making the budget fit i32.
        let max_score = if TRACE { scoring.limit } else { limit };
        if let Some(pad) = dense::guard(&scoring, search, max_score) {
            return self.dense::<N, TRACE, REVERSE>(search, Scoring { limit, ..scoring }, pad, starts, first);
        }
        // An expensive substitution may be the only reason a dense search
        // cannot run. A tied substitution in the cheaper model need not be
        // an optimal operation under the original prices.
        if !TRACE && scoring.mismatch > dense::MAX_LAG
            && let Some((trial, unit)) = scoring.reprice(limit)
            && let Some(pad) = dense::guard(&trial, search, trial.limit)
        {
            // The new extension and limit are in the same units, so the
            // start interval and the first exact reach are unchanged.
            if trial.limit == 0 { return search.exact::<REVERSE>(starts); }
            let result = match band::Trial::repriced::<N, REVERSE>(&mut self.grid, search, trial) {
                Break(hit) => Ok(hit),
                Continue(()) => {
                    if let Some(probe) = trial.sparse_prefix(search, pad)
                        && let Ok(hit) = self.sparse::<N, false, REVERSE>(search, probe, starts, first)
                        && (hit.is_some() || probe.limit == trial.limit)
                    {
                        Ok(hit)
                    } else {
                        self.dense::<N, false, REVERSE>(search, trial, pad, starts, first)
                    }
                }
            };
            if let Ok(hit) = result {
                return Ok(hit.map(|mut h| {
                    h.score *= unit;
                    h
                }));
            }
        }
        // Stay on the same sparse engine. Every predecessor of a retained
        // cell is also in its return cone: shifting by d diagonals costs
        // at least d extensions, even inside an open gap. Thus a winning
        // history has the same reaches and ties as at the original limit.
        if let Some(trial) = scoring.sparse_trial(search, limit)
            && let Ok(Some(hit)) = self.sparse::<N, TRACE, REVERSE>(
                search, Scoring { limit: trial, ..scoring }, starts, first,
            )
        {
            return Ok(Some(hit));
        }
        self.sparse::<N, TRACE, REVERSE>(search, Scoring { limit, ..scoring }, starts, first)
    }

    fn sparse<const N: usize, const TRACE: bool, const REVERSE: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, starts: Band, first: i32,
    ) -> Result<Option<Hit>, Error> {
        match self.scratch.sparse(search.target.len()) {
            SparseRows::Compact(m) => Self::sparse_rows::<N, TRACE, REVERSE, _>(
                m, &mut self.gaps, &mut self.grid, search, scoring, starts, first,
            ),
            SparseRows::Wide(m) => Self::sparse_rows::<N, TRACE, REVERSE, _>(
                m, &mut self.gaps, &mut self.grid, search, scoring, starts, first,
            ),
        }
    }

    fn sparse_rows<const N: usize, const TRACE: bool, const REVERSE: bool, T: dense::Offset>(
        matches: &mut Rows<T>, gap_rows: &mut [Rows<Indels>; 2], grid: &mut super::grid::Workspace,
        search: &Search<'_>, scoring: Scoring<N>, starts: Band, first: i32,
    ) -> Result<Option<Hit>, Error> {
        let Scoring { mismatch, gaps, min_extend, limit } = scoring;
        let nil = T::store(UNREACHABLE);
        matches.clear();
        for rows in &mut gap_rows[..N] { rows.clear(); }
        let (_, initial) = matches.begin(0, starts, nil)?;
        initial[0] = T::store(first);
        for (k, h) in (starts.lo + 1..=starts.hi).zip(&mut initial[1..]) {
            let mut reach = k.max(0);
            let hit = search.extend::<REVERSE>(0, k, &mut reach);
            *h = T::store(reach);
            if hit.is_some() { return Ok(hit); }
        }
        let mut sub = 0;
        let mut open = [0; N];
        let mut extend = [0; N];
        let openings = gaps.map(|g| g.cost(1));
        let mut trial = band::Trial::new(search);
        let mut remaining = if TRACE && !REVERSE {
            search.table_budget::<N, T>(&scoring)
        } else { 0 };
        loop {
            let substitution_event = Event::next(matches, &mut sub, Some(mismatch), limit);
            let opening_events: [_; N] = std::array::from_fn(|i| {
                Event::next(matches, &mut open[i], openings[i], limit)
            });
            let extension_events: [_; N] = std::array::from_fn(|i| {
                Event::next(&gap_rows[i], &mut extend[i], Some(gaps[i].extend), limit)
            });
            let next = substitution_event.into_iter()
                .chain(opening_events.into_iter().flatten())
                .chain(extension_events.into_iter().flatten())
                .map(|event| event.score).min();
            let Some(score) = next else { return Ok(None) };
            let feasible = search.feasible((limit - score) / min_extend);
            let substitution = Event::consume(substitution_event, score, &mut sub);
            let mut band = substitution.band;
            let mut indels = [Level::EMPTY; N];
            for i in 0..N {
                let from_m = Event::consume(opening_events[i], score, &mut open[i]);
                let from_gap = Event::consume(extension_events[i], score, &mut extend[i]);
                indels[i] = Self::advance_gap(search, matches, &mut gap_rows[i], score, feasible, from_m, from_gap)?;
                band = band.union(indels[i].band);
            }
            let band = band.intersect(feasible);
            if band.lo <= band.hi {
                let inputs: [_; N] = std::array::from_fn(|i| gap_rows[i].view(indels[i]));
                let (old, dest) = matches.begin(score, band, nil)?;
                let previous = substitution.view(old);
                for (k, h) in (band.lo..=band.hi).zip(dest) {
                    let mut best = bounded(previous.get(k, nil).into() + 1, search.last(k));
                    for row in inputs {
                        let gap = row.get(k, EMPTY);
                        best = best.max(gap.insert).max(gap.delete);
                    }
                    let hit = if best >= 0 { search.extend::<REVERSE>(score, k, &mut best) } else { None };
                    *h = T::store(best);
                    if hit.is_some() { return Ok(hit); }
                }
                matches.seal(nil);
                if TRACE && remaining != 0 {
                    remaining = remaining.saturating_sub(band.hi.abs_diff(band.lo) as usize + 1);
                    if remaining == 0 && let Break(result) = search.table(grid, matches, scoring) {
                        return Ok(result);
                    }
                }
                if !TRACE && trial.due(band)
                    && let Break(hit) = trial.free_band::<N, REVERSE>(grid, search, scoring, limit)
                {
                    return Ok(hit);
                }
            }
            for (i, cursor) in extend.iter_mut().enumerate() {
                *cursor -= gap_rows[i].retire(*cursor);
            }
            if !TRACE {
                let count = matches.retire(open.iter().copied().fold(sub, usize::min));
                sub -= count;
                for cursor in &mut open {
                    *cursor -= count;
                }
            }
        }
    }

    fn advance_gap<T: dense::Offset>(
        search: &Search<'_>, matches: &Rows<T>, rows: &mut Rows<Indels>, score: usize, feasible: Band,
        from_m: Level, from_gap: Level,
    ) -> Result<Level, Error> {
        let source = from_m.band.union(from_gap.band);
        let band = Band { lo: source.lo - 1, hi: source.hi + 1 }.intersect(feasible);
        if band.lo > band.hi {
            return Ok(Level::EMPTY);
        }
        let nil = T::store(UNREACHABLE);
        let open = matches.view(from_m);
        let (old, dest) = rows.begin(score, band, EMPTY)?;
        let extend = from_gap.view(old);
        for (k, cell) in (band.lo..=band.hi).zip(dest) {
            let last = search.last(k);
            // Insert consumes only query, delete only target. Discard moves
            // leaving the rectangle before choosing the furthest valid move.
            let insert = bounded(open.get(k + 1, nil).into(), last)
                .max(bounded(extend.get(k + 1, EMPTY).insert, last));
            let delete = bounded(open.get(k - 1, nil).into() + 1, last)
                .max(bounded(extend.get(k - 1, EMPTY).delete + 1, last));
            *cell = Indels { insert, delete };
        }
        Ok(rows.seal(EMPTY))
    }
}

#[inline]
fn bounded(offset: i32, last: i32) -> i32 {
    if offset as u32 <= last as u32 { offset } else { UNREACHABLE }
}
