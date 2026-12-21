//! Search with one or two rolling fronts. With two, split an optimal
//! script at the midpoint of its cost. The nearest operation boundary gives
//! an M/M split with cost difference at most P (the largest mismatch or
//! first gap byte cost) unless the midpoint is deep inside a gap. Then use
//! the piece pricing the whole gap on both sides, even if another piece
//! would be cheaper for either half. Splitting at the nearest interior byte
//! gives costs differing by at most that piece's extension. Join only like
//! gap states and refund that piece's opening once.

use super::{Band, Bound, Error, Hit, Kernel, Offset, Ring, Scoring, Search, Strip, live};
use super::super::Path;
use crate::affine::Gap;

// Keep the previous P match levels, but only `extend` indel levels. Don't
// overwrite the oldest until both directions have tested the current level.
struct Window<'a, T> {
    old: &'a mut [Strip<T>],
    next: &'a mut Strip<T>,
}

struct Meeting {
    cost: usize,
    split: Option<Path>,
}

impl<T: Offset> Window<'_, T> {
    fn commit(&mut self, score: usize) {
        let slot = score % self.old.len();
        std::mem::swap(&mut self.old[slot], self.next);
    }

    fn join<const TRACE: bool>(
        &self, other: &Self, search: &Search<'_>, score: usize, gap: Option<Gap>, best: &mut Meeting,
    ) {
        let refund = gap.map_or(0, |g| g.open);
        let rows = if gap.is_some() { 2 } else { 1 };
        // Largest lag first: these candidates have the lowest total cost.
        for lag in (0..=score.min(self.old.len())).rev() {
            let cost = 2 * score - lag - refund;
            if cost >= best.cost { break; }
            let mut check = |f: &Strip<T>, r: &Strip<T>, left, right| {
                f.overlaps::<TRACE>(r, search, rows, |row, k, h| {
                    let q = (h - k) as usize;
                    let t = h as usize;
                    let mut query = q..q;
                    let mut target = t..t;
                    let (mut prefix, mut suffix) = (left, right);
                    if let Some(gap) = gap {
                        // Remove both halves of the gap so both children use
                        // ordinary M endpoints. Any overlap shortens the right
                        // M prefix along its diagonal. If it ate into the gap
                        // itself, a shorter gap would beat this meeting.
                        prefix = f.origin(row, k);
                        suffix = r.origin(row, search.delta() - k);
                        let span = if row == 0 { &mut query } else { &mut target };
                        span.start -= (left - prefix - refund) / gap.extend;
                        span.end += (right - suffix - refund) / gap.extend;
                    }
                    best.split = Some(Path::Split {
                        query, target, left: prefix, right: suffix,
                        starts: search.starts, query_end: search.query.len(), target_end: search.target.len(),
                    });
                })
            };
            let hit = if lag == 0 {
                check(self.next, other.next, score, score)
            } else {
                let slot = (score - lag) % self.old.len();
                check(self.next, &other.old[slot], score, score - lag)
                    || check(&self.old[slot], other.next, score - lag, score)
            };
            if hit {
                // A cheaper untraced gap invalidates any earlier M/M split.
                if !TRACE { best.split = None; }
                best.cost = cost;
                break;
            }
        }
    }
}

impl<T: Offset> Strip<T> {
    fn window(&self, lo: i32, width: usize) -> &[T] {
        &self.cells[(lo - self.lo) as usize..][..width]
    }

    // Reversing both inputs maps k to end-k, without swapping I and D.
    // Reaches need only overlap, not coincide: trimming equal amounts
    // from both prefixes on a diagonal cannot increase their cost.
    // Include the null guards and saturate sums of negative sentinels.
    fn overlaps<const TRACE: bool>(
        &self, other: &Self, search: &Search<'_>, rows: usize, save: impl FnOnce(usize, i32, i32),
    ) -> bool {
        let end = search.delta();
        let lo = self.lo.max(end - (other.lo + other.stride as i32 - 1));
        let hi = (self.lo + self.stride as i32 - 1).min(end - other.lo);
        if lo > hi { return false; }
        let width = (hi - lo + 1) as usize;
        for i in 0..rows {
            let a = i * self.stride + (lo - self.lo) as usize;
            let b = i * other.stride + (end - hi - other.lo) as usize;
            let x = &self.cells[a..][..width];
            let y = &other.cells[b..][..width];
            // Most candidate rows miss. A maximum reduction can check
            // several diagonals at once without branching on every cell.
            let reach = x.iter().zip(y.iter().rev()).map(|(&f, &r)| f.saturating_add(r)).max();
            let end_offset = T::store(search.target.len() as i32);
            if reach.unwrap() >= end_offset {
                if TRACE {
                    // On a tie consume more of the length difference on
                    // the left, keeping a trailing substitution after a repeat.
                    let mut pairs = x.iter().zip(y.iter().rev());
                    let meets = |(&f, &r): (&T, &T)| f.saturating_add(r) >= end_offset;
                    let j = if end > 0 { pairs.rposition(meets) } else { pairs.position(meets) }.unwrap();
                    save(i, lo + j as i32, x[j].into());
                }
                return true;
            }
        }
        false
    }

    // At diagonal k the query reach is h-k. Subtract the first
    // diagonal of each block from its greatest target reach. This
    // overestimates by at most 31 on live blocks. A negative sentinel
    // can only loosen the bound. Saturate its subtraction in wide rows.
    fn query_bound(&self) -> i32 {
        let mut peak = 0;
        for (i, block) in self.cells[..self.stride].chunks(32).enumerate() {
            let h: i32 = block.iter().copied().max().unwrap().into();
            peak = peak.max(h.saturating_sub(self.lo + (32 * i) as i32));
        }
        peak
    }

    fn origin(&self, row: usize, k: i32) -> usize {
        self.cells[(2 + row) * self.stride + (k - self.lo) as usize].into() as usize
    }
}

struct Front<'a, const N: usize, T> {
    matches: Window<'a, T>,
    gaps: [Window<'a, T>; N],
    furthest: i32,
    query_peak: Option<i32>,
}

impl<'a, const N: usize, T: Offset> Front<'a, N, T> {
    // None means a score-zero root already reached an allowed endpoint.
    fn start<const REVERSE: bool, const TRACE: bool>(
        ring: &'a mut Ring<T>, search: &Search<'_>, lag: usize, gaps: [Gap; N], first: Option<i32>, reach: usize,
    ) -> Result<Option<Self>, Error> {
        let starts = search.starts.intersect(search.feasible(reach));
        let lo = starts.lo;
        let width = (starts.hi - lo + 1) as usize;
        // Reuse one ring per direction. Each piece needs its own extension
        // history and one pending I/D pair; only the match history is shared.
        let count = lag + gaps.iter().map(|g| g.extend + 1).sum::<usize>();
        ring.ensure_slots(count)?;
        let (matches, mut rest) = ring.slots[..count].split_at_mut(lag);
        let mut windows = gaps.map(|gap| Window {
            old: rest.split_off_mut(..gap.extend).unwrap(),
            next: rest.split_off_first_mut().unwrap(),
        });
        let root = &mut matches[0];
        root.prepare(lo, width, lag + 1, 1)?;
        let initial = live(&mut root.cells[..root.stride], lag + 1);
        let furthest = if let Some(first) = first {
            // The pinned, forward root was already extended by the caller.
            debug_assert_eq!(width, 1);
            initial[0] = T::store(first);
            first
        } else {
            for (k, h) in (lo..).zip(&mut *initial) { *h = T::store(k.max(0)); }
            if search.extend_row::<REVERSE, T>(0, lo, initial, None).is_some() { return Ok(None); }
            initial.iter().copied().max().unwrap().into()
        };
        // Every predecessor, including negative levels, must cover the
        // full root interval plus the growth allowed by its readers' lags.
        for m in &mut matches[1..] {
            m.prepare(lo, width, lag + 1, 1)?;
            m.cells[..m.stride].fill(T::NIL);
        }
        for (window, gap) in windows.iter_mut().zip(gaps) {
            for g in &mut *window.old {
                g.prepare(lo, width, gap.extend + 1, if TRACE && gap.open != 0 { 4 } else { 2 })?;
                g.cells[..2 * g.stride].fill(T::NIL);
            }
        }
        Ok(Some(Self {
            matches: Window { old: matches, next: &mut ring.next },
            gaps: windows,
            furthest, query_peak: None,
        }))
    }

    fn advance<const REVERSE: bool, const TRACE: bool, const MEET: bool>(
        &mut self, search: &Search<'_>, score: usize, band: Band, scoring: &Scoring<N>,
    ) -> Result<bool, Error> {
        let lo = band.lo;
        let width = (band.hi - lo + 1) as usize;
        let history = &self.matches.old;
        let lag = history.len();
        let from = |cost: usize| &history[(score + lag - cost) % lag];
        let subs = from(scoring.mismatch).window(lo, width);
        let m = &mut self.matches.next;
        m.prepare(lo, width, lag + 1, 1)?;
        let dest = live(&mut m.cells[..m.stride], lag + 1);
        for (i, window) in self.gaps.iter_mut().enumerate() {
            let gap = scoring.gaps[i];
            let opening = gap.open + gap.extend;
            let source = from(opening).window(lo - 1, width + 2);
            let prev = &window.old[score % gap.extend];
            let (ins, del) = prev.read_pair(lo, width, 0);
            let trace = (TRACE && gap.open != 0).then_some((prev, score.saturating_sub(opening)));
            let out = window.next.write(lo, width, gap.extend + 1, trace)?;
            let kernel = Kernel { search, lo, source, ins, del, out };
            kernel.update::<TRACE>(subs, dest, i != 0, self.furthest);
        }
        if MEET {
            let hit = search.extend_row::<REVERSE, T>(score, lo, dest, None);
            // M dominates both indel states. Until the two maxima can span the
            // target, no pair of diagonals in the entire history can overlap.
            self.furthest = self.furthest.max(dest.iter().copied().max().unwrap_or_default().into());
            Ok(hit.is_some())
        } else {
            Ok(search.extend_row::<REVERSE, T>(score, lo, dest, Some(&mut self.furthest)).is_some())
        }
    }

    // Between the first possible target overlap and retirement, visit
    // the retained M strips once and each new one once.
    // A gap is bounded by M at its own price, even if a newer price
    // has no live cell on that diagonal.
    fn query_bound(&mut self) -> i32 {
        let old = self.query_peak.unwrap_or_else(|| {
            self.matches.old.iter().map(Strip::query_bound).max().unwrap()
        });
        let peak = old.max(self.matches.next.query_bound());
        self.query_peak = Some(peak);
        peak
    }

    fn sweep<const REVERSE: bool>(
        &mut self, search: &Search<'_>, scoring: &Scoring<N>, scores: std::ops::RangeInclusive<usize>, clip: Band,
    ) -> Result<Option<usize>, Error> {
        for s in scores {
            let remaining = (scoring.limit - s) / scoring.min_extend;
            let band = search.band(search.starts, scoring.radius(s), remaining).intersect(clip);
            if self.advance::<REVERSE, false, false>(search, s, band, scoring)? { return Ok(Some(s)); }
            self.commit(s);
        }
        Ok(None)
    }

    fn commit(&mut self, score: usize) {
        self.matches.commit(score);
        for window in &mut self.gaps { window.commit(score); }
    }
}

// Distance between the two sets of diagonals. Overlapping intervals
// need no drift, even if their outer endpoints are far apart.
fn separation(search: &Search<'_>) -> i32 {
    (search.starts.lo - search.ends.hi).max(search.ends.lo - search.starts.hi).max(0)
}

// A loose free-end bound can seed many diagonals that could never
// return at a low cost. Probe only if this at least halves the root
// band. A miss must widen all the way to the caller's bound.
pub(super) fn initial_budget<const N: usize>(
    search: &Search<'_>, scoring: &Scoring<N>, pad: usize,
) -> usize {
    let limit = scoring.limit;
    if search.starts.lo == search.starts.hi { return limit; }
    let initial = (search.query.len().min(search.target.len()) / 8 * scoring.min_extend)
        .max(64).max(4 * pad).min(limit);
    let width = |budget: usize| {
        let roots = search.starts.intersect(search.feasible(budget / scoring.min_extend));
        roots.hi - roots.lo + 1
    };
    let probe = initial < limit && scoring.radius(initial) >= separation(search)
        && width(initial) <= width(limit) / 2;
    if probe { initial } else { limit }
}

pub(super) fn with_budget<const N: usize>(
    search: &Search<'_>, scoring: &Scoring<N>, pad: usize,
    mut attempt: impl FnMut(usize) -> Result<Option<Hit>, Error>,
) -> Result<Option<Hit>, Error> {
    let limit = scoring.limit;
    let mut budget = initial_budget(search, scoring, pad);
    loop {
        let hit = attempt(budget)?;
        if hit.is_some() || budget == limit { return Ok(hit); }
        budget = budget.saturating_mul(3).min(limit);
    }
}

pub(super) fn free_score<const N: usize, const REVERSE: bool, T: Offset>(
    rings: &mut [Ring<T>; 2], input: &Search<'_>, scoring: &Scoring<N>, pad: usize,
) -> Result<Option<Hit>, Error> {
    let forward;
    let input = if REVERSE {
        forward = input.reversed();
        &forward
    } else {
        input
    };
    // Test maximum reach along the longer required span. For infix,
    // the target maxima alone can overlap from score zero.
    let (query_span, target_span) = input.spans();
    let transposed;
    let problem = if query_span > target_span {
        let flip = |band: Band| Band { lo: -band.hi, hi: -band.lo };
        transposed = Search {
            query: input.target, target: input.query,
            starts: flip(input.starts), ends: flip(input.ends), ..*input
        };
        &transposed
    } else {
        input
    };

    with_budget(problem, scoring, pad, |limit| {
        let bound = Bound::new(limit);
        search::<N, false, false, T>(rings, problem, scoring, bound, None, limit)
    })
}

// Only a score request can discard ties with a legal trial. Check every
// placement below its cost, not just the diagonals that supplied the bound.
pub(super) fn bounded<const N: usize, const REVERSE: bool, T: Offset>(
    rings: &mut [Ring<T>; 2], search: &Search<'_>, mut scoring: Scoring<N>, pad: usize, first: i32, clip: Band,
) -> Result<Option<Hit>, Error> {
    let hit = |score| Hit { score, path: Path::ScoreOnly };
    let reach = scoring.limit / scoring.min_extend;
    let [main, trial] = rings;
    let mut probe = || {
        let narrow = Search { starts: search.starts.intersect(clip), ..*search };
        let Some(mut f) = Front::start::<REVERSE, false>(trial, &narrow, pad, scoring.gaps, None, reach)? else {
            return Ok(Some(0));
        };
        f.sweep::<REVERSE>(&narrow, &scoring, 1..=scoring.limit, clip)
    };
    let (mut front, done, upper) = if search.starts.lo == search.starts.hi {
        // A pinned start is cheap. Skip the trial when the rolling
        // reach bound suggests we may already be halfway across.
        let mut front = Front::start::<REVERSE, false>(main, search, pad, scoring.gaps, Some(first), reach)?
            .expect("the caller already extended the pinned start");
        let n = search.query.len().min(search.target.len());
        let done = (n / 20).max(64).min(scoring.limit);
        if let Some(s) = front.sweep::<REVERSE>(search, &scoring, 1..=done, Band::ALL)? { return Ok(Some(hit(s))); }
        let upper = if done < scoring.limit && front.furthest < (n / 2) as i32 {
            probe()?
        } else {
            None
        };
        (front, done, upper)
    } else {
        // With many legal starts the bound must precede root allocation.
        let Some(bound) = probe()? else {
            return free_score::<N, REVERSE, T>(rings, search, &scoring, pad);
        };
        if bound == 0 || scoring.radius(bound - 1) < separation(search) { return Ok(Some(hit(bound))); }
        let reach = (bound - 1) / scoring.min_extend;
        let Some(front) = Front::start::<REVERSE, false>(main, search, pad, scoring.gaps, None, reach)? else {
            return Ok(Some(hit(0)));
        };
        (front, 0, Some(bound))
    };
    if let Some(s) = upper {
        // A pinned search has already ruled out zero. A free-start
        // trial checked for zero before allocating the unrestricted roots.
        scoring.limit = s - 1;
    }
    let better = front.sweep::<REVERSE>(search, &scoring, done + 1..=scoring.limit, Band::ALL)?;
    Ok(better.or(upper).map(hit))
}

// TRACE saves M/M splits; ORIGINS also saves the two ends of a winning
// gap. Without its origins a gap meeting supplies only an exact score.
pub(super) fn search<const N: usize, const TRACE: bool, const ORIGINS: bool, T: Offset>(
    rings: &mut [Ring<T>; 2], search: &Search<'_>, scoring: &Scoring<N>, bound: Bound, first: Option<i32>,
    max_radius: usize,
) -> Result<Option<Hit>, Error> {
    let gaps = scoring.gaps;
    let limit = bound.limit;
    let lag = gaps.iter().fold(scoring.mismatch, |p, g| p.max(g.open + g.extend));
    let hit = |score| if first.is_some() {
        Hit::wavefront(score, search.query.len(), search.target.len())
    } else {
        Hit { score, path: Path::ScoreOnly }
    };
    let [left, right] = rings;
    // Only a recovery trial can cap a cone more tightly than the cost.
    // Apply the same cap to the roots and to both sides of every row.
    let reach = (limit / scoring.min_extend).min(max_radius);
    let Some(mut f) = Front::start::<false, ORIGINS>(left, search, lag, gaps, first, reach)? else {
        return Ok(Some(hit(0)));
    };
    // With a tight bound the return cone shrinks the second half of a
    // forward search about as much as meeting in the middle would. Avoid
    // the reverse buffers and scans, but still search to an exact endpoint.
    if !TRACE && bound.likely_tight {
        let scoring = Scoring { limit, ..*scoring };
        return Ok(f.sweep::<false>(search, &scoring, 1..=limit, Band::ALL)?.map(hit));
    }

    let reverse = search.reversed();
    let Some(mut r) = Front::start::<true, ORIGINS>(right, &reverse, lag, gaps, None, reach)? else {
        return Ok(Some(hit(0)));
    };
    let separation = separation(search);
    let mut best = Meeting { cost: limit + 1, split: None };
    let mut s = 1;
    // With larger half s, an M/M split costs at least 2s-P, and an
    // indel split at least 2s-extend-open. The first overlap need not win.
    while 2 * s < best.cost + lag {
        let radius = scoring.radius(s).min(reach as i32);
        let remaining = ((limit - s) / scoring.min_extend).min(reach);
        let left = search.band(search.starts, radius, remaining);
        let right = reverse.band(reverse.starts, radius, remaining);
        if f.advance::<false, ORIGINS, true>(search, s, left, scoring)?
            || r.advance::<true, ORIGINS, true>(&reverse, s, right, scoring)?
        {
            return Ok(Some(hit(s)));
        }
        // Only project during traceback. Score-only searches already
        // orient broad free ends by the longer mandatory span.
        // Once 2s reaches the incumbent, fewer than half a lag of
        // further rounds remain. Skip the projection, never the joins.
        // Rising s and falling best.cost make retirement permanent.
        if radius >= separation - radius && f.furthest >= search.target.len() as i32 - r.furthest
            && (!TRACE || 2 * s >= best.cost || f.query_bound() >= search.query.len() as i32 - r.query_bound())
        {
            for (i, &gap) in gaps.iter().enumerate() {
                if gap.open != 0 && s >= gap.open + gap.extend {
                    f.gaps[i].join::<ORIGINS>(&r.gaps[i], search, s, Some(gap), &mut best);
                }
            }
            f.matches.join::<TRACE>(&r.matches, search, s, None, &mut best);
        }
        f.commit(s);
        r.commit(s);
        s += 1;
    }
    Ok((best.cost <= limit).then(|| {
        let mut result = hit(best.cost);
        if let Some(split) = best.split { result.path = split; }
        result
    }))
}

#[cfg(test)]
mod tests;
