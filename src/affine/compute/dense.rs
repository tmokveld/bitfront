//! Short score lags: each input is a contiguous slice with null guards.
//! Compute all I, D and M seeds for a piece together, then extend M. The
//! lookups in the vectorizable part don't depend on individual offsets.

use super::{Band, Error, Goal, Hit, Path, Rows, Scoring, Search, Workspace};
use crate::wavefront::word_at;

mod bidirectional;
mod offsets;
mod regions;

use offsets::Storage;
pub(super) use offsets::{Offset, Scratch};

// `recent` has one bit per predecessor lag. A gap opening also needs
// one diagonal of padding for its shifted read. Longer lags use sparse
// score events, not larger rings proportional to caller penalties.
pub(super) const MAX_LAG: usize = u64::BITS as usize;

// Budget the retained M offsets, not the rolling fronts or the output.
// At level s the narrower of the start and return cones has radius at
// most min(s, score - s) / extend. Summing both slopes bounds the average
// width. For two pieces the cheaper extension can make this pessimistic:
// the two radii sum to at most score / extend, and their centres are
// `drift` diagonals apart. Count null guards on every row.
const TRACE_CELLS: usize = 12 * 1024 * 1024 / size_of::<i32>();

fn trace_cells(search: &Search<'_>, score: usize, extend: usize, pad: usize, drift: usize) -> usize {
    let starts = (search.starts.hi - search.starts.lo) as usize;
    let ends = (search.ends.hi - search.ends.lo) as usize;
    // Widen both cones by the larger free interval, or use just the
    // narrower edge's cone for every level. Drift is only used globally.
    let span = (starts.max(ends) + score.div_ceil(2 * extend))
        .min(starts.min(ends) + score / extend - drift);
    (score + 1).saturating_mul(1 + 2 * pad + span)
}

// Compare the guarded global M cone plus its row descriptors with the
// grid's direct history. This is a scheduling estimate, not an allocation
// bound: a reused aligner may already have promoted its offsets to i32.
pub(super) fn compact_history(search: &Search<'_>, scoring: &Scoring<1>) -> Option<usize> {
    let score = scoring.limit;
    if !Scratch::fits(search, score) { return None; }
    let pad = guard(scoring, search, score)?;
    let cells = trace_cells(search, score, scoring.min_extend, pad, 0);
    Some(cells * size_of::<i16>() + (score + 1) * size_of::<super::Level>())
}

// A different lag, penalty unit or extension can change where traceback
// splits. Reduce only if both searches would retain the whole winning
// history. Sparse event searches never split.
pub(super) fn singletrack<const N: usize>(search: &Search<'_>, scoring: &Scoring<N>, cost: usize) -> bool {
    guard(scoring, search, scoring.limit)
        .is_none_or(|pad| trace_cells(search, cost, scoring.min_extend, pad, 0) <= TRACE_CELLS)
}

struct History {
    pad: usize,
    max_cells: usize,
    clip: Band,
}

#[derive(Default)]
struct Buffers<T> {
    matches: Rows<T>,
    null: Vec<T>,
    rings: [Ring<T>; 2],
}

#[derive(Default)]
struct Ring<T> {
    slots: Vec<Strip<T>>,
    next: Strip<T>,
}

#[derive(Default)]
struct Strip<T> {
    lo: i32,
    stride: usize,
    cells: Vec<T>,
}

fn grow<T: Offset>(cells: &mut Vec<T>, n: usize) -> Result<(), Error> {
    if cells.len() < n {
        cells.try_reserve(n - cells.len())?;
        cells.resize(n, T::NIL);
    }
    Ok(())
}

// A band expands by at most one diagonal per unit cost. Padding by the
// reader's lag plus its neighbor displacement covers every future window.
#[inline(always)]
fn live<T: Offset>(row: &mut [T], guard: usize) -> &mut [T] {
    let (left, rest) = row.split_at_mut(guard);
    let (body, right) = rest.split_at_mut(rest.len() - guard);
    // A guard has few cells. Hide the constant, or on some targets the
    // compiler turns these stores into calls that cost more than the row.
    let nil = [std::hint::black_box(T::NIL); 8];
    for side in [left, right] {
        for block in side.as_chunks_mut().0 { *block = nil; }
        if let Some(last) = side.last_chunk_mut() { *last = nil; } else { side.fill(nil[0]); }
    }
    body
}

impl<T: Offset> Strip<T> {
    fn prepare(&mut self, lo: i32, width: usize, guard: usize, rows: usize) -> Result<(), Error> {
        self.lo = lo - guard as i32;
        self.stride = width + 2 * guard;
        grow(&mut self.cells, rows * self.stride)
    }

    // Inline so the kernel can eliminate the origin streams entirely for
    // scoring and Singletrack, and see the slice lengths before its loop.
    #[inline(always)]
    fn write<'a>(
        &'a mut self, lo: i32, width: usize, guard: usize, trace: Option<(&'a Self, usize)>,
    ) -> Result<Output<'a, T>, Error> {
        self.prepare(lo, width, guard, if trace.is_some() { 4 } else { 2 })?;
        let (offsets, extra) = self.cells.split_at_mut(2 * self.stride);
        let (i, d) = offsets.split_at_mut(self.stride);
        let origins = trace.map(|(prev, before)| {
            let (ins, del) = prev.read_pair(lo, width, 2);
            let (i, d) = extra.split_at_mut(self.stride);
            Origins {
                before: T::store(before as i32), ins, del,
                out_i: &mut i[guard..][..width], out_d: &mut d[guard..][..width],
            }
        });
        Ok(Output { insert: live(i, guard), delete: live(d, guard), origins })
    }

    // The origin pair follows the reach pair and shifts by the same diagonals.
    fn read_pair(&self, lo: i32, width: usize, row: usize) -> (&[T], &[T]) {
        let first = (lo - self.lo) as usize;
        let (i, d) = self.cells[row * self.stride..].split_at(self.stride);
        (&i[first+1..][..width], &d[first-1..][..width])
    }
}

impl<T: Offset> Ring<T> {
    fn ensure_slots(&mut self, stride: usize) -> Result<(), Error> {
        if self.slots.len() < stride {
            self.slots.try_reserve(stride - self.slots.len())?;
            self.slots.resize_with(stride, Strip::default);
        }
        Ok(())
    }
}

#[inline(always)]
fn legal<T: Offset>(h: T, edge: T) -> T {
    if h <= edge { h } else { T::NIL }
}

struct Output<'a, T> {
    insert: &'a mut [T],
    delete: &'a mut [T],
    origins: Option<Origins<'a, T>>,
}

// Track the M score immediately before each open gap, only in the rolling
// gap rows. A new gap takes `before`; an extension inherits its origin.
struct Origins<'a, T> {
    before: T,
    ins: &'a [T],
    del: &'a [T],
    out_i: &'a mut [T],
    out_d: &'a mut [T],
}

// Keep the substitution input and the merge into a previous piece in
// separate monomorphizations, so neither loop has a conditional load of M.
struct Kernel<'a, T> {
    search: &'a Search<'a>,
    lo: i32,
    source: &'a [T],
    ins: &'a [T],
    del: &'a [T],
    out: Output<'a, T>,
}

impl<T: Offset> Kernel<'_, T> {
    // A paid step advances the target by at most one. The leftmost
    // diagonal has the nearest edge, so one test can clear a whole row.
    // Share the vector loops across direction, piece count and history
    // policy. Keep the no-origins case static so LLVM can vectorize it.
    #[inline(never)]
    fn update<const ORIGINS: bool>(mut self, subs: &[T], dest: &mut [T], merge: bool, upper: i32) {
        if !ORIGINS { self.out.origins = None; }
        match (merge, upper < self.search.last(self.lo)) {
            (false, true) => self.apply::<false, true>(subs, dest),
            (false, false) => self.apply::<false, false>(subs, dest),
            (true, true) => self.apply::<true, true>(subs, dest),
            (true, false) => self.apply::<true, false>(subs, dest),
        }
    }

    #[inline(always)]
    fn apply<const MERGE: bool, const INTERIOR: bool>(self, subs: &[T], dest: &mut [T]) {
        let width = dest.len();
        let source = &self.source[..width + 2];
        let ins = &self.ins[..width];
        let del = &self.del[..width];
        let out_i = &mut self.out.insert[..width];
        let out_d = &mut self.out.delete[..width];
        let mut origins = self.out.origins;
        let subs = &subs[..width];
        for i in 0..width {
            let edge = if INTERIOR { T::MAX } else { T::store(self.search.last(self.lo + i as i32)) };
            let insert = legal(source[i + 2], edge).max(legal(ins[i], edge));
            let delete = legal(source[i] + T::ONE, edge).max(legal(del[i] + T::ONE, edge));
            out_i[i] = insert;
            out_d[i] = delete;
            if let Some(o) = &mut origins {
                o.out_i[i] = std::hint::select_unpredictable(insert == source[i + 2], o.before, o.ins[i]);
                o.out_d[i] = std::hint::select_unpredictable(delete == source[i] + T::ONE, o.before, o.del[i]);
            }
            let other = if MERGE { dest[i] } else { legal(subs[i] + T::ONE, edge) };
            dest[i] = insert.max(delete).max(other);
        }
    }
}

impl<const N: usize> Scoring<N> {
    // Splitting a gap can't reach further than pricing the entire length
    // with the cheapest piece. Invert each cost and take the wider cone.
    fn radius(&self, score: usize) -> i32 {
        self.gaps.iter().map(|g| score.saturating_sub(g.open) / g.extend).max().unwrap() as i32
    }
}

pub(super) struct Bound {
    pub(super) limit: usize,
    // A dispatch hint only. Never use it to discard a diagonal or a score.
    pub(super) likely_tight: bool,
    // The priced script puts a long gap across its midpoint. This only
    // schedules origin tracking. The meeting must still find the split.
    mid_gap: bool,
}

impl Bound {
    fn new(limit: usize) -> Self { Self { limit, likely_tight: false, mid_gap: false } }
}

impl Search<'_> {
    // Price a legal script near the overlap of the two edges or between
    // their nearest tips. Only the cost is usable: even an optimal trial
    // can miss the preferred endpoint, and a miss proves nothing.
    fn trial_band(&self, steps: usize) -> Option<Band> {
        let n = self.query.len().min(self.target.len());
        let margin = (n.isqrt() / 4).max(8);
        let a = self.starts.lo.max(self.ends.lo);
        let b = self.starts.hi.min(self.ends.hi);
        let width = 1 + a.abs_diff(b) as usize + 2 * margin;
        (width <= (n / 8).min(steps / 4)).then(|| Band {
            lo: a.min(b).saturating_sub(margin as i32),
            hi: a.max(b).saturating_add(margin as i32),
        })
    }

    // Reachable from an allowed start, still able to pay for an allowed end.
    fn band(&self, starts: Band, radius: i32, remaining: usize) -> Band {
        Band {
            lo: starts.lo.saturating_sub(radius),
            hi: starts.hi.saturating_add(radius),
        }.intersect(self.feasible(remaining))
    }

    /// Price one real script from a pinned start to tighten the return
    /// cone. Also count the exact pairs witnessed before clipping. A
    /// bad guess only widens the cone. Never use the script as an answer
    /// or its positions as anchors in the exact search.
    pub(super) fn script_bound<const N: usize, const WIDE: bool>(
        &self, first: usize, scoring: &Scoring<N>,
    ) -> (Bound, usize) {
        let mut matched = first;
        let Scoring { mismatch, gaps, limit, .. } = *scoring;
        let gap = |len: usize| gaps.iter().map(|g| g.open + len * g.extend).min().unwrap();
        let (mut q, mut t) = (&self.query[first..], &self.target[first..]);
        let mut cost = 0;
        let mut unsupported = 0;
        let mut long_gap = 0..0;
        let mut retries = if WIDE && self.query.len() >= 512 { 8 } else { 0 };
        let window = (self.query.len() / 4).clamp(64, 2048);
        while q.len().min(t.len()) >= 8 && cost < limit {
            let a = u64::from_le_bytes(*q.first_chunk().unwrap());
            let b = u64::from_le_bytes(*t.first_chunk().unwrap());
            if (a ^ b) as u8 == 0 {
                // These words were just fetched for the lookahead. Long
                // equal stretches can advance a whole block at a time.
                let same = if a == b {
                    8 + crate::wavefront::common_end::<false>(&q[8..], &t[8..])
                } else {
                    (a ^ b).trailing_zeros() as usize / 8
                };
                matched += same;
                q = &q[same..];
                t = &t[same..];
                continue;
            }
            // Try a substitution, then a short indel, using five bytes
            // of lookahead in the same pair of machine words.
            const MASK: u64 = (1 << 40) - 1;
            if ((a ^ b) >> 8) & MASK != 0 {
                let mut shift: i32 = 0;
                for n in 1..=3 {
                    if ((a >> (8 * n)) ^ b) & MASK == 0 { shift = n; break; }
                    if ((b >> (8 * n)) ^ a) & MASK == 0 { shift = -n; break; }
                }
                if shift != 0 {
                    cost += gap(shift.unsigned_abs() as usize);
                    q = &q[shift.max(0) as usize..];
                    t = &t[(-shift).max(0) as usize..];
                    continue;
                }
                // A second estimate can afford another few offsets.
                if WIDE {
                    let nearby = |a: &[u8], b: &[u8]| {
                        (4..=12.min(b.len() - 5)).find(|&k| b[k..k + 5] == a[..5])
                    };
                    if let Some(k) = nearby(q, t) {
                        cost += gap(k);
                        t = &t[k..];
                        continue;
                    }
                    if let Some(k) = nearby(t, q) {
                        cost += gap(k);
                        q = &q[k..];
                        continue;
                    }
                }
                // The remaining length difference predicts a long gap.
                // Also allow a word's worth of drift in the suffix.
                let d = q.len().abs_diff(t.len());
                if d > 8 {
                    let (long, short) = if q.len() > t.len() { (&mut q, t) } else { (&mut t, q) };
                    let end = (d + 8 + 6).min(long.len());
                    if let Some(i) = long[d - 8..end].windows(6).position(|w| w == &short[..6]) {
                        let len = d - 8 + i;
                        let start = cost;
                        cost += gap(len);
                        long_gap = start..cost;
                        *long = &long[len..];
                        continue;
                    }
                }
                // Only the secondary dispatch estimate looks farther
                // for an offset. Charge the skipped bytes as a real gap.
                if retries > 0 && q.len().min(t.len()) >= 12 {
                    retries -= 1;
                    let shift = |long: &[u8], short: &[u8]| {
                        let end = long.len().min(window + 12);
                        memchr::memmem::find(&long[1..end], &short[..12]).map(|k| k + 1)
                    };
                    if let Some(k) = shift(q, t) {
                        cost += gap(k);
                        q = &q[k..];
                        continue;
                    }
                    if let Some(k) = shift(t, q) {
                        cost += gap(k);
                        t = &t[k..];
                        continue;
                    }
                }
                // Neither a substitution nor a shift restored a short match.
                // Runs of these charges often mean the script lost its place.
                unsupported += mismatch;
            }
            q = &q[1..];
            t = &t[1..];
            cost += mismatch;
        }
        let supported = cost - unsupported;
        // A tight caller can stop the loop on the last edit. The
        // conservative tail charge below would hide that exact fit.
        let exact_tail = cost == limit && long_gap.contains(&(limit / 2)) && q == t;
        if cost < limit && self.ends.lo == self.ends.hi {
            // With fewer than eight pairs left, count actual unequal
            // bytes. The last paid gap can go before or after this tail.
            let (short, long) = if q.len() < t.len() { (q, t) } else { (t, q) };
            let errors = |s: &[u8]| s.iter().zip(short).filter(|(a, b)| a != b).count();
            let shifted = &long[long.len() - short.len()..];
            cost += errors(long).min(errors(shifted)) * mismatch;
        } else {
            cost += q.len().min(t.len()) * mismatch;
        }
        // After pairing the shorter remainder, pay only for the part
        // of the longer tail needed to reach a legal end diagonal.
        let k = self.delta() + q.len() as i32 - t.len() as i32;
        let tail = k.abs_diff(k.clamp(self.ends.lo, self.ends.hi)) as usize;
        if tail != 0 { cost += gap(tail); }
        let mid_gap = exact_tail || (cost <= limit && long_gap.contains(&(cost / 2)));
        let limit = cost.min(limit);
        // Forward pruning is competitive only with little slack. Require
        // lookahead to support at least 7/8 of the budget, and don't trust
        // substitutions when two opposing gaps would cost less.
        let likely_tight = supported >= limit - limit / 8 && mismatch <= 2 * gap(1);
        (Bound { limit, likely_tight, mid_gap }, matched)
    }

    // A mismatch in the first word advances by at most seven bytes after
    // a paid step. Only the slow path can increase this upper bound more.
    // Rolling fronts used for meetings need an exact maximum instead.
    #[inline]
    fn extend_row<const REVERSE: bool, T: Offset>(
        &self, score: usize, lo: i32, row: &mut [T], mut upper: Option<&mut i32>,
    ) -> Option<Hit> {
        if let Some(high) = upper.as_deref_mut() { *high = high.saturating_add(8); }
        for (k, slot) in (lo..).zip(row) {
            let mut h = (*slot).into();
            // Unreachable diagonals have no bytes to extend in either direction.
            if h < 0 { continue; }
            if let (Some(a), Some(b)) = (word_at::<REVERSE>(self.query, h - k), word_at::<REVERSE>(self.target, h)) {
                let diff = a ^ b;
                if diff != 0 {
                    let bits = if REVERSE { diff.leading_zeros() } else { diff.trailing_zeros() };
                    *slot = T::store(h + (bits / 8) as i32);
                    continue;
                }
                h += 8;
            }
            if let Some(hit) = self.extend::<REVERSE>(score, k, &mut h) {
                *slot = T::store(h);
                return Some(hit);
            }
            *slot = T::store(h);
            if let Some(high) = upper.as_deref_mut() { *high = (*high).max(h); }
        }
        None
    }
}

pub(super) fn guard<const N: usize>(scoring: &Scoring<N>, search: &Search<'_>, max_score: usize) -> Option<usize> {
    let mut pad = scoring.mismatch;
    for g in scoring.gaps { pad = pad.max(g.cost(1)?.checked_add(1)?); }
    let size = search.query.len() + search.target.len();
    // Leave room for both guards in a signed band width. Even a script
    // paying a separate gap opening per byte must fit the bound arithmetic.
    (pad <= MAX_LAG && max_score < i32::MAX as usize
        && size < i32::MAX as usize - 2 * (MAX_LAG + 1)
        && size <= usize::MAX / MAX_LAG).then_some(pad)
}

#[inline]
fn begin<T: Offset>(
    rows: &mut Rows<T>, score: usize, band: Band, pad: usize, max_cells: usize,
) -> Result<(&[T], &mut [T]), Error> {
    let padded = Band { lo: band.lo - pad as i32, hi: band.hi + pad as i32 };
    let (old, dest) = rows.begin_capped(score, padded, T::NIL, max_cells)?;
    Ok((old, live(dest, pad)))
}

impl Workspace {
    // Both trials include a closest pair of legal diagonals. Clipping can
    // change the first feasible root, so extend that root from its own axis.
    fn clipped<const N: usize, const TRACE: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, history: History,
    ) -> Result<Option<Hit>, Error> {
        let starts = search.starts.intersect(history.clip).intersect(search.feasible(scoring.limit / scoring.min_extend));
        let mut first = starts.lo.max(0);
        if let Some(hit) = search.extend::<false>(0, starts.lo, &mut first) { return Ok(Some(hit)); }
        self.forward::<N, TRACE, false>(search, scoring, starts, first, history)
    }

    // The endpoint search or a split has already proved this cost. Any
    // successful recovery is therefore optimal, even if the band omits
    // other tied starts. On a miss retry with the full cones.
    fn retrace<const N: usize>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, pad: usize,
    ) -> Result<Option<Hit>, Error> {
        let steps = scoring.limit / scoring.min_extend;
        let end = search.ends.lo;
        let start = end.clamp(search.starts.lo, search.starts.hi);
        let drift = end.abs_diff(start) as usize;
        if drift > steps / 8 { return Ok(None); }

        // Allow more drift when the starting position is still unknown.
        let margin = if search.starts.lo == search.starts.hi { steps.isqrt() / 2 } else { steps.isqrt() };
        if margin < 8 { return Ok(None); }
        let rows = scoring.limit + 1;
        let width = 1 + drift + 2 * (pad + margin);
        if width > TRACE_CELLS / rows {
            // Even the trial history is too large. Restrict both rolling
            // fronts instead, keeping the original free starts for the child.
            let bound = Bound::new(scoring.limit);
            return self.scratch.meet::<N, true, true>(search, &scoring, bound, None, drift + margin);
        }
        let clip = Band {
            lo: start.min(end).saturating_sub(margin as i32),
            hi: start.max(end).saturating_add(margin as i32),
        };
        self.clipped::<N, true>(search, scoring, History { pad, max_cells: rows * width, clip })
    }

    fn free_trace<const N: usize>(
        &mut self, search: &Search<'_>, mut scoring: Scoring<N>, pad: usize,
    ) -> Result<Option<Hit>, Error> {
        let fits = |cost| trace_cells(search, cost, scoring.min_extend, pad, 0) <= TRACE_CELLS;
        if let Some(clip) = search.trial_band(scoring.limit / scoring.min_extend) {
            let history = History { pad, max_cells: usize::MAX, clip };
            if let Some(hit) = self.clipped::<N, false>(search, scoring, history)? {
                scoring.limit = hit.score;
                if fits(hit.score) {
                    return self.run::<N, true, false>(search, scoring, hit.score);
                }
            }
        }

        let (limit, q, t) = if search.ends.lo == search.ends.hi {
            // A suffix has no end tie to resolve. Start at its single end.
            let Some(hit) = self.run::<N, false, true>(&search.reversed(), scoring, scoring.limit)? else {
                return Ok(None);
            };
            (hit.score, search.query.len(), search.target.len())
        } else {
            let Some(hit) = bidirectional::with_budget(search, &scoring, pad, |budget| {
                self.run::<N, false, false>(search, scoring, budget)
            })? else { return Ok(None) };
            let Path::Wavefront { query_end, target_end, .. } = hit.path else {
                unreachable!("a rolling endpoint search always returns a wavefront")
            };
            (hit.score, query_end, target_end)
        };
        // Base the choice on the optimum, not the caller's cutoff. Small
        // alignments must follow the same unrestricted Singletrack ties.
        let exact = Scoring { limit, ..scoring };
        if fits(limit) {
            // Each legal end has a unique diagonal. Keep the original
            // rectangle but shrink the return cone to this winner. Every
            // predecessor of a retained cell is also inside the cone:
            // moving one diagonal costs at least one extension. This keeps
            // Singletrack ties even when a tighter cutoff skips the replay.
            let k = t as i32 - q as i32;
            let pinned = Search { ends: Band { lo: k, hi: k }, ..*search };
            let max_cells = trace_cells(&pinned, limit, scoring.min_extend, pad, 0);
            return self.clipped::<N, true>(&pinned, exact, History { pad, max_cells, clip: Band::ALL });
        }
        self.recover_endpoint(search, exact, q, t)
    }

    fn recover_endpoint<const N: usize>(
        &mut self, search: &Search<'_>, exact: Scoring<N>, q: usize, t: usize,
    ) -> Result<Option<Hit>, Error> {
        let pinned = Search::pinned(&search.query[..q], &search.target[..t], search.starts, Goal::Recover);
        self.run::<N, true, false>(&pinned, exact, exact.limit)
    }

    pub(super) fn dense<const N: usize, const TRACE: bool, const REVERSE: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, pad: usize,
        starts: Band, first: i32,
    ) -> Result<Option<Hit>, Error> {
        let Scoring { min_extend, limit, .. } = scoring;
        let anchored = !REVERSE && search.starts.lo == search.starts.hi;
        let global = anchored && search.ends.lo == search.ends.hi;
        let recovering = search.goal == Goal::Recover;
        if (!REVERSE || search.goal == Goal::Score) && search.regional() {
            // The seed index scans the original bytes. Score alone is
            // invariant under changing which of the free edges goes first.
            let forward = REVERSE.then(|| search.reversed());
            let probe = forward.as_ref().unwrap_or(search);
            if let std::ops::ControlFlow::Break(result) = self.seeded::<N, TRACE>(probe, scoring, pad)? {
                return Ok(result);
            }
        }
        // With many free starts a location search may otherwise carry a
        // full-width row even on very similar inputs. Limit both dimensions
        // of the trial: it must at least halve the initial root count and
        // must fit the narrow band. A miss cannot rule out other placements.
        if !TRACE && !REVERSE && !anchored && search.goal == Goal::Endpoint
            && let Some(clip) = search.trial_band(limit / min_extend)
        {
            let probe = bidirectional::initial_budget(search, &scoring, pad);
            let history = History { pad, max_cells: usize::MAX, clip };
            if probe < limit && let Some(hit) = self.clipped::<N, false>(
                search, Scoring { limit: probe, ..scoring }, history,
            )? {
                // Repeat without the clip to resolve cheaper and tied ends.
                // At or below the initial budget there is no second probe.
                return self.run::<N, false, false>(search, scoring, hit.score);
            }
        }
        if TRACE && recovering {
            if let Some(hit) = self.retrace(search, scoring, pad)? { return Ok(Some(hit)); }
        }
        let bound = if anchored && (global || TRACE) && !recovering && limit > pad
            && search.query.len().min(search.target.len()) - first as usize >= 128
        {
            search.script_bound::<N, false>(first as usize, &scoring).0
        } else {
            Bound::new(limit)
        };
        let mut limit = bound.limit;
        if !TRACE && limit >= 64.max(4 * pad) {
            if global {
                return self.scratch.meet::<N, false, false>(search, &scoring, bound, Some(first), limit);
            }
            if search.goal == Goal::Score {
                let steps = limit / min_extend;
                let reverse = search.reversed();
                let opposite = reverse.starts.intersect(reverse.feasible(steps));
                let width = (starts.hi - starts.lo) as usize;
                let other = (opposite.hi - opposite.lo) as usize;
                // When the opposite edge is broad, bounding one rolling front
                // can be cheaper than seeding and joining two. Amortize the
                // ring setup and trial on sufficiently long inputs only.
                if other > steps / 2 && search.query.len().min(search.target.len()) >= (64 * pad).max(512)
                    && let Some(clip) = search.trial_band(steps)
                {
                    return self.scratch.free::<N, REVERSE>(search, scoring, pad, first, Some(clip));
                }
                // A broad second edge can cost more to seed and sweep than
                // finishing from the first. Very short needles in long
                // haystacks also gain little from halving the search depth.
                if other <= width + steps / 2 && width / 2 <= steps {
                    return self.scratch.free::<N, REVERSE>(search, scoring, pad, first, None);
                }
            }
        }
        let delta = if global { search.ends.lo.unsigned_abs() as usize } else { 0 };
        let cells = |score| trace_cells(search, score, min_extend, pad, if N == 2 { delta } else { 0 });
        if TRACE && cells(limit) > TRACE_CELLS {
            if !global && !recovering {
                return self.free_trace(search, Scoring { limit, ..scoring }, pad);
            }
            let root = global.then_some(first);
            // Carry origins on the first pass when the trial crosses a
            // long gap at half price or drift alone costs at least half.
            let hit = if bound.mid_gap || delta * min_extend >= limit.div_ceil(2) {
                self.scratch.meet::<N, true, true>(search, &scoring, bound, root, limit)
            } else {
                self.scratch.meet::<N, true, false>(search, &scoring, bound, root, limit)
            };
            let Some(hit) = hit? else { return Ok(None) };
            // A loose bound may have sent a small problem here. Decide by
            // the optimum so a successful cutoff never changes tied paths.
            limit = hit.score;
            if cells(limit) > TRACE_CELLS {
                if matches!(hit.path, Path::Split { .. }) { return Ok(Some(hit)); }
                // Only a gap won, and its origins were deferred. Recover
                // them with the now exact bound, reusing the same rings.
                let exact = Bound { limit, likely_tight: true, mid_gap: false };
                return self.scratch.meet::<N, true, true>(search, &scoring, exact, root, limit);
            }
        }

        // Cap the last capacity doubling at this search's cone, not the
        // entire split budget, including for single-piece global histories.
        let max_cells = if TRACE { cells(limit) } else { usize::MAX };
        let history = History { pad, max_cells, clip: Band::ALL };
        self.forward::<N, TRACE, REVERSE>(search, Scoring { limit, ..scoring }, starts, first, history)
    }

    fn forward<const N: usize, const TRACE: bool, const REVERSE: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, starts: Band, first: i32, history: History,
    ) -> Result<Option<Hit>, Error> {
        match self.scratch.select(search, scoring.limit) {
            Storage::Compact(b) => b.forward::<N, TRACE, REVERSE>(search, scoring, starts, first, history),
            Storage::Wide(b) => b.forward::<N, TRACE, REVERSE>(search, scoring, starts, first, history),
        }
    }
}

impl<T: Offset> Buffers<T> {
    fn forward<const N: usize, const TRACE: bool, const REVERSE: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, starts: Band, first: i32, history: History,
    ) -> Result<Option<Hit>, Error> {
        self.matches.clear();
        let Scoring { mismatch, gaps, min_extend, limit } = scoring;
        let History { pad, max_cells, clip } = history;
        let (_, initial) = begin(&mut self.matches, 0, starts, pad, max_cells)?;
        initial[0] = T::store(first);
        for (k, h) in (starts.lo + 1..).zip(&mut initial[1..]) { *h = T::store(k.max(0)); }
        let mut upper = first.max(starts.hi);
        if let Some(hit) = search.extend_row::<REVERSE, T>(0, starts.lo + 1, &mut initial[1..], Some(&mut upper)) {
            return Ok(Some(hit));
        }

        let openings = gaps.map(|g| g.open + g.extend);
        for (g, ring) in gaps.iter().zip(&mut self.rings) {
            if (N > 1 || g.open != 0) && g.open + g.extend <= limit {
                ring.ensure_slots(g.extend)?;
            }
        }
        // A synthetic substitution row is needed only if a gap can be
        // opened before the first mismatch. Width grows at most two per score.
        if openings.iter().any(|&c| c < mismatch && c <= limit) {
            let start_width = (starts.hi - starts.lo + 1) as usize;
            grow(&mut self.null, start_width + 2 * mismatch)?;
        }
        let null = self.null.as_slice();
        // Bit d-1 marks an input at score s-d. No amount of free extension
        // can create a row without a paid predecessor. Skip unreachable
        // scores (especially before the second piece becomes affordable).
        let sub_bit = 1u64 << (mismatch - 1);
        let open_bits = openings.map(|lag| 1u64 << (lag - 1));
        let extend_bits = gaps.map(|g| 1u64 << (g.extend - 1));
        let mut recent = 1u64;
        let mut gap_recent = [0u64; N];
        let mut retired = 0;
        for score in 1..=limit {
            let radius = scoring.radius(score);
            let band = search.band(starts, radius, (limit - score) / min_extend).intersect(clip);
            let lo = band.lo;
            let level = |lag| self.matches.level((score - retired).wrapping_sub(lag));
            let sub = level(mismatch);
            let opens = openings.map(level);
            let (old, dest) = begin(&mut self.matches, score, band, pad, max_cells)?;
            let width = dest.len();
            let subs = sub.map_or(null, |l| l.window(old, lo, width));
            let mut seeded = false;
            for j in 0..N {
                let Some(from) = opens[j] else { continue };
                let gap = gaps[j];
                let extend = gap_recent[j] & extend_bits[j] != 0;
                let active = extend || recent & open_bits[j] != 0;
                gap_recent[j] = (gap_recent[j] << 1) | u64::from(active);
                if !active { continue; }
                let source = from.window(old, lo - 1, width + 2);
                if N == 1 && gap.open == 0 {
                    // With no opening cost, M already dominates both gap states.
                    for i in 0..width {
                        let edge = T::store(search.last(lo + i as i32));
                        dest[i] = legal(source[i + 2], edge).max(legal(source[i] + T::ONE, edge))
                            .max(legal(subs[i] + T::ONE, edge));
                    }
                } else {
                    let ring = &mut self.rings[j];
                    let prev = &mut ring.slots[score % gap.extend];
                    let (ins, del) = if extend {
                        prev.read_pair(lo, width, 0)
                    } else {
                        // With no predecessor to extend, max(open, open)
                        // needs no synthetic row, even for late score holes.
                        (&source[2..], &source[..width])
                    };
                    let out = ring.next.write(lo, width, gap.extend + 1, None)?;
                    let kernel = Kernel { search, lo, source, ins, del, out };
                    kernel.update::<false>(subs, dest, seeded, upper);
                    std::mem::swap(prev, &mut ring.next);
                }
                seeded = true;
            }
            let active = seeded || recent & sub_bit != 0;
            recent = (recent << 1) | u64::from(active);
            if !active {
                dest.fill(T::NIL);
            } else {
                if !seeded {
                    for (i, h) in dest.iter_mut().enumerate() {
                        *h = legal(subs[i] + T::ONE, T::store(search.last(lo + i as i32)));
                    }
                }
                if let Some(hit) = search.extend_row::<REVERSE, T>(score, lo, dest, Some(&mut upper)) {
                    return Ok(Some(hit));
                }
            }
            if !TRACE && score - retired >= 2 * pad {
                retired += self.matches.retire(score - retired + 1 - pad);
            }
        }
        Ok(None)
    }
}
