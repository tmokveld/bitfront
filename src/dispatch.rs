//! Search outcomes and cost estimates. A prediction can only select an
//! algorithm or its first band, never a score or a starting coordinate.

use crate::Error;
use std::ops::ControlFlow::{self, Break, Continue};

/// Target bytes consumed in traversal order (from the right for suffixes).
pub(crate) struct Endpoint {
    pub(crate) score: usize,
    pub(crate) consumed: usize,
}

pub(crate) enum Probe<T> {
    Hit(T),
    /// No alignment costs `through` or less. This may be a reduced probe bound.
    Exhausted { through: usize },
    /// Abandon the probe, optionally suggesting a first Myers band.
    Switch(Option<usize>),
}

impl<T> Probe<T> {
    /// Only exhaustion through the requested inclusive bound proves a miss.
    /// A restart retains the original inputs and cutoff, even with a hint.
    #[inline]
    pub(crate) fn finish<U>(
        self, limit: usize,
        hit: impl FnOnce(T) -> Result<Option<U>, Error>,
        restart: impl FnOnce(Option<usize>) -> Result<Option<U>, Error>,
    ) -> Result<Option<U>, Error> {
        match self {
            Self::Hit(value) => hit(value),
            Self::Exhausted { through } if through >= limit => Ok(None),
            Self::Exhausted { .. } => restart(None),
            Self::Switch(hint) => restart(hint),
        }
    }
}

pub(crate) const ANCHOR_CHECK: usize = 16;
pub(crate) const EARLY_CHECK: i32 = 16;
pub(crate) const DENSITY_CHECK: i32 = 64;
const MIN_BYTES_PER_EDIT: u64 = 12;
pub(crate) const TRACE_BYTES_PER_EDIT: u64 = 4;
const SMALL_FRONT: usize = 33;

pub(crate) fn initial_budget(shorter: usize) -> usize {
    match shorter {
        0..=64 => 3,
        65..=1024 => 16,
        _ => 64,
    }
}

pub(crate) fn infix_budget(shorter: usize) -> usize {
    // On long inputs, spending more edits in a localized window can
    // avoid a multiword pass over the entire target.
    if shorter >= 8192 { 128 } else { initial_budget(shorter) }
}

// Leave room for drift, padding at both ends, and the extra start diagonals.
// This is a work estimate, not the capacity of the infix row.
pub(crate) fn infix_slack(budget: usize) -> usize {
    4 * budget
}

// For short queries, few intact blocks leave little chance of finishing
// a reduced probe before a cheap Myers restart. Never skip a full cutoff.
pub(crate) fn skip_infix_window(seeds: usize, hits: usize) -> bool {
    seeds <= 32 && hits <= seeds / 4
}

pub(crate) fn switch_infix(score: i32, row: &[i32]) -> bool {
    // Measure query progress, not the free target prefix.
    score >= 4 && (score as usize).is_power_of_two() && row.iter().enumerate().all(|(i, &h)| {
        dense(score, (h + score - i as i32) as u64)
    })
}

fn dense(score: i32, reached: u64) -> bool {
    reached < score as u64 * MIN_BYTES_PER_EDIT
}

pub(crate) fn first_sample(target: usize, budget: usize) -> usize {
    // On short cores quadratic frontier work can already cost more than a linear scan.
    if target < SMALL_FRONT * SMALL_FRONT { budget / 2 } else { budget }
}

const INTERIOR_SEED: usize = 32;

// A dense sample may describe only the ends. Look for two separated
// matches, allowing independent drift. Neither is an anchor: keep the
// original fronts and reconsider at the next doubling. Limit even a
// false positive to linear speculative work (the next rows cost O(s²)).
pub(crate) fn matching_interior<const REVERSE: bool>(a: &[u8], b: &[u8], s: u64) -> bool {
    if REVERSE {
        let n = a.len().min(b.len());
        matching_blocks(&a[a.len() - n..], &b[b.len() - n..], s, None, false)
    } else {
        matching_blocks(a, b, s, None, false)
    }
}

fn matching_blocks(a: &[u8], b: &[u8], s: u64, combined: Option<u64>, trace: bool) -> bool {
    let n = a.len().min(b.len());
    let work = 8 * n as u64;
    if n < 8 * INTERIOR_SEED || s * s > work { return false; }
    let inner = (n / 4).min(2 * work.isqrt() as usize);
    // Two fronts split the speculative depth. Once even the farther
    // blocks look spent, don't search for another island deeper in.
    let radius = if let Some(reached) = combined {
        if reached >= 2 * inner as u64 { return false; }
        (4 * n as u64).isqrt() as usize
    } else {
        inner
    };

    let last = n - INTERIOR_SEED;
    let supported = |i: usize, j: usize| {
        let seed = &a[i..i + INTERIOR_SEED];
        let offset = if seed == &b[i..i + INTERIOR_SEED] {
            radius
        } else {
            let window = &b[i - radius..i + radius + INTERIOR_SEED];
            let Some(found) = memchr::memmem::find(window, seed) else { return false };
            found
        };
        // A nearby match can be just a pause between bursts. Check the
        // same displacement farther in, without another substring search.
        if i == j { return true; }
        let k = j - radius + offset;
        a[j..j + INTERIOR_SEED] == b[k..k + INTERIOR_SEED]
    };

    let left = supported(radius, inner);
    let right = || supported(last - radius, last - inner);
    let Some(reached) = combined else { return left && right(); };
    let unspent = reached < 2 * radius as u64;
    let next = (inner + INTERIOR_SEED).max(reached as usize);
    let middle = n / 2 - INTERIOR_SEED;
    // A cheap score restart needs stronger contrary evidence: keep at
    // least the original spacing (inner - radius) plus the drift margin.
    // Before discarding history, two disjoint blocks suffice.
    let room = if trace { INTERIOR_SEED } else { inner };
    if next + room > middle { return unspent && left && right(); }
    if left == right() { return unspent && left; }

    // A single edit can spoil one pair or change its displacement. On
    // disagreement, require fresh support on BOTH sides beyond the old
    // samples and the observed reach. Leave room for drift at the midpoint
    // where possible, keeping the two blocks in each half disjoint.
    let confirm = (middle - radius).max(next + INTERIOR_SEED);
    supported(next, confirm) && supported(last - next, last - confirm)
}

// Both fronts may already have crossed long islands. Don't extrapolate
// their average speed through the middle: price each remaining byte as
// an edit. The two furthest reaches needn't meet on compatible diagonals,
// so this is a cost estimate, never a cutoff or a score.
fn keep_fronts<const TRACE: bool>(a: &[u8], b: &[u8], s: u64, reached: u64, limit: u64) -> bool {
    let longer = a.len().max(b.len()) as u64;
    let work = if TRACE { 16 * b.len() as u64 } else { 8 * longer };
    let d = limit.min(s + longer.saturating_sub(reached));
    d * d <= s * s + work || matching_blocks(a, b, s, Some(reached), TRACE)
}

pub(crate) fn global_hint(a: &[u8], b: &[u8], first: usize, score: usize, reached: u64) -> Option<usize> {
    if !dense(score as i32, reached) { return None; }
    let s = score as u64;
    let upper = a.len().max(b.len()) as u64;
    let estimate = (s * b.len() as u64 / reached.max(1)).clamp(s + 1, upper);
    // Don't make a long-range prediction from the early half sample.
    if score < first && estimate > 4 * first as u64 { return None; }
    // A single-word sliding band is a particularly cheap restart. Keep
    // the conservative small-front crossover for word-sized estimates.
    // For a multiword restart, price the remaining fronts separately
    // from the average speed used to choose the first Myers band.
    if estimate <= u64::BITS as u64 {
        if score < SMALL_FRONT && s * s * b.len() as u64 <= 4 * reached * reached { return None; }
    } else if keep_fronts::<false>(a, b, s, reached, upper) {
        return None;
    }
    let headroom = if score < SMALL_FRONT { 0 } else { estimate / 4 };
    Some((estimate + headroom).min(16 * s).min(upper) as usize)
}

// Compare the remaining diagonals in a short anchored search to a Myers pass.
pub(crate) fn finish_anchor(n: usize, m: usize, limit: usize, checkpoint: usize) -> bool {
    let s = checkpoint.min(limit);
    let remaining = (limit - s) * (limit + s + 2);
    remaining as u64 <= n.div_ceil(u64::BITS as usize) as u64 * m as u64
}

pub(crate) fn skip_anchor(gap: usize, limit: usize, checkpoint: usize) -> bool {
    // Even a large gap can be cheap in a narrow deletion strip.
    gap > checkpoint && limit - gap >= SMALL_FRONT
}

pub(crate) fn switch_anchor<const TRACE: bool, const REVERSE: bool>(
    a: &[u8], b: &[u8], limit: usize, score: i32, row: &[i32],
) -> bool {
    let threshold = if TRACE { 32 } else { SMALL_FRONT };
    if row.len() < threshold { return false; }
    let reached = row.iter().copied().max().unwrap().max(0);
    if !dense(score, reached as u64) { return false; }
    // With no net progress beyond substitutions, a tight miss can be
    // cheap for Myers. If finishing costs more than a scan, look for a
    // run by the cutoff on both axes, allowing either direction of drift.
    let n = a.len().min(b.len());
    if reached == score && limit + INTERIOR_SEED <= n && (limit as u64).pow(2) > n as u64 {
        let extends = |x: &[u8], y: &[u8]| {
            let len = limit + INTERIOR_SEED;
            let (seed, window) = if REVERSE {
                (&x[x.len() - len..x.len() - limit], &y[y.len() - len..])
            } else {
                (&x[limit..len], &y[..len])
            };
            memchr::memmem::find(window, seed).is_some()
        };
        if !extends(a, b) && !extends(b, a) { return true; }
    }
    // A short overhang at the pinned end can hide an otherwise sparse
    // alignment. Before restarting, let the score front cross it if the
    // next doubling costs at most half a scan. Row i has at most 2i+1
    // cells. Reconsider from the live front, never a narrower cutoff.
    let s = score as u64;
    let next = (2 * s).min(limit as u64);
    if !TRACE && (next - s) * (next + s + 2) <= n as u64 / 2 { return false; }
    !matching_interior::<REVERSE>(a, b, s)
}

// Reserve early handoffs for large near-balanced cores, away from a narrow
// length-gap cone. A vacuous cutoff keeps the existing unbounded-cost policy.
pub(crate) fn wide_cutoff(n: usize, m: usize, k: usize) -> bool {
    let short = n.min(m);
    let gap = n.abs_diff(m);
    short >= 1024 && k >= 128 && k < n.max(m) && gap <= short / 4
        && k.saturating_sub(gap) >= 64 && k >= short.div_ceil(32)
}

pub(crate) fn switch_bounded(a: &[u8], b: &[u8], limit: usize, s: u64, row: &[i32], wide: &mut bool) -> bool {
    // Estimated cost of a dense scan, not a band size.
    let (n, m) = (a.len(), b.len());
    let scan = limit.min(n).min(m).div_ceil(64) as u64 * n.max(m) as u64;
    let expensive = s * row.len() as u64 >= scan;
    if !*wide && !expensive { return false; }
    let reached = *row.iter().max().unwrap() as u64;
    if reached >= s * MIN_BYTES_PER_EDIT { return false; }
    if expensive { return true; }
    if reached * (limit - limit / 4) as u64 > s * m as u64 { return false; }
    if matching_interior::<false>(a, b, s) { return false; }
    *wide = false; // Don't rescan after disproving the projection.
    !uneven_progress(a, b, s, reached)
}

// A concrete script can disprove the projection, not the cutoff. Dense ends
// around an easy middle otherwise trigger an expensive early restart.
fn uneven_progress(a: &[u8], b: &[u8], score: u64, reached: u64) -> bool {
    let half = score * b.len() as u64 / (2 * reached.max(1));
    half >= a.len().max(b.len()) as u64 || diagonal_within(a, b, half as usize)
}

// Substitutions on the common diagonal plus one trailing gap are a concrete
// global script; stop reading as soon as that script exceeds the budget.
fn diagonal_within(a: &[u8], b: &[u8], budget: usize) -> bool {
    let Some(mut budget) = budget.checked_sub(a.len().abs_diff(b.len())) else { return false };
    for (x, y) in a.chunks(64).zip(b.chunks(64)) {
        let changed = x.iter().zip(y).filter(|(x, y)| x != y).count();
        if changed > budget { return false; }
        budget -= changed;
    }
    true
}

// At the first density sample, compare a linear diagonal proof with
// projected frontier work d², where d ≈ score * length / reached.
// Very sparse reads can finish more cheaply than another full scan.
pub(crate) fn try_diagonal(length: usize, score: usize, reached: u64) -> bool {
    score == DENSITY_CHECK as usize && length >= 1024
        && (score * score) as u64 * length as u64 > reached * reached
}

// Beyond a long mandatory gap, four more edits keep the exploratory
// strip at five diagonals. A miss never narrows the caller's cutoff.
pub(crate) const GAP_SLACK: usize = 4;

// A narrow search visits about gap × slack cells before reaching the
// final diagonal. Here the linear allowance of gap_probe covers fewer
// than 128 extra edits, while the backend can retry a wider cone and
// keep proved price bounds on the way to Myers. Pick one probe owner.
pub(crate) fn backend_gap(short: usize, gap: usize) -> bool {
    short >= 4096 && gap > 2 * initial_budget(short) && gap > short / 128 && gap <= short / 8
}

// A known cutoff can make even a large displacement cheap. The local
// front prices one reach per active diagonal, while a packed scan needs
// about short/64 words per displaced layer. Keep a single local pass
// when it fits those word costs. For a very narrow allowance the backend
// can complete its first small stack probe without any widening.
pub(crate) fn backend_cutoff(short: usize, gap: usize, k: usize) -> bool {
    let slack = k - gap;
    backend_gap(short, gap) && (slack <= 2 * GAP_SLACK || slack > short.div_ceil(64))
}

pub(crate) fn skip_checkpoints(n: usize, m: usize) -> bool {
    let gap = n.abs_diff(m);
    gap > 32 && gap >= n.min(m).div_ceil(2)
}

/// Storage owns the actual history limit. Forecasts can bail out earlier,
/// but can't authorize another allocation or report a cutoff miss.
pub(crate) struct TracePolicy {
    limit: usize,
    history: usize,
    crossover: usize,
    wide: bool,
    forecast: bool,
}

impl TracePolicy {
    pub(crate) fn new(n: usize, m: usize, limit: usize, history: usize, wide: bool) -> Self {
        // Allow six diagonals per Myers block plus a fixed restart cost.
        let crossover = 128 + 6 * n.max(m).div_ceil(64);
        // Clipped rows need less work and storage than the full-width model.
        let forecast = limit > crossover.min(history) && n.min(m) >= history / 2;
        Self { limit, history, crossover, wide, forecast }
    }

    pub(crate) fn inspect(&mut self, q: &[u8], t: &[u8], score: usize, reached: u64) -> ControlFlow<Option<usize>> {
        let s = score as u64;
        let projected = s * t.len() as u64; // Predicted distance is projected / reached.
        let far_outside = self.wide && score <= self.limit / 2 && reached < s * MIN_BYTES_PER_EDIT
            && reached * (self.limit as u64) < projected / 2;
        if reached < TRACE_BYTES_PER_EDIT * s {
            // A short trace can be almost complete despite a high edit
            // rate. Restarting loses both the front and its history.
            if keep_fronts::<true>(q, t, s, reached, self.limit as u64) {
                return Continue(());
            }
            return Break(None);
        }
        if far_outside && !uneven_progress(q, t, s, reached) {
            return Break(None);
        }
        if far_outside { self.wide = false; }
        if !self.forecast { return Continue(()); }
        // Give early samples room for noisy ends. Once hundreds of
        // edits agree, avoid filling the history only to restart Myers.
        let headroom = if score < 4 * DENSITY_CHECK as usize { self.history / 4 } else { 0 };
        let pressure = self.limit > self.history && projected > reached * (self.history + headroom) as u64;
        let hint = if !pressure && self.crossover < self.history && projected > reached * self.crossover as u64 {
            let d = (projected / reached).min(self.limit as u64);
            // Ignore front work already paid for; allow headroom for uneven progress.
            (d * d > s * s + d * self.crossover as u64).then_some((d + d / 8) as usize)
        } else { None };
        if pressure || hint.is_some() {
            // A shifted diagonal can fit history without fitting the time budget.
            let budget = if pressure { self.history } else { self.crossover };
            if !fits_budget(q, t, budget) {
                // A burst at one end can skew the forecast even after the
                // other front has crossed its first sample. Recheck next time.
                if matching_blocks(q, t, s, Some(reached), true) { return Continue(()); }
                return Break(hint);
            }
            self.forecast = false;
        }
        Continue(())
    }
}

// Try one alternative diagonal through a middle seed. Charge both gaps and
// verify the actual script; the seed alone proves nothing.
fn fits_budget(q: &[u8], t: &[u8], budget: usize) -> bool {
    if diagonal_within(q, t, budget) { return true; }
    const SEED: usize = 16;
    let mid = q.len() / 2;
    let Some(seed) = q.get(mid..mid + SEED) else { return false };
    let matches = |pos: usize| t.get(pos..pos + SEED) == Some(seed);
    for gap in 1..=budget {
        let j = if gap <= mid && matches(mid - gap) {
            mid - gap
        } else if matches(mid + gap) {
            mid + gap
        } else {
            continue;
        };
        if diagonal_within(&q[mid.saturating_sub(j)..], &t[j.saturating_sub(mid)..], budget - gap) {
            return true;
        }
        // Only the interior may be shifted. Place a gap on either side
        // of its exact match run and compare both flanks on the original
        // diagonal. Charging a shift through the noisy ends can otherwise
        // spuriously evict a cheap trace when the history budget grows.
        if q.len() != t.len() || 2 * gap > budget { return false; }
        let lo = mid.min(j) - crate::wavefront::matching_words::<true>(&q[..mid], &t[..j]);
        let hi = mid.max(j) + crate::wavefront::matching_words::<false>(&q[mid..], &t[j..]);
        let slack = budget - 2 * gap;
        return q[..lo].iter().zip(&t[..lo]).chain(q[hi..].iter().zip(&t[hi..]))
            .filter(|(a, b)| a != b).take(slack + 1).count() <= slack;
    }
    false
}
