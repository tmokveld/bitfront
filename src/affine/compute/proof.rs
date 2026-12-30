//! Exact shortcuts for searches with restricted edit scripts.

use super::{Aligner, Goal, Hit, Path, Search};
use crate::affine::grid::Model;
use crate::wavefront::{common_end, matching_words};
use memchr::memmem;
use std::ops::ControlFlow::{self, Break, Continue};

impl Search<'_> {
    // A long target can admit sparse, disjoint start regions. Preserve
    // their pinned recovery strategy even when a rectangle would fit.
    pub(super) fn seedable(&self) -> bool {
        let n = self.query.len() as i32;
        n >= 32 && self.delta() >= 256.max(n / 2) && self.is_infix()
    }

    pub(super) fn is_infix(&self) -> bool {
        self.starts.lo == 0 && self.starts.hi == self.target.len() as i32
            && self.ends.lo == -(self.query.len() as i32) && self.ends.hi == self.delta()
    }
}

// The number of substitutions, up to `most`, if the letters pair without gaps.
pub(super) fn changes(q: &[u8], t: &[u8], most: usize) -> Option<usize> {
    let mut i = 0;
    for errors in 0..=most {
        i += common_end::<false>(&q[i..], &t[i..]);
        if i == q.len() { return Some(errors); }
        i += 1;
    }
    None
}

impl Aligner {
    // Only two diagonals can contain paired bytes. At each substitution
    // count extend the furthest reach on each, then consider opening the
    // mandatory gap at the unshifted reach. The exact-gap case ran first.
    pub(super) fn one_gap<const TRACE: bool>(
        &self, search: &Search<'_>, cost: usize, prefix: usize, suffix: usize, budget: usize,
    ) -> Option<Hit> {
        let (q, t) = (search.query, search.target);
        // A price can leave out the known suffix, a path keeps its split.
        let (a, b) = (&q[..q.len() - suffix], &t[..t.len() - suffix]);
        let (short, long) = if q.len() < t.len() { (a, b) } else { (b, a) };
        let shifted = &long[long.len() - short.len()..];
        let extend = |i: usize, side: &[u8]| i + matching_words::<false>(&short[i..], &side[i..]);
        let mut before = prefix;
        let mut after = extend(prefix, shifted);
        let (mut split, mut left) = (prefix, 0);
        for errors in 1..=budget {
            before = extend(before + 1, long);
            after = extend(after + 1, shifted);
            // Singletrack takes a substitution predecessor whenever it
            // reaches the same cell, including through trailing matches.
            if after < before {
                after = extend(before, shifted);
                split = before;
                left = errors * self.mismatch;
            }
            if after == short.len() {
                let score = cost + errors * self.mismatch;
                if !TRACE { return Some(Hit::wavefront(score, q.len(), t.len())); }
                let path = Path::Split {
                    query: split..split + (q.len() - short.len()),
                    target: split..split + (t.len() - short.len()),
                    left, right: score - cost - left, starts: search.starts,
                    query_end: q.len(), target_end: t.len(),
                };
                return Some(Hit { score, path });
            }
        }
        None
    }

    // Write G for the cheaper whole-run gap price and d for the drift.
    // Opposing gaps cost at least G(1)+G(d+1). For d>=2, splitting d
    // bytes into two positive runs costs at least G(1)+G(d-1): the
    // minimum of the concave sum is at an end. Further splits cannot
    // help. Below both thresholds only one run (or none at d=0) can win.
    pub(super) fn sparse_placement<const TRACE: bool>(
        &self, search: &Search<'_>, cutoff: usize, required: usize, prefix: Option<usize>,
        gap: impl Fn(usize) -> Option<usize>,
    ) -> ControlFlow<Option<Hit>> {
        let (q, t) = (search.query, search.target);
        let d = q.len().abs_diff(t.len());
        let next = if d >= 2 { d - 1 } else { d + 1 };
        // An unrepresentable rival price exceeds every inclusive cutoff.
        let rival = gap(1).and_then(|a| a.checked_add(gap(next)?));
        let limit = cutoff.min(rival.map_or(usize::MAX, |p| p - 1));
        let Some(slack) = limit.checked_sub(required) else { return Continue(()) };
        let budget = slack / self.mismatch;
        if let Some(prefix) = prefix {
            if let Some(hit) = self.one_gap::<TRACE>(search, required, prefix, 0, budget) {
                return Break(Some(hit));
            }
        } else {
            // A split already supplies the exact optimum. If both ends
            // are pinned and no opposing gaps fit, the diagonal is unique.
            let path = Path::Substitutions { start: 0 };
            if search.goal == Goal::Recover && cutoff == limit {
                return Break(Some(Hit { score: cutoff, path }));
            }
            if let Some(errors) = changes(q, t, budget) {
                return Break(Some(Hit { score: errors * self.mismatch, path }));
            }
        }
        if cutoff == limit { Break(None) } else { Continue(()) }
    }

    pub(super) fn proof(&self, search: &Search<'_>, cutoff: usize) -> ControlFlow<Option<Hit>> {
        let (q, t) = (search.query, search.target);
        if q.len() < 32 || t.len() < q.len() { return Continue(()); }
        // Try the first phase of a short repeat. Don't index the alphabet
        // or scan a long flank on an ordinary seedable search.
        let Some(start) = t[..16].windows(4).position(|w| w == &q[..4]) else { return Continue(()) };
        let Some(core) = t.get(start..start + q.len()) else { return Continue(()) };
        let mut i = 4;
        let mut absent = [false; 256];
        let mut score = 0usize;
        let mut previous = 0;
        let mut gap = [usize::MAX; 2];
        let mut strict = true;
        loop {
            i += matching_words::<false>(&q[i..], &core[i..]);
            if i == q.len() { break; }
            let byte = q[i] as usize;
            if !absent[byte] {
                if t.contains(&q[i]) { return Continue(()); }
                absent[byte] = true;
            }
            // Every absent position must be substituted or covered by a
            // query-only gap. Relax all other positions to free matches.
            // At successive absent positions, either open a one-byte gap
            // or extend through the intervening (possibly present) bytes.
            let Some(next) = score.checked_add(self.mismatch) else { return Continue(()) };
            let pieces = std::iter::once(self.first).chain(self.second.map(|s| s.gap));
            for (cost, piece) in gap.iter_mut().zip(pieces) {
                let open = score.saturating_add(piece.open).saturating_add(piece.extend);
                *cost = open.min(cost.saturating_add((i - previous).saturating_mul(piece.extend)));
            }
            // Any complete path also covers this prefix. Check the cheaper
            // of substitution and both gap states before rejecting a cutoff.
            let best_gap = gap[0].min(gap[1]);
            if next.min(best_gap) > cutoff { return Break(None); }
            // In the relaxation a cheaper prefix can substitute every
            // remaining absent byte. That invalidates the certificate,
            // not the candidate: the real gap might spoil later matches.
            if best_gap < next { return Continue(()); }
            strict &= best_gap > next;
            score = next;
            previous = i;
            i += 1;
        }
        // Strict inequalities force a gapless optimum. Its first four
        // bytes must match, hence no earlier end or different start ties.
        let path = if strict {
            Path::Substitutions { start }
        } else if search.goal == Goal::Score {
            Path::ScoreOnly
        } else {
            return Continue(());
        };
        Break(Some(Hit { score, path }))
    }
}

// A verified embedding has a gap on either side. Under a cheaper price,
// at least one of these disjoint words must match intact, and can only
// match at this displacement. That forces both gap costs. Skip expensive
// searches and ambiguous words instead of assuming an anchor is binding.
fn locked(model: Model, short: &[u8], long: &[u8], at: usize, price: usize) -> bool {
    let charge = model.disruption();
    if charge == 0 { return false; }
    let extra = price - model.extend() * (long.len() - short.len());
    let count = extra.div_ceil(charge);
    if count > 32 || short.len() / count < 8 { return false; }
    let stride = short.len() / count;
    (0..count).all(|i| {
        let start = i * stride;
        let word = &short[start..start + stride.min(24)];
        let pos = at + start;
        memmem::find(&long[..pos + word.len() - 1], word).is_none()
            && memmem::find(&long[pos + 1..], word).is_none()
    })
}

// The shortcut also runs outside the grid's span limit. At most 127 units
// per byte and signed 32-bit coordinates keep all rival prices within u64.
// Even if the required gap fits in usize, adding another opening might not.
// Return the required price, the price of two runs and the room for changes.
fn gap_limits(model: Model, drift: usize, cutoff: usize) -> Option<(usize, u64, usize)> {
    let required = model.gap(drift) as u64;
    // Concavity puts a single byte in the smaller of two runs.
    // At drift one, two runs must be in opposite directions.
    let two = (model.gap(1) + model.gap(if drift == 1 { 2 } else { drift - 1 })) as u64;
    let slack = two.min(cutoff as u64).checked_sub(required)?;
    // Both are bounded by the caller's cutoff.
    Some((required as usize, two, slack as usize))
}

#[test]
fn two_runs_can_exceed_the_score_limit() {
    let max = u32::MAX as usize;
    let d = 89_478_485;
    for open in [13, 14, 15] {
        let model = Model::new(&Aligner::new(1, open, 48).unwrap()).unwrap();
        let base = max - (15 - open);
        let two = base as u64 + open as u64;
        assert_eq!(gap_limits(model, d, max), Some((base, two, max - base)));
        assert_eq!(gap_limits(model, d, base), Some((base, two, 0)));
        assert_eq!(gap_limits(model, d, base - 1), None);
        assert_eq!(gap_limits(model, d + 1, max), None);
    }
}

impl Aligner {
    // Common ends, equality and a single gap with no changes have already
    // been handled. q and t are nonempty with both terminal pairs unequal.
    pub(super) fn simple<const TRACE: bool>(
        &self, search: &Search<'_>, model: Model, cutoff: usize, prefix: usize, q: &[u8], t: &[u8],
    ) -> ControlFlow<Option<Hit>> {
        let unit = model.gap(1) as usize;
        let drift = q.len().abs_diff(t.len());
        if drift == 0 {
            // With no drift, using gaps costs at least two starts.
            let budget = (2 * unit).min(cutoff) / self.mismatch;
            if let Some(errors) = changes(q, t, budget.min(3)) {
                return Break(Some(Hit { score: errors * self.mismatch, path: Path::Substitutions { start: 0 } }));
            }
            if cutoff < 2 * unit && budget <= 3 { return Break(None); }
            return Continue(());
        }

        let Some((required, two, slack)) = gap_limits(model, drift, cutoff) else { return Break(None) };
        let budget = slack / self.mismatch;
        let tail = if TRACE { 0 } else { search.query.len() - prefix - q.len() };
        if budget > 0 && let Some(hit) = self.one_gap::<TRACE>(search, required, prefix, tail, budget.min(3)) {
            return Break(Some(hit));
        }
        if (cutoff as u64) < two && budget <= 3 { return Break(None); }
        if drift == 1 { return Continue(()); }

        let (short, long) = if q.len() < t.len() { (q, t) } else { (t, q) };
        // With no substitutions, two gaps in the same direction must
        // flank the whole trimmed short input. Test the possible starts
        // with a short necessary prefix. A prefix hit alone proves nothing.
        let len = short.len().min(16);
        let Some(index) = memmem::find(&long[1..drift + len - 1], &short[..len]) else {
            // Rule out opposing runs and three co-directed runs as well.
            // With two runs and a change we cannot improve on one and a change.
            if let Some(price) = required.checked_add(self.mismatch).filter(|&p| p <= cutoff)
                && two < price as u64 && price as u64 <= (model.gap(1) + model.gap(drift + 1)) as u64
                && (drift == 2 || price as u64 <= (2 * model.gap(1) + model.gap(drift - 2)) as u64)
                && let Some(hit) = self.one_gap::<TRACE>(search, required, prefix, tail, 1)
            {
                return Break(Some(hit));
            }
            return Continue(());
        };
        let k = index + 1;
        if long[k..k + short.len()] != *short { return Continue(()); }
        let (left, right) = (model.gap(k), model.gap(drift - k));
        let Ok(score) = usize::try_from(left + right) else { return Continue(()) };
        // At most three cheaper substitutions were possible and were
        // ruled out above, or we need an independent displacement proof.
        let direct = score as u64 == two && score - required <= self.mismatch.saturating_mul(4);
        if !direct && !locked(model, short, long, k, score) { return Continue(()); }
        if score > cutoff { return Break(None); }
        if !TRACE { return Break(Some(Hit::wavefront(score, search.query.len(), search.target.len()))); }

        let mid = prefix + short.len() / 2;
        let (i, j) = if q.len() < t.len() { (mid, mid + k) } else { (mid + k, mid) };
        let path = Path::Split {
            query: i..i, target: j..j, left: left as usize, right: right as usize, starts: search.starts,
            query_end: search.query.len(), target_end: search.target.len(),
        };
        Break(Some(Hit { score, path }))
    }
}
