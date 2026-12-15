//! Exact shortcuts for searches with restricted edit scripts.

use super::{Aligner, Goal, Hit, Path, Scoring, Search, dense};
use crate::wavefront::matching_words;
use std::ops::ControlFlow::{self, Break, Continue};

impl Search<'_> {
    pub(super) fn is_infix(&self) -> bool {
        self.starts.lo == 0 && self.starts.hi == self.target.len() as i32
            && self.ends.lo == -(self.query.len() as i32) && self.ends.hi == self.delta()
    }
}

impl Aligner {
    // Only two diagonals can contain paired bytes. At each substitution
    // count extend the furthest reach on each, then consider opening the
    // mandatory gap at the unshifted reach. The exact-gap case ran first.
    pub(super) fn one_gap<const TRACE: bool>(
        &self, search: &Search<'_>, cost: usize, prefix: usize, budget: usize,
    ) -> ControlFlow<Option<Hit>> {
        let (q, t) = (search.query, search.target);
        let (short, long) = if q.len() < t.len() { (q, t) } else { (t, q) };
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
                if !TRACE { return Break(Some(Hit::wavefront(score, q.len(), t.len()))); }
                // Bidirectional traceback can choose a different tied gap.
                let scoring = Scoring::new(self.mismatch, [self.first], score);
                if !dense::singletrack(search, &scoring, score) { return Continue(()); }
                let path = Path::Split {
                    query: split..split + (q.len() - short.len()),
                    target: split..split + (t.len() - short.len()),
                    left, right: score - cost - left, starts: search.starts,
                    query_end: q.len(), target_end: t.len(),
                };
                return Break(Some(Hit { score, path }));
            }
        }
        Break(None)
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
