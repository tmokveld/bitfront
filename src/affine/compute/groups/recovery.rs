//! Recover long separated insertions only if their positions are forced.

use super::{Hit, Prices, Words, matching_words};
use super::super::Path;
use memchr::memmem;
use std::ops::Range;

// At most r gaps can interrupt these r+1 disjoint words. All occurrences
// between diagonals zero and delta are at the same displacement. Thus
// every qualifying path must visit this block's diagonal.
fn pinned(t: &[u8], start: usize, end: usize, offset: usize, delta: usize, r: usize) -> bool {
    let stride = (end - start) / (r + 1);
    if stride < 8 { return false; }
    let size = stride.min(24);
    (0..=r).all(|s| {
        let j = start + s * stride;
        let i = offset + s * stride;
        let seed = &t[j..j + size];
        memmem::find(&t[i..j + size - 1], seed).is_none()
            && memmem::find(&t[j+1..i + delta + size], seed).is_none()
    })
}

impl Prices {
    // A gap cannot span two sufficiently separated private blocks.
    // Each block still pays the full premium after allowing every possible
    // mismatch. That exhausts the budget beyond drift, so every short
    // byte matches. Only the proposed private bytes can then be inserted.
    fn private(&self, q: &[u8], t: &[u8], gaps: &[Range<usize>], cap: usize) -> bool {
        let spare = (gaps.len() - 1) * cap;
        let lost = spare / self.x;
        let sep = spare / self.x.min(2 * self.e);
        if gaps.windows(2).any(|pair| pair[1].start - pair[0].end <= sep) { return false; }
        if gaps.iter().any(|g| self.premium(g.len().saturating_sub(lost)) < cap) { return false; }
        let mut symbols = [false; 256];
        for &c in q { symbols[c as usize] = true; }
        gaps.iter().all(|g| t[g.clone()].iter().all(|&c| !symbols[c as usize]))
    }

    // Shared symbols need a second argument. The window proof charges
    // whole groups even when their locations are initially unknown.
    fn unique(&self, q: &[u8], t: &[u8], gaps: &[Range<usize>], cap: usize) -> bool {
        let n = q.len();
        let r = gaps.len();
        let extra = r * cap;
        let spare = extra - cap;
        let unit = self.x.min(2 * self.e);
        let lost = Words::LAG * (extra / unit.min(self.premium(1)));
        if lost >= n { return false; }
        let words = Words::new(q);
        let marks = words.missing_ends(t);
        let ordinary = marks.clone().filter(|&b| !b).count();
        let sep = (ordinary + lost + spare / unit).saturating_sub(n);
        // Discount one more mark per group. Multiple runs totaling L
        // bytes pay strictly more than premium(L-1). A flat residual
        // already pays cap and all others pay at least one. Otherwise
        // dropping a byte from any run saves one or more before merging.
        let discount = lost + spare / self.x + 1;
        if self.groups(marks.map(usize::from), sep, discount) != extra { return false; }

        // Each nonfinal group pays cap. Equality forces r charged
        // groups, one run per group, and no other edits. A pinned word
        // between each pair fixes all internal diagonals in order.
        let mut i = gaps[0].start;
        for pair in gaps.windows(2) {
            let (a, b) = (pair[0].end, pair[1].start);
            if !pinned(t, a, b, i, t.len() - n, r) { return false; }
            i += b - a;
        }
        true
    }

    pub(super) fn recovery(&self, q: &[u8], t: &[u8]) -> Option<Hit> {
        // Above the mandatory slope, each gap can cost at most cap.
        let cap = self.gaps.iter().filter(|g| g.extend == self.e).map(|g| g.open).min()?;
        if cap == 0 { return None; }
        let mut gaps = [0..0, 0..0, 0..0, 0..0];
        let (mut i, mut j, mut r) = (0, 0, 0);
        while j < t.len() {
            let matched = matching_words::<false>(&q[i..], &t[j..]);
            i += matched;
            j += matched;
            if j == t.len() { break; }
            let left = q.len() - i;
            let length = t.len() - j;
            if length <= left || r == gaps.len() { return None; }
            let end = if left == 0 {
                t.len()
            } else {
                // Even the smallest pinned interior needs three words.
                // A longer resumption key could cross the next gap.
                let k = left.min(24);
                if k < 8 { return None; }
                let span = &t[j+1..t.len() - left + k];
                j + 1 + memmem::find(span, &q[i..i+k])?
            };
            // Extending the preceding match rules out any later start.
            // An earlier start would pair q[i-1] with the last gap byte,
            // since the next pinned word keeps the following gap beyond i.
            if self.premium(end - j) < cap || (i > 0 && q[i-1] == t[end-1]) { return None; }
            gaps[r] = j..end;
            j = end;
            r += 1;
        }
        if r < 2 || i != q.len() { return None; }
        if !self.private(q, t, &gaps[..r], cap) && !self.unique(q, t, &gaps[..r], cap) { return None; }
        let score = self.e * (t.len() - q.len()) + r * cap;
        Some(Hit { score, path: Path::Separated(gaps) })
    }
}
