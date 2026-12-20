//! Global insertion/deletion distance after price reduction. Pairs
//! are literal matches. The answer has the parity of the displacement.
//! A speculative search can restart at the full inclusive cutoff.

use super::{Decline, PAD, RETAIN, Workspace, grow};
use crate::wavefront::{matching_words, word_at};

// After s unpaired letters, b of them in t, a height h describes
// (s - b + h, b + h). Each predecessor adds one gap letter and can
// then extend its matches. A virtual reach beyond an edge is allowed:
// cutting back along a diagonal never increases the prefix cost.
#[inline]
fn advance<const BACK: bool>(q: &[u8], t: &[u8], s: usize, max_a: usize, heights: &mut [i64]) {
    let lo = s.saturating_sub(max_a);
    let end = (s + 1).min(heights.len());
    let mut prior = if lo == 0 { 0 } else { heights[lo - 1] };
    for (b, slot) in (lo..end).zip(&mut heights[lo..end]) {
        let h = prior.max(*slot) as usize;
        prior = *slot;
        let (i, j) = (s - b + h, b + h);
        let run = if i >= q.len() || j >= t.len() {
            0
        } else if let (Some(a), Some(b)) = (word_at::<BACK>(q, i as i32), word_at::<BACK>(t, j as i32))
            && a != b
        {
            let bits = if BACK { (a ^ b).leading_zeros() } else { (a ^ b).trailing_zeros() };
            (bits / 8) as usize
        } else if BACK {
            matching_words::<true>(&q[..q.len() - i], &t[..t.len() - j])
        } else {
            matching_words::<false>(&q[i..], &t[j..])
        };
        *slot = (h + run) as i64;
    }
}

// No affordable path can exceed the final count of either kind of gap
// byte. A one-way search over the resulting rectangle favors tight limits.
fn forward(q: &[u8], t: &[u8], delta: usize, heights: &mut [i64]) -> Option<usize> {
    let last = heights.len() - 1;
    for s in 0..=delta + 2 * last {
        advance::<false>(q, t, s, delta + last, heights);
        if s >= delta && (s - delta).is_multiple_of(2) {
            let b = (s - delta) / 2;
            if heights[b] as usize + b >= t.len() { return Some(s); }
        }
    }
    None
}

// Split a candidate gap count in half. For b unpaired letters of t,
// the two arms must together reach at least |t| - b literal matches.
// Complementary gap counts put those reaches on the same diagonal.
// An overlap can be cut back to exactly that many pairs before joining.
fn meet(q: &[u8], t: &[u8], delta: usize, heights: &mut [i64], probe: bool) -> Option<usize> {
    let (front, back) = heights.split_at_mut(heights.len() / 2);
    let (half, odd) = (delta / 2, delta % 2);
    if odd != 0 { advance::<false>(q, t, 0, 0, front); }
    let depth = half + front.len() - 1;
    // At half the speculative width, abandon only if both arms
    // together cover less than a third of the required matches and
    // most disjoint words are missing. Poor progress alone can mean
    // dense edits at both ends around a long matching interior.
    let checkpoint = if probe { half + front.len() / 2 } else { usize::MAX };
    for s in 0..=depth {
        advance::<false>(q, t, s + odd, depth + odd, front);
        advance::<true>(q, t, s, depth, back);
        if s >= half {
            let b = s - half;
            let need = (t.len() - b) as i64;
            let reach = front[..=b].iter().zip(back[..=b].iter().rev()).fold(0, |z, (a, b)| z.max(a + b));
            if reach >= need { return Some(2 * s + odd); }
            if s == checkpoint && reach * 3 < need {
                let (missing, words) = super::disjoint(t, q);
                if 2 * missing > words { return None; }
            }
        }
    }
    None
}

// The top and left boundaries increase by one. Every edge difference
// is +1 or -1. A vertical bit denotes +1, a horizontal bit denotes -1.
// Addition propagates the horizontal carry across all 64 rows at once.
fn stripes(q: &[u8], t: &[u8], limit: usize, edges: &mut [i8]) -> Option<usize> {
    let mut score = t.len();
    let mut remaining = q.len();
    for block in q.chunks(64) {
        let mut profile = [0u64; 256];
        for (i, &c) in block.iter().enumerate() { profile[c as usize] |= 1 << i; }
        let mut p = u64::MAX;
        let w = block.len();
        for (&c, carry) in t.iter().zip(&mut *edges) {
            let eq = profile[c as usize];
            let sum = p.wrapping_add((p & eq).wrapping_add(*carry as u64));
            let out = p & (eq | !sum);
            p = (p & !eq) | sum;
            *carry = ((out >> (w - 1)) & 1) as i8;
        }
        let positive = (p << (64 - w)).count_ones() as usize;
        score = score + 2 * positive - w;
        remaining -= w;
        // Each remaining vertical edge can reduce the score by at most one.
        if score.saturating_sub(remaining) > limit { return None; }
    }
    Some(score)
}

impl Workspace {
    pub(in crate::affine) fn indel(&mut self, q: &[u8], t: &[u8], limit: usize) -> Result<Option<usize>, Decline> {
        let delta = q.len() - t.len();
        let max_b = (limit - delta) / 2;
        // Compare (delta + j) * j frontier cells with dense word work.
        // Solve j² + delta*j <= words. The combined length fits i32,
        // so both the discriminant and the preceding product fit u64.
        // Start with at most 16 KiB of heights even at a loose cutoff.
        // A later restart may use up to 1 MiB across both directions.
        let words = q.len().div_ceil(64) as u64 * t.len() as u64;
        let d = delta as u64;
        let affordable = ((d * d + 4 * words).isqrt() - d) as usize / 2;
        let last = (max_b + 1).min(affordable).min(65_536);
        let mut size = last.min(1024);
        while size != 0 {
            let full = size > max_b;
            // A meeting pays for a second arm and an overlap test.
            // Use it only on wide searches with moderate displacement.
            let both = size >= 24 && delta <= size;
            let width = if both { 2 * size } else { size };
            let mut local = [0; 256];
            let heights = if width <= local.len() {
                &mut local[..width]
            } else {
                grow(&mut self.bounds, width)?;
                self.bounds[..width].fill(0);
                &mut self.bounds[..width]
            };
            // The first balanced meeting alone can visit delta²/4
            // cells. Try a few opposite gaps before paying for that width.
            // Geometric growth bounds the work of earlier restarts.
            let mut narrow = 8;
            while narrow <= size.min(delta) / 2 {
                if let Some(d) = forward(q, t, delta, &mut heights[..narrow]) { return Ok(Some(d)); }
                heights[..narrow].fill(0);
                narrow *= 4;
            }
            // Only the last, area-limited attempt can hand off early to
            // stripes. Never accept a speculative failure as a cutoff miss.
            let probe = !full && size == affordable;
            let found = if both { meet(q, t, delta, heights, probe) } else { forward(q, t, delta, heights) };
            if full || found.is_some() { return Ok(found); }
            if size == last { break; }
            size = last;
        }
        // The grid rewrites the active symbols on every fill. Leave the
        // leading guard intact and clear every reused boundary byte.
        let mut local = [0; 256];
        let edges = if t.len() <= local.len() {
            &mut local[..t.len()]
        } else {
            grow(&mut self.symbols, t.len() + PAD)?;
            let edges = &mut self.symbols[PAD..][..t.len()];
            edges.fill(0);
            edges
        };
        let hit = stripes(q, t, limit, edges);
        if self.symbols.capacity() > RETAIN { self.symbols = Vec::new(); }
        Ok(hit)
    }
}

#[cfg(test)]
mod tests;
