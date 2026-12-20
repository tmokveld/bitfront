//! A long displacement can require several separate openings. A greedy
//! script supplies an upper bound. The lower bound must independently
//! rule out every cheaper script before the probe can answer.

use super::{Aligner, Gap, Hit};
use crate::affine::grid::Words;
use crate::wavefront::matching_words;
use std::ops::ControlFlow::{self, Break, Continue};

mod recovery;

struct Prices {
    x: usize,
    gaps: [Gap; 2],
    e: usize,
}

// Skip consecutive equal marker bytes without checking the table for
// every byte. Each skipped block consists of copies of the first byte.
fn repeated_prefix(t: &[u8]) -> usize {
    let mut n = 1;
    while n + 16 <= t.len() && t[n..n + 16] == [t[0]; 16] { n += 16; }
    n
}

// Zero records one unmarked byte. A positive count records that many
// consecutive marked bytes, all equal to c. Adjacent marked chunks do
// not imply distinct insertion groups.
fn marked_chunks<'a>(
    mut bytes: &'a [u8], flags: &'a [bool; 256],
) -> impl Iterator<Item = (u8, usize)> + Clone + 'a {
    std::iter::from_fn(move || {
        let &c = bytes.first()?;
        let count = if flags[c as usize] { repeated_prefix(bytes) } else { 0 };
        bytes = &bytes[count.max(1)..];
        Some((c, count))
    })
}

impl Prices {
    fn gap(&self, len: usize) -> usize {
        if len == 0 { return 0; }
        let [a, b] = self.gaps;
        (a.open + len * a.extend).min(b.open + len * b.extend)
    }

    // The residual after paying e per byte is nondecreasing and
    // subadditive. It can be charged on any subset of inserted bytes.
    fn premium(&self, len: usize) -> usize { self.gap(len) - self.e * len }

    // A marked long byte may match (at most 'lost' times) or substitute
    // (at most 'subs' times). Every other marked byte must be inserted.
    // Stop collecting once the premium has reached its maximum. Intervening
    // unmarked bytes can separate two groups even with marks among them.
    // A chunk can carry count past full, where the premium is constant.
    fn groups(
        &self, marks: impl Iterator<Item = usize>, separator: usize, discount: usize,
    ) -> usize {
        let [a, b] = self.gaps;
        let full = discount + if a.extend == b.extend { 1 } else { a.open.max(b.open).max(1) };
        let (mut paid, mut count, mut between) = (0, 0, 0);
        for marked in marks {
            if marked == 0 {
                between += 1;
            } else if count < full {
                count += marked;
                between = 0;
            } else if between > separator {
                paid += self.premium(count - discount);
                count = marked;
                between = 0;
            }
        }
        paid + self.premium(count.saturating_sub(discount))
    }

    // Let D be the length difference. For U short-only bytes, at least
    // D + U long bytes are inserted. Each unmatched short byte costs at
    // least min(X, 2e) beyond eD and the insertion premiums. Thus one
    // insertion cannot cover more than 'separator' unmarked long bytes:
    // all other unmarked bytes are needed to provide enough matches.
    fn exclude(
        &self, marks: impl Iterator<Item = usize> + Clone, [m, n]: [usize; 2],
        ordinary: usize, lost: usize, forced: usize, budget: usize,
    ) -> bool {
        let delta = n - m;
        let unit = self.x.min(2 * self.e);
        let drift = self.e * delta;
        let mut paid = self.premium(delta);
        let base = drift + forced.max(unit * m.saturating_sub(ordinary + lost));
        if base + paid > budget { return true; }
        let spare = budget - drift - paid;
        let discount = spare / self.x + lost;
        let limit = |left: usize| (ordinary + lost + left / unit).saturating_sub(m);
        let separator = limit(spare);
        paid = paid.max(self.groups(marks.clone(), separator, discount));
        if base + paid > budget { return true; }
        // More paid premiums can justify a shorter separator. The second
        // pass uses the same group size and replaces the first charge.
        let next = limit(budget - drift - paid);
        next < separator && base + self.groups(marks, next, discount) > budget
    }

    // Relax every pair to a free match except at marked short positions.
    // Each deletion pays the extra e per compensating insertion byte. A
    // marked position could actually match, so refund X for every such
    // opportunity in the long input.
    fn forced(&self, q: &[u8], marked: &[bool; 256], refund: usize) -> usize {
        let [a, b] = self.gaps;
        let (mut price, mut first, mut second) = (0, a.open, b.open);
        for &byte in q {
            first += a.extend + self.e;
            second += b.extend + self.e;
            let pair = if marked[byte as usize] { self.x } else { 0 };
            price = (price + pair).min(first).min(second);
            first = first.min(price + a.open);
            second = second.min(price + b.open);
        }
        price.saturating_sub(self.x * refund)
    }

    // Skip likely insertions and choose between deleting and pairing a
    // short surplus. Each move is charged in full even when neighboring
    // gaps could be merged. A poor choice can only weaken the upper bound.
    fn witness(&self, mut q: &[u8], mut t: &[u8], insert: &[bool; 256], delete: &[bool; 256]) -> usize {
        let mut cost = 0;
        while !q.is_empty() && !t.is_empty() {
            let matches = matching_words::<false>(q, t);
            q = &q[matches..];
            t = &t[matches..];
            if q.is_empty() || t.is_empty() { break; }
            if q.len() != t.len() {
                if insert[t[0] as usize] {
                    let mut n = repeated_prefix(t);
                    n += t[n..].iter().take_while(|&&c| insert[c as usize]).count();
                    cost += self.gap(n);
                    t = &t[n..];
                    continue;
                }
                if delete[q[0] as usize] {
                    let n = q.iter().take_while(|&&c| delete[c as usize]).count();
                    if self.gap(n) + self.e * n <= self.x * n {
                        cost += self.gap(n);
                        q = &q[n..];
                    } else {
                        let n = n.min(t.len());
                        cost += self.x * n;
                        q = &q[n..];
                        t = &t[n..];
                    }
                    continue;
                }
            }
            cost += self.x;
            q = &q[1..];
            t = &t[1..];
        }
        cost + self.gap(q.len() + t.len())
    }

    fn symbols(&self, q: &[u8], t: &[u8], cutoff: usize) -> ControlFlow<Option<usize>> {
        let mut count = [0usize; 256];
        for &b in q { count[b as usize] += 1; }

        // Prefer private symbols and repeated homogeneous long blocks.
        // Sampling only chooses markers, even when both alphabets overlap.
        let mut insert = count.map(|n| n == 0);
        let mut seen = [false; 256];
        let mut any = false;
        for i in 0..16 {
            let pos = (2 * i + 1) * ((t.len() - 8) / 32);
            let c = t[pos] as usize;
            if t[pos..pos + 8] == [c as u8; 8] {
                insert[c] |= seen[c] && count[c] <= q.len() / 2;
                seen[c] = true;
            }
            any |= insert[c];
        }
        if !any { return Continue(()); }

        let mut debt = count;
        let mut ordinary = 0;
        let marks = marked_chunks(t, &insert);
        for (c, n) in marks.clone() {
            if n == 0 {
                ordinary += 1;
                let k = c as usize;
                debt[k] = debt[k].saturating_sub(1);
            }
        }
        let (mut lost, mut refund) = (0, 0);
        let mut delete = [false; 256];
        let mut surplus = false;
        for i in 0..256 {
            if insert[i] {
                lost += count[i];
            } else if debt[i] > 0 {
                surplus = true;
                delete[i] = true;
                refund += count[i] - debt[i];
            }
        }
        let d = self.witness(q, t, &insert, &delete);
        let marks = marks.map(|(_, n)| n);
        // With no short surplus the relaxed row pairs every byte for free.
        let forced = if surplus { self.forced(q, &delete, refund) } else { 0 };
        if self.exclude(marks, [q.len(), t.len()], ordinary, lost, forced, cutoff.min(d - 1)) {
            return Break((d <= cutoff).then_some(d));
        }
        Continue(())
    }

    // Look for the next literal resumption of a match. A missing or
    // ambiguous anchor cannot decide the score. Every pair is rechecked.
    fn resume(&self, mut q: &[u8], mut t: &[u8]) -> Option<usize> {
        let mut cost = 0;
        while !q.is_empty() && !t.is_empty() {
            let matches = matching_words::<false>(q, t);
            q = &q[matches..];
            t = &t[matches..];
            if q.is_empty() || t.is_empty() { break; }
            if q.len() == t.len() || matching_words::<false>(&q[1..], &t[1..]) >= 16 {
                cost += self.x;
                q = &q[1..];
                t = &t[1..];
            } else {
                let n = 1 + memchr::memmem::find(&t[1..], &q[..q.len().min(64)])?;
                cost += self.gap(n);
                t = &t[n..];
            }
        }
        Some(cost + self.gap(q.len() + t.len()))
    }

    #[inline(never)]
    fn windows(&self, q: &[u8], t: &[u8], cutoff: usize) -> ControlFlow<Option<usize>> {
        let tick = self.x.min(2 * self.e).min(self.premium(1));
        if tick == 0 { return Continue(()); }
        let Some(d) = self.resume(q, t) else { return Continue(()) };
        let budget = cutoff.min(d - 1);
        let delta = t.len() - q.len();
        let spare = budget.saturating_sub(self.e * delta);
        // A matched window is always present, even with hash collisions.
        // Only the first LAG matches after each interruption can be marked.
        // Each mismatch or gap run costs at least tick beyond drift. One
        // insertion covers at least the average displacement per such run.
        let cuts = spare / tick;
        let extra = self.premium(delta.div_ceil(cuts.max(1))).saturating_sub(tick);
        // A final interruption leaves no marked matches after it.
        let runs = (spare.saturating_sub(extra) / tick).saturating_sub(usize::from(q.last() != t.last()));
        let lost = Words::LAG.saturating_mul(runs);
        if lost >= q.len() { return Continue(()); }
        let words = Words::new(q);
        let marks = words.missing_ends(t);
        let ordinary = marks.clone().filter(|&mark| !mark).count();
        if self.exclude(marks.map(usize::from), [q.len(), t.len()], ordinary, lost, 0, budget) {
            return Break((d <= cutoff).then_some(d));
        }
        Continue(())
    }
}

impl Aligner {
    pub(super) fn insertion_groups(&self, q: &[u8], t: &[u8], cutoff: usize) -> ControlFlow<Option<usize>> {
        let (q, t) = if q.len() < t.len() { (q, t) } else { (t, q) };
        let Some(prices) = self.group_prices(q, t) else { return Continue(()); };
        if let Break(hit) = prices.symbols(q, t, cutoff) { return Break(hit); }
        prices.windows(q, t, cutoff)
    }

    pub(super) fn separated_script(&self, q: &[u8], t: &[u8]) -> Option<Hit> {
        let (q, t) = if q.len() < t.len() { (q, t) } else { (t, q) };
        self.group_prices(q, t)?.recovery(q, t)
    }

    fn group_prices(&self, q: &[u8], t: &[u8]) -> Option<Prices> {
        let gaps = [self.first, self.second.map_or(self.first, |s| s.gap)];
        // Every move consumes at least one byte and costs at most 256.
        // The witness bounds all later budgets, even at a maximal cutoff.
        if self.mismatch > 128 || gaps.iter().any(|g| g.open.max(g.extend) > 128)
            || q.len() + t.len() > usize::MAX / 1024
        {
            return None;
        }
        Some(Prices { x: self.mismatch, gaps, e: gaps[0].extend.min(gaps[1].extend) })
    }
}

#[cfg(test)]
mod tests;
