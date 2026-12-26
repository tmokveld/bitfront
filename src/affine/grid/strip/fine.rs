//! Refine a completed strip with denser events only inside its bounds.

use super::{Decline, letter};

const KEYS: [usize; 10] = [0, 1, 2, 3, 4, 8, 12, 16, 32, 48];

// Scaled gain +4 on a match, -8 on a mismatch, cap 20. A possible
// overflow ends with three matches, a reverse balance of 12. In
// each preceding triplet, equality suffices, one mismatch leaves
// that balance unchanged and two wipe it out.
// With x=2 the same calculation uses +2, -4 and cap 8. In that
// case two more matches already suffice, regardless of the third.
#[inline]
fn supported(diff: u32, short_cap: bool) -> bool {
    // One base-four digit per letter. For the short cap erase an
    // isolated third mismatch after two matches in the same triplet.
    let mut different = (diff | diff >> 1) & 0x55_55_55;
    if short_cap {
        different &= 0x14_51_45 | different << 2 | different << 4;
    }
    // Reverse to put the newest letter first. Multiplying by 111
    // in base four sums three adjacent digits without a carry.
    // Compare the four triplet counts lexicographically to (1,1,1,1).
    let digits = different.reverse_bits() >> 9;
    (digits * 0x15) & 0xc3_0c_30 <= 0x41_04_10
}

// Keep the ten lookups sharing the last three letters close together.
fn slot(code: u32) -> usize {
    ((code & 63) << 6 | (code >> 6 & 63)) as usize
}

// All possible K=3 events within a nondecreasing interval of target
// positions. Keep each key's occurrences in order for a wide strip.
// For a narrow one, link them back from the current right edge.
pub(super) struct Triplets<'a, const ORDERED: bool> {
    target: &'a [u8],
    code: u32,
    // Previous occurrence (or this position if ordered) and projected word.
    links: Vec<(u32, u32)>,
    head: [u32; 4096],
    remaining: usize,
    short_cap: bool,
}

impl<'a, const ORDERED: bool> Triplets<'a, ORDERED> {
    pub(super) fn new(target: &'a [u8], remaining: usize, short_cap: bool) -> Result<Self, Decline> {
        let mut this = Self { target, code: 0, links: Vec::new(), head: [0; 4096], remaining, short_cap };
        if ORDERED {
            this.order()?;
        } else {
            this.links.try_reserve_exact(target.len())?;
        }
        Ok(this)
    }

    // A wide interval revisits most hits. Store each list in reading
    // order for a linear scan, followed by a stop at the largest
    // possible index. Reconstruct the rolling word backwards during
    // the scatter. No separate array of projected words is needed.
    fn order(&mut self) -> Result<(), Decline> {
        let t = self.target;
        let axis = if self.short_cap { 4 } else { 5 };
        let mut code = 0;
        for (j, &c) in t.iter().enumerate() {
            code = code << 2 | letter(c);
            if j >= axis { self.head[slot(code)] += 1; }
        }
        let mut end = 0;
        for count in &mut self.head {
            end += *count;
            *count = end;
            end += 1;
        }
        super::grow(&mut self.links, end as usize)?;
        for &stop in &self.head { self.links[stop as usize].0 = u32::MAX; }
        for j in (axis..t.len()).rev() {
            let at = &mut self.head[slot(code)];
            *at -= 1;
            self.links[*at as usize] = (j as u32, code);
            code >>= 2;
            if j >= 16 { code |= letter(t[j - 16]) << 30; }
        }
        Ok(())
    }

    fn forward(
        &mut self, q: &[u32], start: usize, end: usize, mut emit: impl FnMut(usize, usize, u32, u32),
    ) -> bool {
        // Both walls only advance, so discarded hits cannot re-enter.
        for (i, &x) in q.iter().enumerate() {
            for key in KEYS {
                let at = &mut self.head[slot(x) ^ key];
                while self.links[*at as usize].0 < start as u32 { *at += 1; }
                for &(j, y) in &self.links[*at as usize..] {
                    if j >= end as u32 { break; }
                    if self.remaining == 0 { return false; }
                    self.remaining -= 1;
                    if supported((x ^ y) >> 6, self.short_cap) {
                        emit(i, j as usize, x, y);
                    }
                }
            }
        }
        true
    }

    // Never report a partial set as complete if the visit budget runs out.
    pub(super) fn mark(
        &mut self, q: &[u32], start: usize, end: usize, mut emit: impl FnMut(usize, usize, u32, u32),
    ) -> bool {
        debug_assert!(end <= self.target.len());
        if ORDERED { return self.forward(q, start, end, emit); }
        debug_assert!(self.links.len() <= end);
        // Six paired letters are necessary, or five with the short cap.
        // Then the sixth may be padding on just one input at an axis.
        let short_cap = self.short_cap;
        let axis = if short_cap { 4 } else { 5 };
        for j in self.links.len()..end {
            self.code = self.code << 2 | letter(self.target[j]);
            let prev = if j >= axis {
                std::mem::replace(&mut self.head[slot(self.code)], j as u32)
            } else { 0 };
            self.links.push((prev, self.code));
        }
        let first = start.max(axis);
        for (i, &x) in q.iter().enumerate() {
            // The last three match. Enumerate all Hamming-one
            // projections of the preceding triplet plus identity.
            for key in KEYS {
                let mut j = self.head[slot(x) ^ key] as usize;
                while j >= first {
                    if self.remaining == 0 { return false; }
                    self.remaining -= 1;
                    let (prev, y) = self.links[j];
                    if supported((x ^ y) >> 6, short_cap) {
                        emit(i, j, x, y);
                    }
                    j = prev as usize;
                }
            }
        }
        true
    }
}
