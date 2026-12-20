//! A lower bound on the price still to pay *in addition to* the drift.
//! A literal word missing everywhere in the other input must be disrupted.
//! Hash collisions can only hide a missing word.

use super::{Decline, Model, TILE, grow};

const WORD: usize = 8;
const BITS: usize = 1 << 16;

fn slot(bytes: &[u8]) -> (usize, u64) {
    let word = u64::from_le_bytes(*bytes.first_chunk().unwrap());
    let index = (word.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> (64 - BITS.ilog2())) as usize;
    (index / 64, 1 << (index % 64))
}

pub(in crate::affine) struct Words([u64; BITS / 64]);

impl Words {
    pub(in crate::affine) fn new(bytes: &[u8]) -> Self {
        let mut seen = Self([0; BITS / 64]);
        seen.insert_all(bytes);
        seen
    }

    // Test both overlapping words of each (WORD + 1)-byte window.
    // Either absence proves the whole window absent. The first WORD
    // positions have no such window ending there and remain unmarked.
    pub(in crate::affine) fn missing_ends<'a>(&'a self, bytes: &'a [u8]) -> impl Iterator<Item = bool> + Clone + 'a {
        let mut words = bytes.windows(WORD);
        let mut previous = words.next().is_some_and(|w| self.absent(w));
        let marks = words.map(move |w| {
            let absent = self.absent(w);
            let marked = previous || absent;
            previous = absent;
            marked
        });
        std::iter::repeat_n(false, WORD.min(bytes.len())).chain(marks)
    }

    pub(in crate::affine) const LAG: usize = WORD;

    fn insert_all(&mut self, bytes: &[u8]) {
        for w in bytes.windows(WORD) {
            let (i, bit) = slot(w);
            self.0[i] |= bit;
        }
    }

    fn absent(&self, w: &[u8]) -> bool {
        let (i, bit) = slot(w);
        self.0[i] & bit == 0
    }
}

// On a free-end search, finding half the words rules out the grid.
// Try one displacement only. Even if every other word were absent,
// the resulting bound must still fit the caller's cutoff.
pub(in crate::affine) fn skip_index(a: &[u8], b: &[u8], unit: usize, cutoff: usize) -> bool {
    let (words, _) = a.as_chunks::<WORD>();
    let need = words.len().div_ceil(2);
    if (words.len() - need) * unit > cutoff { return false; }
    let Some(first) = words.first() else { return true; };
    let Some(i) = memchr::memmem::find(b, first) else { return false; };
    let (other, _) = b[i..].as_chunks::<WORD>();
    words.iter().zip(other).filter(|(x, y)| x == y).count() >= need
}

// A legal free-end path must consume all of a. Each missing disjoint
// word requires at least one edit of its own, anywhere in the rectangle.
pub(in crate::affine) fn disjoint(a: &[u8], b: &[u8]) -> (usize, usize) {
    let seen = Words::new(b);
    let (words, _) = a.as_chunks::<WORD>();
    let missing = words.iter().filter(|&w| seen.absent(w)).count();
    (missing, words.len())
}

// Scan backwards so each suffix inherits the disjoint words already
// found to its right. A word starting at i can only survive opposite
// a position >= i - reach, by the total gap budget. Grow the index to
// include every such start, including windows crossing its old boundary.
#[inline(never)]
fn prices(
    a: &[u8], b: &[u8], out: &mut [i64], step: usize, reach: usize, charge: i64, discount: i64,
) {
    let mut seen = Words([0; BITS / 64]);
    let mut indexed = b.len();
    let mut end = a.len();
    let mut cost = 0;
    for (k, bound) in out.iter_mut().enumerate().rev() {
        let start = k * step;
        let first = start.saturating_sub(reach).min(b.len());
        seen.insert_all(&b[first..(indexed + WORD - 1).min(b.len())]);
        indexed = first;
        while end >= start + WORD {
            if seen.absent(&a[end - WORD..end]) {
                cost += charge;
                end -= WORD;
            } else {
                end -= 1;
            }
        }
        *bound = (cost - discount).max(0);
    }
}

pub(super) fn suffixes<'a>(
    model: Model, q: &[u8], t: &[u8], height: usize, reach: (usize, usize), storage: &'a mut Vec<i64>,
) -> Result<(&'a [i64], &'a [i64]), Decline> {
    let charge = model.disruption() as i64;
    if q.len().min(t.len()) < 2048 || charge == 0 { return Ok((&[], &[])); }

    // Consider a path leaving a row, with d >= 0 extra target bytes.
    // Subtract e*d, e the cheaper extension. Each fresh target-only gap
    // still costs >= g(1)-e and disrupts at most one query word. Each
    // query-only gap pays that opening plus >= 2e per byte. To touch r
    // words it consumes >= 2(r-1) bytes, so charge <= 4e covers the
    // remaining words. A continuation can lack the first opening.
    // Also discount one opening of the shallowest piece, because the
    // corner test already charges g(d) <= e*d + that opening.
    let discount = charge + i64::from(model.first.start - model.first.extend);
    let n = q.len().div_ceil(height);
    let m = t.len().div_ceil(TILE);
    grow(storage, n + m)?;
    let (down, across) = storage[..n + m].split_at_mut(n);
    prices(q, t, down, height, reach.0, charge, discount);
    prices(t, q, across, TILE, reach.1, charge, discount);
    Ok((down, across))
}

#[test]
fn windows_crossing_an_index_boundary() {
    let a: Vec<_> = (0..113).collect();
    let b = &a[16..];
    for step in [1, 7, 11, 16, 64] {
        let mut suffix = vec![0; a.len().div_ceil(step)];
        prices(&a, b, &mut suffix, step, 16, 1, 0);
        // Every word past the initial gap survives exactly at the
        // first allowed column. Several cross the old index boundary.
        assert!(suffix[16usize.div_ceil(step)..].iter().all(|&v| v == 0));
    }
    let mut suffix = [0; 11];
    prices(&a, b, &mut suffix, 11, 3, 1, 0);
    assert!(suffix[9] > 0);
}
