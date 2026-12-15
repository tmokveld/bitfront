//! Filter four-byte seeds in groups of three. Two edits in twelve
//! bytes leave one exact six-byte half or two one-edit halves. At the
//! aligned midpoint, intersect masks for up to 64 original query IDs.
//! The two-bit projection is a necessary condition only, never a score.

use super::{Candidates, digit, key, neighborhood::spellings, roll, rolling_keys};

const LANES: usize = u64::BITS as usize;
const SIX: usize = 1 << 12;

pub(super) struct Triads {
    groups: Vec<Group>,
    count: usize,
}

struct Group {
    blocks: Vec<Block>,
    edges: Option<Edges>,
}

struct Block {
    mid: usize,
    // [exact left, exact right, one edit left, one edit right]
    halves: Vec<[u64; 4]>,
    near: Vec<[u64; 2]>,
    far: [[u64; 2]; 16],
}

struct Edges {
    width: usize,
    length: usize,
    left: Vec<u64>,
    right: Vec<u64>,
}

// Keys nearest the midpoint are significant. A deletion can consume
// one fewer byte than the lookup; accept every value for the missing byte.
fn one_edit_keys(bytes: &[u8], width: usize, reverse: bool, mut insert: impl FnMut(usize)) {
    spellings(key(bytes), bytes.len(), |word, len| {
        let pad = 2 * width.saturating_sub(len);
        let drop = 2 * len.saturating_sub(width);
        for extra in 0..1 << pad {
            insert(if reverse {
                (word & ((1 << (2 * width)) - 1)) | (extra << (2 * len))
            } else {
                ((word >> drop) << pad) | extra
            });
        }
    });
}

impl Block {
    fn new(queries: &[&[u8]], mid: usize) -> Self {
        let mut halves = vec![[0; 4]; SIX];
        let mut near = vec![[0; 2]; 256];
        let mut far = [[0; 2]; 16];
        for (i, q) in queries.iter().enumerate() {
            let bit = 1u64 << i;
            let left = &q[mid - 6..mid];
            let right = &q[mid..mid + 6];
            halves[key(left)][0] |= bit;
            halves[key(right)][1] |= bit;
            one_edit_keys(left, 6, true, |w| halves[w][2] |= bit);
            one_edit_keys(right, 6, false, |w| halves[w][3] |= bit);
            one_edit_keys(&left[2..], 4, true, |w| near[w][0] |= bit);
            one_edit_keys(&right[..4], 4, false, |w| near[w][1] |= bit);
            far[key(&left[..2])][0] |= bit;
            far[key(&right[4..])][1] |= bit;
        }
        Self { mid, halves, near, far }
    }

    #[inline]
    fn matches(&self, word: usize) -> u64 {
        // Eight target bytes on either side, enough even with two insertions.
        let left = (word >> 16) & (SIX - 1);
        let right = (word >> 4) & (SIX - 1);
        let a = &self.halves[left];
        let b = &self.halves[right];
        let mut hits = a[2] & b[3];
        if a[0] | b[1] != 0 {
            // Opposite an exact half, the four inner bytes must be within
            // one edit, or both edits are spent and the outer pair is exact
            // at one of the five possible displacements.
            let mut l = self.near[left & 255][0];
            let mut r = self.near[right >> 4][1];
            for i in 0..5 {
                l |= self.far[(word >> (20 + 2 * i)) & 15][0];
                r |= self.far[(word >> (2 * i)) & 15][1];
            }
            hits |= a[0] & r | b[1] & l;
        }
        hits
    }

    fn collect(&self, tile: &[u8], base: u32, out: &mut Candidates<'_>) -> Option<()> {
        let mut probe = |word, pos| predict(out, base, self.matches(word), pos, self.mid);
        // Each half consumes at least four bytes. Pad lookups at both
        // boundaries, never the target passed to the verifier.
        let warmup = tile.len().min(11);
        let mut word = key(&tile[..warmup]);
        for (i, &b) in tile[warmup..].iter().enumerate() {
            word = (word << 2) | digit(b);
            probe(word, i + 4)?;
        }
        word <<= 2 * (11 - warmup);
        for pos in (tile.len() - 7).max(4)..=tile.len() - 4 {
            word <<= 2;
            probe(word, pos)?;
        }
        Some(())
    }
}

impl Edges {
    fn new(queries: &[&[u8]], n: usize, k: usize) -> Self {
        // Each uncovered edge is at least 4*(k-2) bytes. At k=4, keep
        // seven digits so a deletion never needs a padded target key.
        let length = 4 * (k - 2);
        let width = length - (k - 3);
        let mut left = vec![0; 1 << (2 * width)];
        let mut right = vec![0; left.len()];
        for (i, q) in queries.iter().enumerate() {
            let bit = 1u64 << i;
            let a = &q[..length];
            let b = &q[n - length..];
            if k == 3 {
                left[key(a)] |= bit;
                right[key(b)] |= bit;
            } else {
                one_edit_keys(a, width, false, |w| left[w] |= bit);
                one_edit_keys(b, width, false, |w| right[w] |= bit);
            }
        }
        Self { width, length, left, right }
    }

    fn collect(&self, tile: &[u8], base: u32, out: &mut Candidates<'_>) -> Option<()> {
        let mask = self.left.len() - 1;
        for (pos, word) in rolling_keys(tile, self.width, mask).enumerate() {
            let left = self.left[word];
            if left == 0 { continue; }
            let start = pos + out.n - self.length - out.k;
            let end = start + self.width;
            if end > tile.len() { break; }
            let mut tail = key(&tile[start..end]);
            let mut right = self.right[tail];
            for &byte in tile[end..].iter().take(2 * out.k) {
                tail = roll(tail, byte, mask);
                right |= self.right[tail];
            }
            predict(out, base, left & right, pos, 0)?;
        }
        Some(())
    }
}

#[inline]
fn predict(out: &mut Candidates<'_>, base: u32, mut bits: u64, pos: usize, offset: usize) -> Option<()> {
    // Only the first block (midpoint 6, first group) advances through
    // fresh text. Subsequent blocks revisit an already scanned tile.
    let progress = if base == 0 && offset == 6 { pos } else { out.last };
    while bits != 0 {
        out.probe(progress)?;
        out.predict(base + bits.trailing_zeros(), pos, offset, pos)?;
        bits &= bits - 1;
    }
    Some(())
}

impl Triads {
    pub(super) fn new(queries: &[&[u8]], n: usize, k: usize) -> Option<Self> {
        // At most two 12-byte blocks; longer seeds already have an index.
        // Amortize the fixed tables over at least half a 16-lane packed
        // group. Limit extra storage to four mask groups (~2 MiB at k=4).
        if !(2..=5).contains(&k) || n / (k + 1) != 4 || !(8..=4 * LANES).contains(&queries.len()) {
            return None;
        }
        let mut groups = Vec::with_capacity(queries.len().div_ceil(LANES));
        for chunk in queries.chunks(LANES) {
            let mut blocks = Vec::with_capacity(if k == 2 { 1 } else { 2 });
            blocks.push(Block::new(chunk, 6));
            if k > 2 { blocks.push(Block::new(chunk, n - 6)); }
            // At k=5 the outer blocks are disjoint, so one costs <=2. At
            // k=3,4 they can overlap, but if both cost >=3 the two outer
            // pieces complementary to them must EACH cost <=k-3.
            let edges = matches!(k, 3 | 4).then(|| Edges::new(chunk, n, k));
            groups.push(Group { blocks, edges });
        }
        Some(Self { groups, count: queries.len() })
    }

    pub(super) fn estimated_windows(&self, bytes: usize) -> usize {
        // The two exact six-byte masks each hit with probability 1/4096
        // before checking the other side. Allow one more for fuzzy pairs.
        (3 * self.count * bytes * self.groups[0].blocks.len()).div_ceil(SIX)
    }

    pub(super) fn collect(&self, tile: &[u8], out: &mut Candidates<'_>) -> Option<()> {
        for (i, group) in self.groups.iter().enumerate() {
            let base = (i * LANES) as u32;
            for block in &group.blocks { block.collect(tile, base, out)?; }
            if let Some(edges) = &group.edges { edges.collect(tile, base, out)?; }
        }
        Some(())
    }
}
