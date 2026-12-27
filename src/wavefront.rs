//! Unit-edit geometry, match extension and frontier storage. The caller
//! chooses which rows to visit and whether to keep searching.
//!
//! On diagonal z = h - v (target minus query bytes consumed), store only
//! the largest h reachable within the row's edit budget. Earlier cells on
//! that diagonal cost no more: in the unit-cost recurrence, either neighbour
//! of the diagonal predecessor can improve its cost by at most one, which
//! the gap step costs back. This also justifies clipping an overshoot.

use std::collections::TryReserveError;

#[inline]
fn chunk<const N: usize, const REVERSE: bool>(s: &[u8]) -> Option<(&[u8; N], &[u8])> {
    if REVERSE {
        s.split_last_chunk().map(|(rest, last)| (last, rest))
    } else {
        s.split_first_chunk()
    }
}

/// Skip whole equal blocks. Inspect individual words only in the first
/// unequal block or in the trailing partial block.
#[inline]
pub(crate) fn common_end<const REVERSE: bool>(mut a: &[u8], mut b: &[u8]) -> usize {
    let mut matched = 0;
    while let (Some((x, rest_a)), Some((y, rest_b))) = (chunk::<32, REVERSE>(a), chunk::<32, REVERSE>(b)) {
        if x != y {
            return matched + matching_words::<REVERSE>(x, y);
        }
        matched += 32;
        (a, b) = (rest_a, rest_b);
    }
    matched + matching_words::<REVERSE>(a, b)
}

/// Count equal bytes a word at a time, working from the back for suffix searches.
#[inline]
pub(crate) fn matching_words<const REVERSE: bool>(a: &[u8], b: &[u8]) -> usize {
    #[inline]
    fn scan<'a, 'b, const REV: bool>(
        words: impl Iterator<Item = (&'a [u8], &'b [u8])>,
        tail: impl Iterator<Item = (&'a u8, &'b u8)>,
    ) -> usize {
        let mut matched = 0;
        for (x, y) in words {
            let xor = u64::from_le_bytes(x.try_into().unwrap())
                ^ u64::from_le_bytes(y.try_into().unwrap());
            if xor != 0 {
                let bits = if REV { xor.leading_zeros() } else { xor.trailing_zeros() };
                return matched + bits as usize / 8;
            }
            matched += 8;
        }
        matched + tail.take_while(|(x, y)| x == y).count()
    }
    let n = a.len().min(b.len());
    if REVERSE {
        let x = a[a.len() - n..].rchunks_exact(8);
        let y = b[b.len() - n..].rchunks_exact(8);
        let tail = x.remainder().iter().rev().zip(y.remainder().iter().rev());
        scan::<true>(x.zip(y), tail)
    } else {
        let x = a[..n].chunks_exact(8);
        let y = b[..n].chunks_exact(8);
        let tail = x.remainder().iter().zip(y.remainder());
        scan::<false>(x.zip(y), tail)
    }
}

pub(crate) fn matching_ends(a: &[u8], b: &[u8]) -> (usize, usize) {
    let prefix = common_end::<false>(a, b);
    let suffix = if prefix == a.len().min(b.len()) {
        0
    } else {
        common_end::<true>(&a[prefix..], &b[prefix..])
    };
    (prefix, suffix)
}

pub(crate) fn trim<'a, 'b>(a: &'a [u8], b: &'b [u8]) -> (&'a [u8], &'b [u8]) {
    let (prefix, suffix) = matching_ends(a, b);
    (&a[prefix..a.len() - suffix], &b[prefix..b.len() - suffix])
}

pub(crate) fn coordinates_fit(n: usize, m: usize) -> bool {
    n.saturating_add(m) < i32::MAX as usize
}

/// Rectangle and inclusive cutoff for a pinned search. Use the same cone
/// when reconstructing a row as when computing it.
#[derive(Clone, Copy)]
pub(crate) struct Shape {
    pub(crate) n: i32,
    pub(crate) m: i32,
    pub(crate) limit: i32,
}

impl Shape {
    #[inline]
    pub(crate) fn band<const ANCHORED: bool>(self, score: i32) -> (i32, i32) {
        // Each remaining edit changes the diagonal by at most one. An
        // anchored endpoint can have any diagonal at or below `end`.
        // Intersect in i64: end +/- remaining need not fit in i32.
        let end = i64::from(self.m - self.n);
        let remaining = i64::from(self.limit - score);
        let mut lo = -score.min(self.n);
        if !ANCHORED {
            lo = i64::from(lo).max(end - remaining) as i32;
        }
        let hi = i64::from(score.min(self.m)).min(end + remaining) as i32;
        (lo, hi)
    }
}

pub(crate) const UNREACHABLE: i32 = -2; // Adding one to a sentinel must still be negative.
const INLINE_WIDTH: usize = 2 * 16 + 1;

struct Row {
    inline: [i32; INLINE_WIDTH + 4],
    spill: Vec<i32>,
}

impl Row {
    fn new() -> Self {
        Self { inline: [UNREACHABLE; INLINE_WIDTH + 4], spill: Vec::new() }
    }

    fn stored(&self, width: usize) -> &[i32] {
        if width <= INLINE_WIDTH { &self.inline } else { &self.spill }
    }

    // Two guards on either side for a one-diagonal change of the row bounds.
    // Live cells always start at 2, so only the right guards can become stale
    // when a narrowed row reuses backing that previously held a wider row.
    fn slots(&mut self, width: usize) -> Result<&mut [i32], TryReserveError> {
        let len = width + 4;
        if width <= INLINE_WIDTH {
            return Ok(&mut self.inline[..len]);
        }
        if len > self.spill.len() {
            self.spill.try_reserve(len - self.spill.len())?;
            self.spill.resize(len, UNREACHABLE);
        }
        Ok(&mut self.spill)
    }
}

// Insertion and substitution advance h; deletion advances only v.
#[inline]
fn next_offset(left: i32, center: i32, right: i32) -> i32 {
    right.max(left.max(center) + 1)
}

#[inline]
pub(crate) fn word_at<const REVERSE: bool>(bytes: &[u8], pos: i32) -> Option<u64> {
    // In reverse, the word ends at len - pos instead of starting at pos.
    // Negative starts (including words crossing the left edge) fail get.
    let start = if REVERSE { bytes.len() as i32 - pos - 8 } else { pos };
    let i = start as u32 as usize;
    Some(u64::from_le_bytes(bytes.get(i..i.checked_add(8)?)?.try_into().unwrap()))
}

/// Returns the consumed target length when an anchored row reaches the query end.
#[inline]
pub(crate) fn advance<const ANCHORED: bool, const REVERSE: bool, const WIDE_ANCHOR: bool>(
    a: &[u8], b: &[u8], lo: i32, source: &[i32], dest: &mut [i32], mut upper: Option<&mut i32>,
) -> Option<i32> {
    // An edit plus a mismatch in the first word advances by at most eight
    // bytes. Only the slow path can exceed this bound on the whole row.
    if let Some(bound) = upper.as_deref_mut() {
        *bound = bound.saturating_add(8);
    }
    // A short global row costs less to seed and extend in one pass. On
    // larger rows the separate seed loop can vectorize across diagonals.
    if !ANCHORED && dest.len() <= 16 {
        for ((z, slot), p) in (lo..).zip(dest).zip(source.windows(3)) {
            *slot = next_offset(p[0], p[1], p[2]);
            extend_diagonal::<false, REVERSE, false>(a, b, z, slot, upper.as_deref_mut());
        }
        return None;
    }
    for (p, slot) in source.windows(3).zip(dest.iter_mut()) {
        *slot = next_offset(p[0], p[1], p[2]);
    }
    for (z, slot) in (lo..).zip(dest) {
        if extend_diagonal::<ANCHORED, REVERSE, WIDE_ANCHOR>(a, b, z, slot, upper.as_deref_mut()) {
            return Some(*slot);
        }
    }
    None
}

// Called once per live diagonal; keep the seed in a register on the in-place path.
#[inline(always)]
fn extend_diagonal<const ANCHORED: bool, const REVERSE: bool, const WIDE_ANCHOR: bool>(
    a: &[u8], b: &[u8], z: i32, slot: &mut i32, upper: Option<&mut i32>,
) -> bool {
    let mut h = *slot;
    // A mismatch within the first word cannot reach the query end.
    if let (Some(x), Some(y)) = (word_at::<REVERSE>(a, h - z), word_at::<REVERSE>(b, h)) {
        let xor = x ^ y;
        if xor != 0 {
            let bits = if REVERSE { xor.leading_zeros() } else { xor.trailing_zeros() };
            *slot = h + (bits / 8) as i32;
            return false;
        }
        h += 8;
    }
    // Saturate a step just outside the rectangle. Removing one byte from both
    // prefixes cannot increase their edit distance, so the clipped cell is reachable.
    let edge = (b.len() as i32).min(a.len() as i32 + z);
    *slot = if h < 0 {
        UNREACHABLE
    } else if h >= edge {
        edge
    } else {
        let v = (h - z) as usize;
        let p = h as usize;
        let (x, y) = if REVERSE {
            (&a[..a.len() - v], &b[..b.len() - p])
        } else {
            (&a[v..], &b[p..])
        };
        let matched = if ANCHORED && !WIDE_ANCHOR {
            matching_words::<REVERSE>(x, y)
        } else {
            common_end::<REVERSE>(x, y)
        };
        h + matched as i32
    };
    if let Some(bound) = upper {
        *bound = (*bound).max(*slot);
    }
    ANCHORED && *slot - z == a.len() as i32
}

// Recreate the seeds of a completed row. An advance of 40 bytes covers
// the first word and a full 32-byte chunk. Prefer chunks when at least
// a quarter of the diagonals could skip one.
pub(crate) fn long_runs(source: &[i32], row: &[i32]) -> bool {
    let mut count = 0;
    for (p, &end) in source.windows(3).zip(row) {
        let start = next_offset(p[0], p[1], p[2]);
        count += usize::from(i64::from(end) - i64::from(start) >= 40);
    }
    count * 4 >= row.len()
}

pub(crate) struct Front {
    rows: [Row; 2],
    odd: bool,
    lo: i32,
    width: usize,
}

impl Front {
    pub(crate) fn new() -> Self {
        let mut rows = [Row::new(), Row::new()];
        rows[0].inline[2] = 0; // The caller already trimmed the matching end.
        Self { rows, odd: false, lo: 0, width: 1 }
    }

    pub(crate) fn reset(&mut self) {
        // A growing row relies on pristine guards in both backing stores.
        for row in &mut self.rows {
            row.inline.fill(UNREACHABLE);
            row.spill.clear();
        }
        self.rows[0].inline[2] = 0;
        self.odd = false;
        self.lo = 0;
        self.width = 1;
    }

    // A scalar probe no longer needs its active rows once replay starts.
    pub(crate) fn release_spill(&mut self) {
        for row in &mut self.rows { row.spill = Vec::new(); }
    }

    pub(crate) fn seed(&mut self, lo: i32, row: &[i32]) -> Result<(), TryReserveError> {
        self.lo = lo;
        self.width = row.len();
        self.rows[0].slots(row.len())?[2..2 + row.len()].copy_from_slice(row);
        Ok(())
    }

    pub(crate) fn offsets(&self) -> &[i32] {
        &self.rows[self.odd as usize].stored(self.width)[2..2 + self.width]
    }

    pub(crate) fn furthest(&self) -> i32 {
        *self.offsets().iter().max().unwrap()
    }

    #[inline]
    pub(crate) fn step<const ANCHORED: bool, const REVERSE: bool>(
        &mut self, a: &[u8], b: &[u8], lo: i32, hi: i32, upper: Option<&mut i32>,
    ) -> Result<Option<i32>, TryReserveError> {
        let [even, odd] = &mut self.rows;
        let (prev, curr) = if self.odd { (odd, even) } else { (even, odd) };
        let width = (hi - lo + 1) as usize;
        let first = (lo - self.lo + 1) as usize;
        let source = &prev.stored(self.width)[first..first + width + 2];
        let slots = curr.slots(width)?;
        // Each band has a min of affine upper bounds and a max of affine
        // lower bounds, so width never grows after shrinking. While growing,
        // neither backing store can have stale cells beyond the new width.
        if width <= self.width {
            slots[2 + width..4 + width].fill(UNREACHABLE);
        }
        self.lo = lo;
        self.width = width;
        self.odd = !self.odd;
        Ok(advance::<ANCHORED, REVERSE, false>(a, b, lo, source, &mut slots[2..2 + width], upper))
    }

    // Keep row expansion out of the bidirectional scheduling loops. Inlining
    // it there slows even rows that finish before the first density check.
    #[inline(never)]
    pub(crate) fn expand<const REVERSE: bool>(
        &mut self, a: &[u8], b: &[u8], score: i32, upper: Option<&mut i32>,
    ) -> Result<(), TryReserveError> {
        let lo = -score.min(a.len() as i32);
        let hi = score.min(b.len() as i32);
        self.step::<false, REVERSE>(a, b, lo, hi, upper).map(|_| ())
    }
}

/// Reverse diagonal r is forward diagonal `end - r`. Prefix distance
/// is nondecreasing along a diagonal: overlapping reaches on that diagonal
/// therefore certify a path costing at most the sum of the two budgets.
/// Conversely, splitting any optimal path at these edit budgets gives an
/// overlap. Testing successive budget sums therefore finds the minimum.
#[inline]
pub(crate) fn meeting(f: &Front, r: &Front, end: i32, m: i32) -> Option<(i32, i32)> {
    let hi_f = f.lo + (f.width as i32 - 1);
    let hi_r = r.lo + (r.width as i32 - 1);
    let lo = f.lo.max(end - hi_r);
    let hi = hi_f.min(end - r.lo);
    if hi < lo {
        return None;
    }
    let forward = &f.offsets()[(lo - f.lo) as usize..=(hi - f.lo) as usize];
    let reverse = &r.offsets()[(end - hi - r.lo) as usize..=(end - lo - r.lo) as usize];
    forward.iter().zip(reverse.iter().rev()).position(|(&x, &y)| x >= m - y)
        .map(|i| (lo + i as i32, forward[i]))
}

// The lowest diagonal moves left by one per edit. Each slot holds the
// previous right neighbor; carry the two overwritten neighbors in registers.
#[inline]
pub(crate) fn inline_step<const REVERSE: bool>(
    a: &[u8], b: &[u8], score: i32, row: &mut [i32],
) -> Option<i32> {
    let (mut left, mut center) = (UNREACHABLE, UNREACHABLE);
    for (z, slot) in (-score..).zip(row) {
        let right = *slot;
        *slot = next_offset(left, center, right);
        (left, center) = (center, right);
        if extend_diagonal::<true, REVERSE, false>(a, b, z, slot, None) {
            return Some(*slot);
        }
    }
    None
}

