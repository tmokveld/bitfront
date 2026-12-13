//! Short score lags: each input is a contiguous slice with null guards.
//! Compute all I, D and M seeds for a piece together, then extend M. The
//! lookups in the vectorizable part don't depend on individual offsets.

use super::{Band, Error, Hit, Rows, Scoring, Search, Workspace};
use crate::wavefront::word_at;

// Negative reaches may be incremented once per score. The dense route only
// accepts scores < i32::MAX, so an unreachable reach stays negative.
const NIL: i32 = i32::MIN;
const MAX_LAG: usize = u64::BITS as usize;

#[derive(Default)]
pub(super) struct Scratch {
    null: Vec<i32>,
    rings: [Ring; 2],
}

#[derive(Default)]
struct Ring {
    slots: Vec<Strip>,
    next: Strip,
}

#[derive(Default)]
struct Strip {
    lo: i32,
    stride: usize,
    cells: Vec<i32>,
}

fn grow(cells: &mut Vec<i32>, n: usize) -> Result<(), Error> {
    if cells.len() < n {
        cells.try_reserve(n - cells.len())?;
        cells.resize(n, NIL);
    }
    Ok(())
}

// A band expands by at most one diagonal per unit cost. Padding by the
// reader's lag plus its neighbor displacement covers every future window.
fn live(row: &mut [i32], guard: usize) -> &mut [i32] {
    let (left, rest) = row.split_at_mut(guard);
    let (body, right) = rest.split_at_mut(rest.len() - guard);
    left.fill(NIL);
    right.fill(NIL);
    body
}

impl Strip {
    fn write(&mut self, lo: i32, width: usize, guard: usize) -> Result<(&mut [i32], &mut [i32]), Error> {
        self.lo = lo - guard as i32;
        self.stride = width + 2 * guard;
        grow(&mut self.cells, 2 * self.stride)?;
        let (i, d) = self.cells[..2 * self.stride].split_at_mut(self.stride);
        Ok((live(i, guard), live(d, guard)))
    }

    fn read(&self, lo: i32, width: usize) -> (&[i32], &[i32]) {
        let first = (lo - self.lo) as usize;
        let (i, d) = self.cells.split_at(self.stride);
        (&i[first+1..][..width], &d[first-1..][..width])
    }
}

impl Ring {
    fn ensure_slots(&mut self, stride: usize) -> Result<(), Error> {
        if self.slots.len() < stride {
            self.slots.try_reserve(stride - self.slots.len())?;
            self.slots.resize_with(stride, Strip::default);
        }
        Ok(())
    }
}

#[inline(always)]
fn legal(h: i32, edge: i32) -> i32 {
    if h <= edge { h } else { NIL }
}

// Keep the substitution input and the merge into a previous piece in
// separate monomorphizations, so neither loop has a conditional load of M.
struct Kernel<'a> {
    search: &'a Search<'a>,
    lo: i32,
    source: &'a [i32],
    ins: &'a [i32],
    del: &'a [i32],
    out_i: &'a mut [i32],
    out_d: &'a mut [i32],
}

impl Kernel<'_> {
    #[inline(always)]
    fn apply<const MERGE: bool>(self, subs: &[i32], dest: &mut [i32]) {
        let width = dest.len();
        let source = &self.source[..width + 2];
        let ins = &self.ins[..width];
        let del = &self.del[..width];
        let out_i = &mut self.out_i[..width];
        let out_d = &mut self.out_d[..width];
        let subs = &subs[..width];
        for i in 0..width {
            let edge = self.search.last(self.lo + i as i32);
            let insert = legal(source[i + 2], edge).max(legal(ins[i], edge));
            let delete = legal(source[i] + 1, edge).max(legal(del[i] + 1, edge));
            out_i[i] = insert;
            out_d[i] = delete;
            let other = if MERGE { dest[i] } else { legal(subs[i] + 1, edge) };
            dest[i] = insert.max(delete).max(other);
        }
    }
}

impl Search<'_> {
    /// Price one real script to tighten the return cone on long pinned
    /// searches. A bad guess only widens the cone. Never accept this script
    /// or use its positions as anchors in the exact search.
    fn global_bound<const N: usize>(&self, first: usize, scoring: &Scoring<N>) -> usize {
        let Scoring { mismatch, gaps, limit, .. } = *scoring;
        let gap = |len: usize| gaps.iter().map(|g| g.open + len * g.extend).min().unwrap();
        let (mut q, mut t) = (&self.query[first..], &self.target[first..]);
        let mut cost = 0;
        while q.len().min(t.len()) >= 8 && cost < limit {
            let a = u64::from_le_bytes(*q.first_chunk().unwrap());
            let b = u64::from_le_bytes(*t.first_chunk().unwrap());
            if (a ^ b) as u8 == 0 {
                let same = crate::wavefront::matching_words::<false>(q, t);
                q = &q[same..];
                t = &t[same..];
                continue;
            }
            // Try a substitution, then a short indel, using five bytes
            // of lookahead in the same pair of machine words.
            const MASK: u64 = (1 << 40) - 1;
            if ((a ^ b) >> 8) & MASK != 0 {
                let mut shift: i32 = 0;
                for n in 1..=3 {
                    if ((a >> (8 * n)) ^ b) & MASK == 0 { shift = n; break; }
                    if ((b >> (8 * n)) ^ a) & MASK == 0 { shift = -n; break; }
                }
                if shift != 0 {
                    cost += gap(shift.unsigned_abs() as usize);
                    q = &q[shift.max(0) as usize..];
                    t = &t[(-shift).max(0) as usize..];
                    continue;
                }
                // The remaining length difference predicts a long gap.
                // Also allow a word's worth of drift in the suffix.
                let d = q.len().abs_diff(t.len());
                if d > 8 {
                    let (long, short) = if q.len() > t.len() { (&mut q, t) } else { (&mut t, q) };
                    let end = (d + 8 + 6).min(long.len());
                    if let Some(i) = long[d - 8..end].windows(6).position(|w| w == &short[..6]) {
                        let len = d - 8 + i;
                        cost += gap(len);
                        *long = &long[len..];
                        continue;
                    }
                }
            }
            q = &q[1..];
            t = &t[1..];
            cost += mismatch;
        }
        cost += q.len().min(t.len()) * mismatch;
        if q.len() != t.len() { cost += gap(q.len().abs_diff(t.len())); }
        cost.min(limit)
    }

    // A mismatching word cannot reach either end. Only long matches and
    // cells next to an edge need the full extension and termination logic.
    #[inline]
    fn extend_row<const REVERSE: bool>(&self, score: usize, lo: i32, row: &mut [i32]) -> Option<Hit> {
        for (k, h) in (lo..).zip(row) {
            // Subtracting a negative sentinel from a slice length can overflow.
            if REVERSE && *h < 0 { continue; }
            if let (Some(a), Some(b)) = (word_at::<REVERSE>(self.query, h.wrapping_sub(k)), word_at::<REVERSE>(self.target, *h)) {
                let diff = a ^ b;
                if diff != 0 {
                    let bits = if REVERSE { diff.leading_zeros() } else { diff.trailing_zeros() };
                    *h += (bits / 8) as i32;
                    continue;
                }
                *h += 8;
            }
            if *h >= 0 && let Some(hit) = self.extend::<REVERSE>(score, k, h) {
                return Some(hit);
            }
        }
        None
    }
}

pub(super) fn guard<const N: usize>(scoring: &Scoring<N>, search: &Search<'_>) -> Option<usize> {
    let mut pad = scoring.mismatch;
    for g in scoring.gaps { pad = pad.max(g.cost(1)?.checked_add(1)?); }
    let size = search.query.len() + search.target.len();
    // Leave room for both guards in a signed band width. Even a script
    // paying a separate gap opening per byte must fit the bound arithmetic.
    (pad <= MAX_LAG && scoring.limit < i32::MAX as usize
        && size < i32::MAX as usize - 2 * MAX_LAG
        && size <= usize::MAX / MAX_LAG).then_some(pad)
}

#[inline]
fn begin(rows: &mut Rows<i32>, score: usize, band: Band, pad: usize) -> Result<(&[i32], &mut [i32]), Error> {
    let padded = Band { lo: band.lo - pad as i32, hi: band.hi + pad as i32 };
    let (old, dest) = rows.begin(score, padded, NIL)?;
    Ok((old, live(dest, pad)))
}

impl Workspace {
    pub(super) fn dense<const N: usize, const TRACE: bool, const REVERSE: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, pad: usize,
        starts: Band, first: i32,
    ) -> Result<Option<Hit>, Error> {
        let (_, initial) = begin(&mut self.matches, 0, starts, pad)?;
        initial[0] = first;
        for (k, h) in (starts.lo + 1..).zip(&mut initial[1..]) { *h = k.max(0); }
        if let Some(hit) = search.extend_row::<REVERSE>(0, starts.lo + 1, &mut initial[1..]) { return Ok(Some(hit)); }

        let Scoring { mismatch, gaps, min_extend, limit } = scoring;
        let limit = if !REVERSE && search.starts.lo == search.starts.hi && search.ends.lo == search.ends.hi
            && search.query.len().min(search.target.len()) - first as usize >= 128
            && limit > pad
        {
            search.global_bound(first as usize, &scoring)
        } else {
            limit
        };
        let openings = gaps.map(|g| g.open + g.extend);
        for (g, ring) in gaps.iter().zip(&mut self.scratch.rings) {
            if (N > 1 || g.open != 0) && g.open + g.extend <= limit {
                ring.ensure_slots(g.extend)?;
            }
        }
        // A synthetic substitution row is needed only if a gap can be
        // opened before the first mismatch. Width grows at most two per score.
        if openings.iter().any(|&c| c < mismatch && c <= limit) {
            let start_width = (starts.hi - starts.lo + 1) as usize;
            grow(&mut self.scratch.null, start_width + 2 * mismatch)?;
        }
        let null = self.scratch.null.as_slice();
        // Bit d-1 marks an input at score s-d. No amount of free extension
        // can create a row without a paid predecessor. Skip unreachable
        // scores (especially before the second piece becomes affordable).
        let sub_bit = 1u64 << (mismatch - 1);
        let open_bits = openings.map(|lag| 1u64 << (lag - 1));
        let extend_bits = gaps.map(|g| 1u64 << (g.extend - 1));
        let mut recent = 1u64;
        let mut gap_recent = [0u64; N];
        let mut retired = 0;
        for score in 1..=limit {
            // Splitting a gap can't reach further than using the cheapest
            // piece for its entire length. Intersect the forward and return cones.
            let radius = gaps.iter().map(|g| score.saturating_sub(g.open) / g.extend).max().unwrap() as i32;
            let band = Band {
                lo: starts.lo.saturating_sub(radius),
                hi: starts.hi.saturating_add(radius),
            }.intersect(search.feasible((limit - score) / min_extend));
            let lo = band.lo;
            let level = |lag| self.matches.level((score - retired).wrapping_sub(lag));
            let sub = level(mismatch);
            let opens = openings.map(level);
            let (old, dest) = begin(&mut self.matches, score, band, pad)?;
            let width = dest.len();
            let subs = sub.map_or(null, |l| l.window(old, lo, width));
            let mut seeded = false;
            for j in 0..N {
                let Some(from) = opens[j] else { continue };
                let gap = gaps[j];
                let extend = gap_recent[j] & extend_bits[j] != 0;
                let active = extend || recent & open_bits[j] != 0;
                gap_recent[j] = (gap_recent[j] << 1) | u64::from(active);
                if !active { continue; }
                let source = from.window(old, lo - 1, width + 2);
                if N == 1 && gap.open == 0 {
                    // With no opening cost, M already dominates both gap states.
                    for i in 0..width {
                        let edge = search.last(lo + i as i32);
                        dest[i] = legal(source[i + 2], edge).max(legal(source[i] + 1, edge))
                            .max(legal(subs[i] + 1, edge));
                    }
                } else {
                    let ring = &mut self.scratch.rings[j];
                    let prev = &mut ring.slots[score % gap.extend];
                    let (ins, del) = if extend {
                        prev.read(lo, width)
                    } else {
                        // With no predecessor to extend, max(open, open)
                        // needs no synthetic row, even for late score holes.
                        (&source[2..], &source[..width])
                    };
                    let (out_i, out_d) = ring.next.write(lo, width, gap.extend + 1)?;
                    let kernel = Kernel { search, lo, source, ins, del, out_i, out_d };
                    if seeded {
                        kernel.apply::<true>(subs, dest);
                    } else {
                        kernel.apply::<false>(subs, dest);
                    }
                    std::mem::swap(prev, &mut ring.next);
                }
                seeded = true;
            }
            let active = seeded || recent & sub_bit != 0;
            recent = (recent << 1) | u64::from(active);
            if !active {
                dest.fill(NIL);
            } else {
                if !seeded {
                    for (i, h) in dest.iter_mut().enumerate() {
                        *h = legal(subs[i] + 1, search.last(lo + i as i32));
                    }
                }
                if let Some(hit) = search.extend_row::<REVERSE>(score, lo, dest) { return Ok(Some(hit)); }
            }
            if !TRACE && score - retired >= 2 * pad {
                retired += self.matches.retire(score - retired + 1 - pad);
            }
        }
        Ok(None)
    }
}
