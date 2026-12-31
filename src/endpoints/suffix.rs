//! Reject groups of ends by the infix distance to a projected query suffix.
//! Dropping a prefix of the aligned query leaves an alignment ending at the
//! same target position. Projecting bytes to two-bit digits can only remove
//! mismatches. Thus even with indels this score is a lower bound; the usual
//! verifier still scores the original bytes and the full query.

use super::{Pending, Verify, packed::digit};
use wide::{bytemuck::cast, u8x16, u32x4};

// Interleave four independent carry chains. Each vector scores four stripes
// of text, keeping one bit per bin of possible ends in each stripe.
const GROUPS: usize = 4;
const STRIPES: usize = 4 * GROUPS;
const WIDTH: usize = u32::BITS as usize;
const BIN: usize = 16;
const ROWS: usize = u64::BITS as usize;
// At least eight bins per stripe to amortize up to three bins of history.
pub(super) const MIN: usize = STRIPES * 8 * BIN;

pub(super) fn eligible(n: usize, k: usize) -> bool {
    // At 12 errors per 32 bases unrelated DNA frequently survives.
    // Leave one edit of margin when verifying needs a second word;
    // the wider literal suffix is then cheaper than excessive rescoring.
    let limit = 3 * n.min(WIDTH) / 8;
    cfg!(any(
        all(target_arch = "aarch64", target_feature = "neon"),
        target_feature = "ssse3",
        target_feature = "simd128",
    )) && k + usize::from(n > 64) <= limit
}

#[derive(Clone, Copy)]
struct Column {
    positive: u32x4,
    negative: u32x4,
    score: u32x4,
}

impl Column {
    // Myers column with a free target prefix. The high bit carries the
    // horizontal score change; no carry crosses a stripe boundary.
    #[inline(always)]
    fn advance(&mut self, eq: u32x4) {
        let Self { positive: p, negative: m, score } = *self;
        let x = eq | m;
        let d = (((eq & p) + p) ^ p) | x;
        let inc = m | !(d | p);
        let dec = p & d;
        self.positive = (dec << 1u32) | !(x | (inc << 1u32));
        self.negative = x & (inc << 1u32);
        self.score = score + (inc >> 31u32) - (dec >> 31u32);
    }
}

// A group contains four adjacent bytes from each of four stripes. Broadcast
// one column within each lane, then look up all four bytes of its mask.
#[inline(always)]
fn equality(table: u8x16, group: u8x16, column: usize) -> u32x4 {
    let select = u8x16::from_array(std::array::from_fn(|i| (i / 4 * 4 + column) as u8));
    let offsets = u8x16::from_array([0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3]);
    cast(table.shuffle(group.shuffle(select) | offsets))
}

fn filter(
    text: &[u8], stride: usize, rows: usize, table: u8x16, width: usize, k: u32,
) -> Option<[u64; STRIPES]> {
    let stripes: [[&[u8]; 4]; GROUPS] = std::array::from_fn(|i| std::array::from_fn(|lane| {
        let start = (i * 4 + lane) * stride;
        &text[start..start + rows * BIN]
    }));
    let mut columns = [Column {
        positive: u32x4::MAX,
        negative: u32x4::ZERO,
        score: u32x4::splat(width as u32),
    }; GROUPS];
    let mut marked = [0; STRIPES];
    let mut marked_rows = 0;
    for row in 0..rows {
        let mut best = [u32x4::splat(WIDTH as u32); GROUPS];
        for block in 0..BIN / 4 {
            let at = row * BIN + block * 4;
            let groups = stripes.map(|stripes| {
                let bytes: u8x16 = cast(stripes.map(|s| *s[at..].first_chunk::<4>().unwrap()));
                (bytes & u8x16::splat(6)) << 1u32 // 4 * digit(byte)
            });
            for byte in 0..4 {
                for i in 0..GROUPS {
                    columns[i].advance(equality(table, groups[i], byte));
                    best[i] = best[i].min(columns[i].score);
                }
            }
        }
        if best.into_iter().reduce(u32x4::min).unwrap().reduce_min() <= k {
            // Allow an isolated hit spanning two bins. If more than half
            // the rows need unpacking, hand just this tile to the verifier.
            marked_rows += 1;
            if marked_rows > 2 + row / 2 { return None; }
            for (bits, scores) in marked.as_chunks_mut::<4>().0.iter_mut().zip(best) {
                for (mask, score) in bits.iter_mut().zip(scores.to_array()) {
                    if score <= k { *mask |= 1 << row; }
                }
            }
        }
    }
    Some(marked)
}

pub(super) fn ranges(query: &[u8], target: &[u8], k: usize, verify: &mut Verify<'_>) {
    let width = query.len().min(WIDTH);
    let mut masks = [0u32; 4];
    // Right-align the final row at bit 31. Unused low bits never match,
    // so their vertical differences stay positive and contribute no carry.
    for (i, &b) in query.iter().rev().take(width).enumerate() {
        masks[digit(b)] |= 1 << (WIDTH - 1 - i);
    }
    let table = cast(masks);
    // The first owned end can consume width+k bytes of the projected
    // suffix. Round its left context up to whole bins for exact ownership.
    let history = (width + k - 1).div_ceil(BIN);
    let mut base: usize = 0;
    while target.len() - base >= MIN / 2 {
        let start = base.saturating_sub(history * BIN);
        let bins = ((target.len() - start) / BIN - history) / STRIPES;
        let stride = bins.min(ROWS - history) * BIN;
        let end = start + stride * STRIPES + history * BIN;
        let rows = stride / BIN + history;
        let Some(candidates) = filter(&target[start..end], stride, rows, table, width, k as u32) else {
            if !verify(base + 1, end) { return; }
            base = end;
            continue;
        };
        // Drain stripes in text order. Merge bins whose full-query
        // verification windows overlap, never re-emitting a history end.
        let mut pending = Pending::new(base);
        for (stripe, mut bits) in candidates.into_iter().enumerate() {
            let offset = start + stripe * stride;
            if offset != 0 { bits &= u64::MAX << history; }
            while bits != 0 {
                let lo = offset + bits.trailing_zeros() as usize * BIN;
                if !pending.push(lo.saturating_sub(query.len() + k), lo + 1, lo + BIN, verify) { return; }
                bits &= bits - 1;
            }
        }
        if !pending.finish(true, end, verify) { return; }
        base = end;
    }
    if base < target.len() { verify(base + 1, target.len()); }
}
