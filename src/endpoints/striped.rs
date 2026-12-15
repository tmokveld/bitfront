//! Score independent text stripes in parallel. Unlike the projected suffix
//! filter, these are literal distances: when the query fits, report them
//! directly, even if every end qualifies.

use super::{Pending, Verify};
use std::ops::ControlFlow::{self, Break, Continue};
use wide::u64x2;

const WORD: usize = u64::BITS as usize;
// Beyond four words the extra carries and register spills cost more than
// the banded verifier. Each stripe owns at most STRIDE new ends.
const MAX: usize = 4 * WORD;
const STRIDE: usize = 1024;
// Four biased 16-bit scores per lane, including up to MAX + k - 1 history.
const ROWS: usize = (STRIDE + 2 * MAX) / 4;
const HIGH: u64 = 0x8000_8000_8000_8000;

pub(super) fn minimum(n: usize) -> usize {
    // Amortize the overlap: a four-word stripe can need 511 bytes of
    // history, so give each of its four lanes a full stride of new text.
    if n > 3 * WORD { 4 * STRIDE } else { 2 * STRIDE }
}

pub(super) fn eligible(n: usize, m: usize) -> bool {
    cfg!(any(
        all(target_arch = "aarch64", target_feature = "neon"),
        target_feature = "sse2",
        target_feature = "simd128",
    )) && (1..=MAX).contains(&n) && m >= minimum(n)
}

// A suffix is a necessary witness at the same end, even with indels.
// As in the projected filter, allow up to three edits per eight bases.
// Round up to whole words: unused rows save no carry operations. If that
// reaches the full query we can report the scores without verification.
pub(super) fn width(n: usize, k: usize) -> usize {
    n.min(k.div_ceil(3 * WORD / 8).saturating_mul(WORD))
}

pub(super) fn ranges(query: &[u8], target: &[u8], k: usize, width: usize, verify: &mut Verify<'_>) {
    let span = query.len() + k;
    let mut pending = Pending::new(0);
    let flow = scan(&query[query.len() - width..], target, k, &mut |end, _| {
        if !pending.push(end.saturating_sub(span), end, end, verify) { return Break(()); }
        // If overlapping verification windows cover an entire stride,
        // stop filtering. Earlier disjoint windows have already been emitted.
        if end - pending.first >= STRIDE {
            verify(pending.first, target.len());
            return Break(());
        }
        Continue(())
    });
    if flow.is_continue() { pending.finish(true, target.len(), verify); }
}

#[derive(Clone, Copy)]
struct Column {
    positive: u64x2,
    negative: u64x2,
}

impl Column {
    // Myers horizontal deltas cross word boundaries, never SIMD lanes.
    // The first word receives two zeros (a free target prefix). A negative
    // incoming delta also supplies the carry into the vertical addition.
    #[inline(always)]
    fn advance(&mut self, eq: u64x2, pos: u64x2, neg: u64x2) -> (u64x2, u64x2) {
        let Self { positive: p, negative: m } = *self;
        let x = eq | m;
        let matches = eq | neg;
        let d = (((matches & p) + p) ^ p) | matches;
        let inc = m | !(d | p);
        let dec = p & d;
        let shifted = (inc << 1u32) | pos;
        self.positive = (dec << 1u32) | neg | !(x | shifted);
        self.negative = x & shifted;
        (inc >> 63u32, dec >> 63u32)
    }
}

// Interleave G pairs of independent stripes. Packing scores as we go
// permits a single rejection test per tile and ordered, allocation-free
// delivery otherwise. Keep the callback out of this loop.
#[inline(never)]
fn scores<const W: usize, const G: usize>(
    stripes: [[&[u8]; 2]; G], eq: &[[u64; W]; 256], initial: usize, rows: &mut [[u64x2; G]],
) -> bool {
    let mut state = [[Column { positive: u64x2::MAX, negative: u64x2::ZERO }; W]; G];
    let mut score = [u64x2::splat(initial as u64); G];
    let mut any = u64x2::ZERO;
    for (j, row) in rows.iter_mut().enumerate() {
        let mut packed = [u64x2::ZERO; G];
        for offset in 0..4 {
            for i in 0..G {
                let [a, b] = stripes[i].map(|s| &eq[s[j * 4 + offset] as usize]);
                let (mut inc, mut dec) = (u64x2::ZERO, u64x2::ZERO);
                for w in 0..W {
                    (inc, dec) = state[i][w].advance(u64x2::from([a[w], b[w]]), inc, dec);
                }
                score[i] = score[i] + dec - inc;
                packed[i] = (packed[i] << 16u32) | score[i];
            }
        }
        *row = packed;
        for word in packed { any |= word; }
    }
    any.to_array().into_iter().any(|bits| bits & HIGH != 0)
}

type Visit<'a> = dyn FnMut(usize, usize) -> ControlFlow<()> + 'a;

pub(super) fn scan(query: &[u8], target: &[u8], k: usize, visit: &mut Visit<'_>) -> ControlFlow<()> {
    // Reduce the number of independent columns as each needs more registers.
    match query.len().div_ceil(WORD) {
        1 => tiles::<1, 6>(query, target, k, visit),
        2 => tiles::<2, 4>(query, target, k, visit),
        3 => tiles::<3, 3>(query, target, k, visit),
        4 => tiles::<4, 2>(query, target, k, visit),
        _ => unreachable!(),
    }
}

fn tiles<const W: usize, const G: usize>(
    query: &[u8], target: &[u8], k: usize, visit: &mut Visit<'_>,
) -> ControlFlow<()> {
    let n = query.len();
    let k = k.min(n);
    if k == n { visit(0, n)?; }
    // Distance is always in 0..=n. Bit 15 of bias - distance is set iff
    // the inclusive cutoff is met. No carries can enter an adjacent score.
    let bias = (1 << 15) + k;
    let mut eq = [[0u64; W]; 256];
    // Right-align the last row at the high bit of the last word. Unused
    // low rows never match and cannot generate a carry.
    for (i, &b) in query.iter().rev().enumerate() {
        eq[b as usize][W - 1 - i / WORD] |= 1 << (WORD - 1 - i % WORD);
    }

    let mut buf = [[u64x2::ZERO; G]; ROWS];
    let tile = 2 * G * STRIDE;
    for base in (0..target.len()).step_by(tile) {
        let end = (base + tile).min(target.len());
        let stride = (end - base).div_ceil(2 * G);
        // The first owned end can consume n+k bytes. Right-align shorter
        // stripes at EOF; at the beginning read ahead instead of padding.
        let len = (stride + n + k - 1).next_multiple_of(4);
        let right = |stripe: usize| (base + (stripe + 1) * stride).min(end);
        let inputs = std::array::from_fn(|i| std::array::from_fn(|lane| {
            let start = right(2 * i + lane).saturating_sub(len);
            &target[start..start + len]
        }));
        let rows = &mut buf[..len / 4];
        if !scores(inputs, &eq, bias - n, rows) { continue; }
        for stripe in 0..2 * G {
            let through = base + stripe * stride;
            let last = right(stripe);
            if through >= last { break; }
            let start = last.saturating_sub(len);
            for (i, row) in rows.iter().enumerate().skip((through - start) / 4) {
                let word = row[stripe / 2].to_array()[stripe % 2];
                let mut hits = word & HIGH;
                while hits != 0 {
                    let shift = hits.leading_zeros();
                    hits ^= 1 << (63 - shift);
                    let pos = start + 4 * i + shift as usize / 16 + 1;
                    if pos > through && pos <= last {
                        visit(pos, bias - ((word << shift) >> 48) as usize)?;
                    }
                }
            }
        }
    }
    Continue(())
}
