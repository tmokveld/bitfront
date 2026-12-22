//! Lane r at clock k computes column k-r. Only the north input
//! crosses lanes. Two schedules share the same recurrence and history.
//! Use interleaved strips on AVX2, sliding diagonals elsewhere.

use super::{Edge, Model};

#[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
mod strips;
#[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
use strips as layout;

#[cfg(not(all(target_arch = "x86_64", target_feature = "avx2")))]
mod diagonal;
#[cfg(not(all(target_arch = "x86_64", target_feature = "avx2")))]
use diagonal as layout;

pub(super) use layout::V;
pub(super) const W: usize = size_of::<V>();
pub(super) const PAD: usize = W - 1;
pub(super) type History = [i8; W];

#[derive(Clone, Copy)]
pub(super) struct Front {
    pub(super) delta: V,
    pub(super) first: V,
    pub(super) second: V,
}

// SSE2 has a native unsigned byte minimum. Flip the sign bit on the
// incoming and outgoing edges of the plane, so all intermediate offers
// can stay in unsigned order. Differences and increments are unchanged.
pub(super) const BIAS: i8 = if cfg!(all(target_arch = "x86_64", not(any(target_feature = "sse4.1", target_feature = "avx2")))) {
    i8::MIN
} else {
    0
};

#[cfg(all(target_arch = "x86_64", not(any(target_feature = "sse4.1", target_feature = "avx2"))))]
#[inline(always)]
fn min(a: V, b: V) -> V {
    use wide::{bytemuck::cast, u8x16};
    cast(cast::<V, u8x16>(a).min(cast(b)))
}

#[cfg(not(all(target_arch = "x86_64", not(any(target_feature = "sse4.1", target_feature = "avx2")))))]
#[inline(always)]
fn min(a: V, b: V) -> V { a.min(b) }

// Compute H and both outgoing cuts relative to the diagonal predecessor.
// A stored offer is the cost of taking a gap step, less its start price
// and the diagonal base. Add the start price once, after minimizing.
#[inline(always)]
pub(super) fn update<const DUAL: bool>(
    model: Model, letters: V, word: &[i8], west: Front, north: Front,
) -> (Front, Front) {
    let eq = letters.simd_eq(V::from_array(word.try_into().unwrap()));
    let pair = eq.select(V::splat(BIAS), V::splat(model.mismatch ^ BIAS));
    let mut z = min(pair, min(west.first, north.first) + V::splat(model.first.start));
    if DUAL {
        z = min(z, min(west.second, north.second) + V::splat(model.second.start));
    }

    // Drop the opening price on continuation. Rebase each outgoing
    // offer on the diagonal predecessor of the receiving cell.
    let advance = |from: Front, across: V| Front {
        delta: (z ^ V::splat(BIAS)) - across,
        first: min(z, from.first + V::splat(model.first.extend)) - across,
        second: if DUAL { min(z, from.second + V::splat(model.second.extend)) - across } else { V::ZERO },
    };
    (advance(west, north.delta), advance(north, west.delta))
}

fn letters(rows: &[u8]) -> V {
    V::from_array(std::array::from_fn(|i| rows.get(i).copied().unwrap_or(0) as i8))
}

// Slice of the padded, reversed target for these columns. No sentinel
// alphabet. Values beyond either edge cannot feed a live cell.
pub(super) fn columns(reversed: &[i8], start: usize, width: usize) -> &[i8] {
    let end = reversed.len() - start;
    &reversed[end - width - 2 * PAD..end]
}

// Each full strip takes m+PAD clocks. The final strip stops at its
// last live row. Each clock produces W residues, before packing.
pub(super) fn vectors(n: usize, m: usize) -> usize {
    n + n.div_ceil(W) * (m - 1)
}

#[inline(never)]
pub(super) fn fill<const DUAL: bool, const TRACE: bool, const PACKED: bool>(
    model: Model, q: &[u8], symbols: &[i8], top: &mut [Edge], left: &mut [Edge], trace: &mut [History],
) {
    let m = symbols.len() - 2 * PAD;
    debug_assert!(!q.is_empty() && m != 0);
    debug_assert!(top.len() >= m + PAD && left.len() == q.len());
    debug_assert!(!PACKED || (TRACE && !DUAL && model.packed()));
    debug_assert!(!TRACE || trace.len() * if PACKED { 2 } else { 1 } >= vectors(q.len(), m));
    #[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
    if PACKED {
        layout::fill::<false, true, 16>(model, q, symbols, top, left, wide::bytemuck::cast_slice_mut(trace));
    } else {
        layout::fill::<DUAL, TRACE, W>(model, q, symbols, top, left, trace);
    }
    #[cfg(not(all(target_arch = "x86_64", target_feature = "avx2")))]
    layout::fill::<DUAL, TRACE>(model, q, symbols, top, left, trace);
}
