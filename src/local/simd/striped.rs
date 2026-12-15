//! Dense, single-piece Smith–Waterman for score-only searches. Lane i
//! holds a contiguous run of `stride` columns. Most horizontal gaps are
//! local to one lane; defer the rest until the next row consumes H.

use super::{Block, Error, Scoring, prepare_blocks};
use wide::{i8x64, i16x32};

pub(super) fn score(
    rows: &[u8], cols: &[u8], costs: Scoring, floor: usize, storage: &mut Vec<Block>,
) -> Result<Option<usize>, Error> {
    let gap = costs.gaps[0];
    // Opening gaps only from paired cells is exact if replacing the two
    // adjacent ends of opposing gaps by a mismatch cannot cost more.
    if costs.mismatch > 2 * gap.extend { return Ok(None); }

    // Keep the substitution profile small. Index zero is the all-mismatch
    // vector for any row symbol absent from the shorter input.
    let mut index = [0u8; 256];
    let mut symbols = [0u8; 8];
    let mut used = 0;
    for &b in cols {
        if index[b as usize] == 0 {
            if used == symbols.len() { return Ok(None); }
            symbols[used] = b;
            used += 1;
            index[b as usize] = used as u8;
        }
    }
    let symbols = &symbols[..used];
    // Signed saturation implements the local zero floor. All increments,
    // including a whole lane of gap extensions, must fit before narrowing.
    let largest = costs.reward.max(costs.mismatch).max(gap.open + gap.extend);
    let fits = |width, limit| largest.max(cols.len().div_ceil(width) * gap.extend) <= limit;
    if floor < u8::MAX as usize && fits(64, i8::MAX as usize)
        && (index[255] == 0 || memchr::memchr(255, rows).is_none())
    {
        let best = bytes(rows, cols, costs, &index, symbols, storage)?;
        // A saturated maximum is ambiguous. Recompute in words, never
        // propagate a clamped score to a caller or a threshold decision.
        if best < u8::MAX as usize { return Ok(Some(best)); }
    }
    if !fits(32, i16::MAX as usize) { return Ok(None); }
    words(rows, cols, costs, &index, symbols, storage).map(Some)
}

macro_rules! striped {
    ($name:ident, $lane:ty, $vector:ty, $width:literal) => {
        fn $name(
            rows: &[u8], cols: &[u8], costs: Scoring, index: &[u8; 256], symbols: &[u8], storage: &mut Vec<Block>,
        ) -> Result<usize, Error> {
            type V = $vector;
            type T = $lane;
            let zero = V::splat(T::MIN);
            let stride = cols.len().div_ceil($width);
            // H and the vertical gap alternate in the first two planes.
            // The remaining planes are indexed by row symbol, then offset.
            let blocks = prepare_blocks(storage, (3 + symbols.len()) * stride)?;
            let (state, profile) = blocks.split_at_mut(2 * stride);
            state.fill(zero.to_ne_bytes());
            let cells = state.as_chunks_mut::<2>().0;
            let reward = V::splat(costs.reward as T);
            let mismatch = V::splat(-(costs.mismatch as T));
            profile[..stride].fill(mismatch.to_ne_bytes());
            for j in 0..stride {
                let column = V::from_array(std::array::from_fn(|i| cols.get(i * stride + j).map_or(-1, |&x| x as T)));
                for (i, &b) in symbols.iter().enumerate() {
                    let equal = column.simd_eq(V::splat(b as T));
                    profile[(i + 1) * stride + j] = equal.select(reward, mismatch).to_ne_bytes();
                }
            }

            let gap = costs.gaps[0];
            let first = V::splat((gap.open + gap.extend) as T);
            let extend = V::splat(gap.extend as T);
            let span = V::splat((stride * gap.extend) as T);
            let tail = V::splat(((stride - 1) * gap.extend) as T);
            let shift = |v: V| V::from_array(std::array::from_fn(|i| if i == 0 { T::MIN } else { v.as_array()[i - 1] }));
            let (mut best, mut corner, mut incoming) = (zero, zero, zero);
            for &b in rows {
                let start = index[b as usize] as usize * stride;
                let mut diagonal = corner;
                let mut horizontal = zero;
                for ([h, e], &sub) in cells.iter_mut().zip(&profile[start..start + stride]) {
                    let paired = diagonal.saturating_add(V::from_ne_bytes(sub));
                    best = best.max(paired); // Only a match can raise the maximum.
                    diagonal = V::from_ne_bytes(*h).max(incoming);
                    incoming = incoming.saturating_sub(extend);
                    let vertical = V::from_ne_bytes(*e);
                    *h = paired.max(vertical).max(horizontal).to_ne_bytes();
                    let open = paired.saturating_sub(first);
                    *e = vertical.saturating_sub(extend).max(open).to_ne_bytes();
                    horizontal = horizontal.saturating_sub(extend).max(open);
                }
                // Each shift crosses one lane boundary. A gap that survives
                // another full lane pays `span`. Stop at the fixed point.
                incoming = shift(horizontal);
                for _ in 1..$width - 1 {
                    let cross = shift(incoming.saturating_sub(span));
                    if !cross.simd_gt(incoming).any() { break; }
                    incoming = incoming.max(cross);
                }
                let last = V::from_ne_bytes(cells[stride - 1][0]);
                corner = shift(last.max(incoming.saturating_sub(tail)));
            }
            Ok((i32::from(best.reduce_max()) - i32::from(T::MIN)) as usize)
        }
    };
}

striped!(bytes, i8, i8x64, 64);
striped!(words, i16, i16x32, 32);
