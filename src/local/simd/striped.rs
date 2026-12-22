//! Dense, single-piece Smith–Waterman for score-only searches. Lane i
//! holds a contiguous run of `stride` columns. Most horizontal gaps are
//! local to one lane; defer the rest until the next row consumes H.

use super::{Block, Error, Scoring, prepare_blocks};
use crate::affine::Gap;
use wide::{i8x64, i16x32, u64x8};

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
    if !fits(32, i16::MAX as usize) { return Ok(None); }
    let blocks = |width| (3 + symbols.len()) * cols.len().div_ceil(width);
    let (mut row, mut best, mut narrow) = (0, 0, 0);
    if floor < u8::MAX as usize && fits(64, i8::MAX as usize)
        && (index[255] == 0 || memchr::memchr(255, rows).is_none())
    {
        narrow = blocks(64);
        (row, best) = bytes(rows, cols, costs, &index, symbols, prepare_blocks(storage, narrow)?, None);
        if row == rows.len() { return Ok(Some(best)); }
    }
    // Keep the byte state in front while its successor is laid out.
    let (bytes, blocks) = prepare_blocks(storage, narrow + blocks(32))?.split_at_mut(narrow);
    let resume = (row > 0).then_some((&*bytes, best));
    Ok(Some(words(&rows[row..], cols, costs, &index, symbols, blocks, resume).1))
}

// Re-bias H and the open vertical gaps. Column c is in lane c / stride at
// offset c % stride, and halving the lane count changes the stride.
// Lanes past the last column start at zero; they never feed a real cell.
fn widen(bytes: &[Block], words: &mut [Block], n: usize) {
    let (from, to) = (n.div_ceil(64), n.div_ceil(32));
    let (bytes, words) = (bytes.as_chunks::<2>().0, words.as_chunks_mut::<2>().0);
    for c in 0..n {
        for (dst, src) in words[c % to].iter_mut().zip(&bytes[c % from]) {
            let score = i16::from(src[c / from] as i8) - i16::from(i8::MIN);
            dst.as_chunks_mut().0[c / to] = (i16::MIN + score).to_ne_bytes();
        }
    }
}

macro_rules! striped {
    ($name:ident, $rows:ident, $lane:ty, $vector:ty, $width:literal) => {
        /// Scan `rows`, optionally from a narrower state and its best score.
        /// Return the number of rows consumed and the best score. Rows are
        /// left over only if the next ones might saturate.
        fn $name(
            rows: &[u8], cols: &[u8], costs: Scoring, index: &[u8; 256], symbols: &[u8], blocks: &mut [Block],
            resume: Option<(&[Block], usize)>,
        ) -> (usize, usize) {
            type V = $vector;
            type T = $lane;
            let zero = V::splat(T::MIN);
            let stride = cols.len().div_ceil($width);
            // H and the vertical gap alternate in the first two planes.
            // The remaining planes are indexed by row symbol, then offset.
            let (state, profile) = blocks.split_at_mut(2 * stride);
            state.fill(zero.to_ne_bytes());
            let mut best = zero;
            if let Some((narrow, score)) = resume {
                widen(narrow, state, cols.len());
                best = V::splat((i32::from(T::MIN) + score as i32) as T);
            }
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

            // Only a match raises the maximum, by one reward per row. Words
            // hold every score. Bytes need a check after each batch, which
            // keeps its cost down for at most 16 points of their range.
            let narrow = T::BITS == 8;
            let batch = if narrow { (16 / costs.reward).max(1) } else { rows.len().max(1) };
            let mut row = 0;
            let mut incoming = zero;
            for batch in rows.chunks(batch) {
                $rows(batch, cells, profile, index, costs.gaps[0], &mut best, &mut incoming);
                row += batch.len();
                if narrow && best.simd_gt(V::splat(T::MAX - (batch.len() * costs.reward) as T)).any() {
                    // Apply the deferred gaps before handing over H.
                    let extend = V::splat(costs.gaps[0].extend as T);
                    for [h, _] in cells {
                        *h = V::from_ne_bytes(*h).max(incoming).to_ne_bytes();
                        incoming = incoming.saturating_sub(extend);
                    }
                    break;
                }
            }
            (row, (i32::from(best.reduce_max()) - i32::from(T::MIN)) as usize)
        }

        // Kept out of line. With sixteen state registers on NEON the inner
        // loop has none to spare for its surroundings. The order of its
        // statements matters too: Neoverse N2 lost at least 4% to others.
        #[inline(never)]
        fn $rows(
            rows: &[u8], cells: &mut [[Block; 2]], profile: &[Block], index: &[u8; 256], gap: Gap,
            best: &mut $vector, deferred: &mut $vector,
        ) {
            type V = $vector;
            type T = $lane;
            const BITS: u32 = T::BITS;
            let zero = V::splat(T::MIN);
            let stride = cells.len();
            let first = V::splat((gap.open + gap.extend) as T);
            let extend = V::splat(gap.extend as T);
            let span = V::splat((stride * gap.extend) as T);
            let tail = V::splat(((stride - 1) * gap.extend) as T);
            let shift = |v: V| if cfg!(target_arch = "x86_64") && BITS == 8 {
                // Rotating 64 single bytes goes through the stack. Carry
                // between 64-bit words instead. Permute before shifting, or
                // the last word can take a detour through a scalar register.
                let words = u64x8::from_ne_bytes(v.to_ne_bytes());
                let below = u64x8::from_array(std::array::from_fn(|i| if i == 0 { 1 << 63 } else { words.as_array()[i - 1] }));
                V::from_ne_bytes((words << BITS | below >> (64 - BITS)).to_ne_bytes())
            } else {
                V::from_array(std::array::from_fn(|i| if i == 0 { T::MIN } else { v.as_array()[i - 1] }))
            };
            let (mut top, mut incoming) = (*best, *deferred);
            for &b in rows {
                let start = index[b as usize] as usize * stride;
                let last = V::from_ne_bytes(cells[stride - 1][0]);
                let mut diagonal = shift(last.max(incoming.saturating_sub(tail)));
                let mut horizontal = zero;
                for ([h, e], &sub) in cells.iter_mut().zip(&profile[start..start + stride]) {
                    let paired = diagonal.saturating_add(V::from_ne_bytes(sub));
                    let (above, vertical) = (V::from_ne_bytes(*h), V::from_ne_bytes(*e));
                    let open = paired.saturating_sub(first);
                    *h = paired.max(vertical).max(horizontal).to_ne_bytes();
                    *e = vertical.saturating_sub(extend).max(open).to_ne_bytes();
                    horizontal = horizontal.saturating_sub(extend).max(open);
                    top = top.max(paired);
                    diagonal = above.max(incoming);
                    incoming = incoming.saturating_sub(extend);
                }
                // Each shift crosses one lane boundary. A gap that survives
                // another full lane pays `span`. Stop at the fixed point.
                incoming = shift(horizontal);
                for _ in 1..$width - 1 {
                    let cross = shift(incoming.saturating_sub(span));
                    if !cross.simd_gt(incoming).any() { break; }
                    incoming = incoming.max(cross);
                }
            }
            (*best, *deferred) = (top, incoming);
        }
    };
}

striped!(bytes, byte_rows, i8, i8x64, 64);
striped!(words, word_rows, i16, i16x32, 32);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::local::oracle::affine_score;

    fn scoring([reward, mismatch, open, extend]: [usize; 4]) -> Scoring {
        Scoring { reward, mismatch, gaps: [Gap { open, extend }; 2] }
    }

    // Call the kernel itself, so a change of dispatch cannot bypass it.
    fn check(rows: &[u8], cols: &[u8], costs: [usize; 4], storage: &mut Vec<Block>) -> usize {
        let want = affine_score::<false>(rows, cols, costs) as usize;
        for floor in [0, 255] {
            let got = score(rows, cols, scoring(costs), floor, storage).unwrap();
            assert_eq!(got, Some(want), "{}x{} {costs:?} floor {floor}", rows.len(), cols.len());
        }
        want
    }

    fn stream(mut seed: u32) -> impl FnMut(usize) -> usize {
        move |n| {
            seed ^= seed << 13;
            seed ^= seed >> 17;
            seed ^= seed << 5;
            seed as usize % n
        }
    }

    #[test]
    fn random_pairs_match_scalar_across_strides_and_prices() {
        let mut next = stream(0x51_7cc1);
        let mut storage = vec![];
        let (mut bytes, mut words) = (0, 0);
        for n in [1, 2, 31, 32, 33, 63, 64, 65, 127, 128, 129, 191, 257, 320, 449] {
            for costs in [[2, 6, 5, 3], [1, 4, 6, 2], [5, 4, 0, 2], [3, 2, 2, 1], [1, 1, 0, 1], [40, 60, 11, 30]] {
                let alphabet = 2 + next(7);
                let cols: Vec<_> = (0..n).map(|_| next(alphabet) as u8).collect();
                // Edit a copy at a random rate and pad it, so that optima
                // start anywhere, cross lanes and need either width.
                let rate = 3 + next(40);
                let mut rows: Vec<_> = (0..next(90)).map(|_| next(alphabet) as u8).collect();
                for &b in &cols {
                    match next(rate) {
                        0 => {}
                        1 => rows.extend([b, next(alphabet) as u8]),
                        2 => rows.push(next(alphabet) as u8),
                        _ => rows.push(b),
                    }
                }
                if check(&rows, &cols, costs, &mut storage) > 255 { words += 1 } else { bytes += 1 }
            }
        }
        assert!(bytes > 20 && words > 20, "{bytes} byte and {words} word scores");
    }

    #[test]
    fn promotion_keeps_every_open_gap_at_every_row() {
        // Two matching runs around one gap, in both directions. The first
        // uses up the byte range. Shift it through a whole batch of rows, so
        // that one handover lands on its last row, where the optimum's only
        // open gap has just started.
        let mut storage = vec![];
        for costs in [[2, 2, 6, 1], [3, 2, 0, 1], [7, 4, 9, 2]] {
            for run in [15, 255 / costs[0]] {
                for (gap, lead) in (0..16).map(|i| ([1, 65][i % 2], i / 2)) {
                    let a: Vec<_> = (0..run).map(|i| 1 + (i * i % 3) as u8).collect();
                    let b: Vec<_> = (0..50).map(|i| 1 + (i * 5 % 7 % 3) as u8).collect();
                    let long = [&vec![0; lead][..], &a, &vec![4; gap], &b, &[0; 5]].concat();
                    let short = [&vec![5; lead][..], &a, &b, &[5; 31]].concat();
                    check(&long, &short, costs, &mut storage);
                    check(&short, &long, costs, &mut storage);
                }
            }
        }
    }

    #[test]
    fn scores_around_the_byte_ceiling_are_exact() {
        let mut storage = vec![];
        for reward in [1, 2, 3, 5, 17, 127] {
            let last: usize = 255 / reward;
            for run in last.saturating_sub(2)..=last + 2 {
                for after in [0, 40] {
                    // End with the final row of the run or keep scanning.
                    let cols = [&[1; 3][..], &vec![0; run], &[1; 66]].concat();
                    let rows = [&[2; 11][..], &vec![0; run], &vec![2; after]].concat();
                    assert_eq!(check(&rows, &cols, [reward, 9, 5, 5], &mut storage), run * reward);
                }
            }
        }
    }

    #[test]
    fn cheap_gaps_cross_all_lanes() {
        // One lane holds few columns and extending costs almost nothing, so
        // a strong prefix carries its gap across the whole row.
        let mut storage = vec![];
        for n in [65, 256, 300] {
            for head in [30, 60, 120] {
                let mut cols = vec![3; n];
                let mut rows = vec![4; 160];
                let head = head.min(n / 2);
                for i in 0..head { (cols[i], rows[i]) = ((i % 3) as u8, (i % 3) as u8); }
                for i in 0..20 {
                    cols[n - 20 + i] = (i % 2) as u8;
                    rows[head + i] = (i % 2) as u8;
                }
                for reward in [2, 9, 20] { check(&rows, &cols, [reward, 2, 1, 1], &mut storage); }
            }
        }
    }

    #[test]
    fn unsupported_inputs_are_declined_and_padding_never_matches() {
        let mut storage = vec![];
        let mut run = |rows: &[u8], cols: &[u8], costs| score(rows, cols, scoring(costs), 0, &mut storage).unwrap();
        let eight: Vec<_> = (0..70).map(|i| i % 8).collect();
        let nine: Vec<_> = (0..70).map(|i| i % 9).collect();
        assert_eq!(run(&nine, &eight, [1, 9, 9, 5]), Some(8));
        assert_eq!(run(&eight, &nine, [1, 9, 9, 5]), None);
        // Paired-only openings need mismatch <= 2 * extend.
        assert_eq!(run(&eight, &eight, [1, 10, 9, 5]), Some(70));
        assert_eq!(run(&eight, &eight, [1, 11, 9, 5]), None);
        // A lane of 3 columns must fit in one signed word.
        assert_eq!(run(&eight, &eight, [1, 9, 9, 10_922]), Some(70));
        assert_eq!(run(&eight, &eight, [1, 9, 9, 10_923]), None);
        // Columns 65 to 127 are padding, stored as the byte 255.
        let cols = [&[7; 64][..], &[255]].concat();
        assert_eq!(run(&[255; 90], &cols, [2, 6, 5, 3]), Some(2));
    }
}
