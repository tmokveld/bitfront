//! Smith–Waterman in horizontal strips. At step k, lane i compares row i
//! with column k-i. Its left neighbor is the previous vector; shifting that
//! vector by one lane supplies the upper neighbors. Only the last row of a
//! strip survives into the next strip, including the vertical gap state
//! for affine scoring. The fixed linear kernel needs only H.

use super::{Hit, Scoring, trace};
use crate::{Error, Run, wavefront::matching_words};
use wide::{i16x32, i32x16};

#[derive(Default)]
struct Peak {
    score: i32,
    row: usize,
    col: usize,
}

// Include every cell with -below <= col - row <= above. Rounding out
// to whole strips adds valid local paths, never raises the true optimum.
#[derive(Clone, Copy)]
struct Band {
    below: usize,
    above: usize,
}

impl Band {
    // SIMD steps per strip, including the skew of the last lane.
    fn pitch(self, width: usize, cols: usize) -> usize {
        cols.min(self.below + self.above + width) + width - 1
    }

    fn blocks(self, width: usize, rows: usize, cols: usize) -> usize {
        let strips = rows.min(cols + self.below).div_ceil(width);
        strips.saturating_mul(self.pitch(width, cols))
    }
}

// Both lane widths fill one 64-byte vector. Share the retained allocation
// across widths, reading only the cells visited during traceback.
type Block = [u8; 64];
const FORWARD_BLOCKS: usize = 64 * 1024 / size_of::<Block>();
const REVERSE_BLOCKS: usize = 12 * 1024 * 1024 / size_of::<Block>();

trait Lane: Copy + From<u8> {
    const WIDTH: usize;
    const PAD: Self;
    const ZERO: Self;

    fn score(block: &Block, lane: usize) -> usize;

    fn strip<const LOCATE: bool, const REVERSE: bool, const AFFINE: bool, const RECORD: bool>(
        rows: &[u8], columns: &[Self], edge: &mut [Self], gaps: &mut [Self], lo: usize, costs: Scoring,
        history: &mut [Block],
    ) -> Peak;
}

// Use the same recurrence for both widths. The scalar members of the
// vectors hold scores, byte values (plus two distinct pads), and positions
// within the strip, never offsets along the potentially much longer input.
macro_rules! lanes {
    ($lane:ty, $vec:ty, $width:literal) => {
        impl Lane for $lane {
            const WIDTH: usize = $width;
            const PAD: Self = -1;
            // Store H + MIN. Signed saturation then implements max(0, H)
            // without a separate clamp; the positive end is never saturated.
            const ZERO: Self = Self::MIN;

            #[inline]
            fn score(block: &Block, lane: usize) -> usize {
                let raw = Self::from_ne_bytes(block.as_chunks::<{size_of::<Self>()}>().0[lane]);
                (i32::from(raw) - i32::from(Self::ZERO)) as usize
            }

            #[inline]
            fn strip<const LOCATE: bool, const REVERSE: bool, const AFFINE: bool, const RECORD: bool>(
                rows: &[u8], columns: &[Self], edge: &mut [Self], gaps: &mut [Self], lo: usize, costs: Scoring,
                history: &mut [Block],
            ) -> Peak {
                type V = $vec;
                let costs = if AFFINE { costs } else { Scoring::FIXED };
                let reward = V::splat(costs.reward as Self);
                let mismatch = V::splat(-(costs.mismatch as Self));
                let open = V::splat(costs.open as Self);
                let extend = V::splat(costs.extend as Self);
                // Neither pad can pair, even when all 256 bytes occur.
                let mut symbols = [-2; $width];
                for (i, dst) in symbols[..rows.len()].iter_mut().enumerate() {
                    *dst = Self::from(rows[if REVERSE { rows.len() - 1 - i } else { i }]);
                }
                let symbols = V::new(symbols);
                let mut corner = [Self::ZERO; $width];
                corner[0] = edge[$width - 2];
                let mut diag = V::new(corner);
                let mut left = V::splat(Self::ZERO);
                let mut horizontal = left;
                let mut vertical = left;
                let mut best = left;
                let mut ends = V::ZERO;
                debug_assert_eq!(columns.len(), edge.len());
                for (k, bytes) in columns.windows($width).rev().enumerate() {
                    // A fixed shuffle keeps the carry between SIMD registers;
                    // rotating the full array can spill every lane to the stack.
                    let shift = |v: V, top| V::new(std::array::from_fn(|i| if i == 0 { top } else { v.as_array()[i - 1] }));
                    let up = shift(left, edge[k + $width - 1]);
                    let equal = symbols.simd_eq(V::new(bytes.try_into().unwrap()));
                    let paired = diag.saturating_add(equal.select(reward, mismatch));
                    let gap = if AFFINE {
                        // Charge the opening once and extension on every byte.
                        let above = shift(vertical, gaps[k + $width - 1]);
                        let (v, h) = (up.saturating_sub(open), left.saturating_sub(open));
                        vertical = above.max(v).saturating_sub(extend);
                        horizontal = horizontal.max(h).saturating_sub(extend);
                        gaps[k] = vertical.to_array()[$width - 1];
                        vertical.max(horizontal)
                    } else {
                        left.max(up).saturating_sub(extend)
                    };
                    let h = paired.max(gap);
                    if RECORD { history[k] = h.to_ne_bytes(); }
                    if LOCATE {
                        ends = h.simd_gt(best).select(V::splat(k as Self), ends);
                    }
                    best = best.max(h);
                    // The top edge is read WIDTH-1 steps ahead of this write.
                    edge[k] = h.to_array()[$width - 1];
                    diag = up;
                    left = h;
                }
                let high = best.reduce_max();
                let score = i32::from(high) - i32::from(Self::ZERO);
                if !LOCATE || score == 0 { return Peak { score, ..Peak::default() }; }
                let row = best.to_array().iter().position(|&h| h == high).unwrap();
                Peak { score, row: row + 1, col: lo + ends.to_array()[row] as usize + 1 - row }
            }
        }
    };
}

lanes!(i16, i16x32, 32);
lanes!(i32, i32x16, 16);

#[derive(Default)]
pub(super) struct Workspace {
    compact: Vec<i16>,
    wide: Vec<i32>,
    history: Vec<Block>,
}

struct Scratch<'a, T> {
    cells: &'a mut [T],
    costs: Scoring,
}

struct Recording<'a> {
    history: &'a mut Vec<Block>,
    runs: &'a mut Vec<Run>,
    swapped: bool,
}

impl Recording<'_> {
    fn prepare(&mut self, blocks: usize) -> Result<&mut [Block], Error> {
        if self.history.len() < blocks {
            self.history.try_reserve_exact(blocks - self.history.len())?;
            self.history.resize(blocks, [0; 64]);
        }
        Ok(&mut self.history[..blocks])
    }

    fn walk<T: Lane, const REVERSE: bool>(
        &mut self, rows: &[u8], cols: &[u8], band: Band, end: &Peak, costs: Scoring,
    ) -> Result<(usize, usize), Error> {
        let pitch = band.pitch(T::WIDTH, cols.len());
        let at = |i: usize, j: usize| {
            if i == 0 || j == 0 { return 0; }
            let lane = (i - 1) % T::WIDTH;
            let r = i - 1 - lane;
            let lo = r.saturating_sub(band.below);
            // Outside this strip the recurrence saw a zero, not a score
            // from a different pitch or a previous pair.
            if j <= lo || j > r + T::WIDTH + band.above { return 0; }
            let k = r / T::WIDTH * pitch + (j - 1 - lo) + lane;
            T::score(&self.history[k], lane)
        };
        let (r, c) = (end.row, end.col);
        let (rows, cols) = if REVERSE { (&rows[rows.len() - r..], &cols[cols.len() - c..]) }
            else { (&rows[..r], &cols[..c]) };
        trace::from_scores::<REVERSE>(rows, cols, self.swapped, costs, end.score as usize, at, self.runs)
    }
}

impl<T: Lane> Scratch<'_, T> {
    fn scan<const LOCATE: bool, const REVERSE: bool, const AFFINE: bool, const RECORD: bool>(
        &mut self, rows: &[u8], cols: &[u8], band: Band, goal: usize, history: &mut [Block],
    ) -> Peak {
        let pad = T::WIDTH - 1;
        let len = cols.len() + 2 * pad;
        let (symbols, state) = self.cells[..if AFFINE { 3 * len } else { 2 * len }].split_at_mut(len);
        state.fill(T::ZERO);
        let (edge, gaps) = state.split_at_mut(len);
        symbols[..pad].fill(T::PAD);
        symbols[pad + cols.len()..].fill(T::PAD);
        for (i, dst) in symbols[pad..pad + cols.len()].iter_mut().enumerate() {
            *dst = T::from(cols[if REVERSE { i } else { cols.len() - 1 - i }]);
        }
        let mut peak = Peak::default();
        for r in (0..rows.len()).step_by(T::WIDTH) {
            let lo = r.saturating_sub(band.below);
            if lo >= cols.len() { break; }
            let end = (r + T::WIDTH).min(rows.len());
            let hi = (end + band.above).min(cols.len());
            let block = if REVERSE { &rows[rows.len() - end..rows.len() - r] } else { &rows[r..end] };
            let window = lo..hi + 2 * pad;
            let vertical = if AFFINE { &mut gaps[window.clone()] } else { &mut [][..] };
            let offset = if RECORD { r / T::WIDTH * band.pitch(T::WIDTH, cols.len()) } else { 0 };
            let hit = T::strip::<LOCATE, REVERSE, AFFINE, RECORD>(
                block, &symbols[cols.len() - hi..len - lo], &mut edge[window], vertical, lo, self.costs,
                &mut history[offset..],
            );
            if hit.score > peak.score {
                peak = Peak { row: r + hit.row, ..hit };
                if peak.score as usize == goal { break; }
            }
        }
        peak
    }

    // The forward scan chose the first optimum in row-major order. Every
    // optimum on these prefixes must end at their common corner. Thus even
    // an incomplete reverse scan certifies both starts if it reaches goal.
    fn recover<const AFFINE: bool>(
        &mut self, rows: &[u8], cols: &[u8], goal: usize, mut record: Option<Recording<'_>>,
    ) -> Result<Peak, Error> {
        let costs = self.costs;
        if AFFINE && matching_words::<true>(rows, cols) * costs.reward == goal {
            let n = goal / costs.reward;
            return Ok(Peak { score: goal as i32, row: n, col: n });
        }

        // Drifting d rows from the pinned corner costs at least open +
        // d*extend, leaving at most min(rows.len()-d, cols.len()) matches.
        let reward = costs.reward as u64;
        let extend = costs.extend as u64;
        let slack = |n: usize| (reward * n as u64).saturating_sub(goal as u64 + costs.open as u64);
        let (a, b) = (slack(rows.len()), slack(cols.len()));
        let radius = |x: u64, y: u64| (x / (reward + extend)).min(y / extend) as usize;
        let exact = Band { below: radius(a, b), above: radius(b, a) };
        let width = exact.below + exact.above;
        // Cheap paths and bands exceeding the history budget use global
        // traceback on the selected spans.
        let mut attempt = |band: Band| -> Result<Peak, Error> {
            if AFFINE && width >= 2 * T::WIDTH && let Some(rec) = record.as_mut() {
                let blocks = band.blocks(T::WIDTH, rows.len(), cols.len());
                if blocks <= REVERSE_BLOCKS {
                    let back = self.scan::<true, true, true, true>(rows, cols, band, goal, rec.prepare(blocks)?);
                    if back.score as usize == goal {
                        let start = rec.walk::<T, true>(rows, cols, band, &back, costs)?;
                        debug_assert_eq!(start, (0, 0));
                    }
                    return Ok(back);
                }
            }
            Ok(self.scan::<true, true, AFFINE, false>(rows, cols, band, goal, &mut []))
        };
        // Opposing gaps often cancel. Widen geometrically while a trial
        // is substantially narrower than the exact band. Only a trial
        // reaching the known score can emit a path.
        let mut radius = (rows.len().min(cols.len()).isqrt() / 2).max(T::WIDTH / 2);
        while AFFINE && width > 4 * radius + T::WIDTH {
            let back = attempt(Band { below: exact.below.min(radius), above: exact.above.min(radius) })?;
            if back.score as usize == goal { return Ok(back); }
            radius *= 2;
        }
        attempt(exact)
    }
}

pub(super) fn search<const LOCATE: bool>(
    q: &[u8], t: &[u8], minimum: usize,
) -> Result<Option<Hit<(i32, i32)>>, Error> {
    Workspace::default().search::<LOCATE, false>(q, t, minimum, Scoring::FIXED, None)
}

impl Workspace {
    pub(super) fn search<const LOCATE: bool, const AFFINE: bool>(
        &mut self, q: &[u8], t: &[u8], minimum: usize, costs: Scoring, runs: Option<&mut Vec<Run>>,
    ) -> Result<Option<Hit<(i32, i32)>>, Error> {
        let swapped = q.len() < t.len();
        let trace = runs.map(|runs| Recording { history: &mut self.history, runs, swapped });
        let (rows, cols) = if swapped { (t, q) } else { (q, t) };
        // The biased scores have an unsigned range, but the individual
        // increments and strip positions must fit as signed integers.
        let max_lane = costs.reward.max(costs.mismatch).max(costs.open).max(costs.extend);
        if (cols.len() + i16::WIDTH - 2).max(max_lane) <= i16::MAX as usize
            && cols.len() * costs.reward <= u16::MAX as usize
        {
            solve::<i16, LOCATE, AFFINE>(rows, cols, minimum, swapped, costs, &mut self.compact, trace)
        } else {
            solve::<i32, LOCATE, AFFINE>(rows, cols, minimum, swapped, costs, &mut self.wide, trace)
        }
    }
}

fn solve<T: Lane, const LOCATE: bool, const AFFINE: bool>(
    rows: &[u8], cols: &[u8], minimum: usize, swapped: bool, costs: Scoring, cells: &mut Vec<T>,
    mut trace: Option<Recording<'_>>,
) -> Result<Option<Hit<(i32, i32)>>, Error> {
    let (m, n) = (rows.len(), cols.len());
    let len = (if AFFINE { 3 } else { 2 }) * (n + 2 * (T::WIDTH - 1));
    if cells.len() < len {
        cells.try_reserve_exact(len - cells.len())?;
        cells.resize(len, T::ZERO);
    }
    let mut scratch = Scratch { cells, costs };
    let maximum = n * costs.reward;
    // A cheap strip around the main diagonal can prove a good lower bound
    // on related sequences. A missed alignment only widens the exact scan.
    let mut floor = minimum;
    if n >= 256 && m - n <= n / 4 && n - floor.div_ceil(costs.reward) > T::WIDTH + 16 {
        let trial = Band { below: m - n + 8, above: 8 };
        floor = floor.max(scratch.scan::<false, false, AFFINE, false>(rows, cols, trial, maximum, &mut []).score as usize);
    }
    // At (i,j) at most min(i,j)+min(m-i,n-j) bytes can be paired.
    let pairs = floor.div_ceil(costs.reward);
    let band = Band { below: m - pairs, above: n - pairs };
    // When the entire forward band fits in a small buffer, keep it and
    // walk straight back to zero, avoiding a second scan altogether.
    let mut direct = trace.as_mut().and_then(|rec| {
        let blocks = band.blocks(T::WIDTH, m, n);
        (AFFINE && blocks <= FORWARD_BLOCKS).then_some((rec, blocks))
    });
    let end = if let Some((rec, blocks)) = direct.as_mut() {
        scratch.scan::<true, false, true, true>(rows, cols, band, maximum, rec.prepare(*blocks)?)
    } else {
        scratch.scan::<LOCATE, false, AFFINE, false>(rows, cols, band, maximum, &mut [])
    };
    if (end.score as usize) < minimum { return Ok(None); }
    let mut hit = Hit { score: end.score, ..Hit::default() };
    if LOCATE && end.score > 0 {
        let (r, c) = (end.row, end.col);
        let (i, j) = if let Some((rec, _)) = direct {
            rec.walk::<T, false>(rows, cols, band, &end, costs)?
        } else {
            let back = scratch.recover::<AFFINE>(&rows[..r], &cols[..c], end.score as usize, trace)?;
            debug_assert_eq!(back.score, end.score);
            (r - back.row, c - back.col)
        };
        let orient = |i: usize, j: usize| if swapped { (j as i32, i as i32) } else { (i as i32, j as i32) };
        hit.start = orient(i, j);
        (hit.query_end, hit.target_end) = orient(r, c);
    }
    Ok(Some(hit))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::local::{check_spans, oracle::smith_waterman};

    fn check<T: Lane>(a: &[u8], b: &[u8], score: usize) {
        let (rows, cols) = if a.len() >= b.len() { (a, b) } else { (b, a) };
        for minimum in [0, score, score + 1] {
            if minimum > 2 * cols.len() { continue; }
            let want = (score >= minimum).then_some(score as i32);
            let run = solve::<T, false, false>(rows, cols, minimum, a.len() < b.len(), Scoring::FIXED, &mut vec![], None).unwrap();
            assert_eq!(run.map(|h| h.score), want);
            let located = solve::<T, true, false>(rows, cols, minimum, a.len() < b.len(), Scoring::FIXED, &mut vec![], None).unwrap();
            assert_eq!(located.as_ref().map(|h| h.score), want);
            if let Some(h) = located {
                let q = h.start.0 as usize..h.query_end as usize;
                let t = h.start.1 as usize..h.target_end as usize;
                check_spans(a, b, &q, &t, (q.len() + t.len() - score) / 3, score);
            }
        }
    }

    #[test]
    fn strip_edges_partial_lanes_and_pinned_reverse_ties() {
        let mut seed = 43u32;
        let mut byte = || {
            seed ^= seed << 13;
            seed ^= seed >> 17;
            seed ^= seed << 5;
            (seed % 5) as u8
        };
        for n in [1, 7, 15, 16, 17, 31, 32, 33, 63, 64, 65, 127, 256, 309] {
            let a: Vec<_> = (0..n).map(|_| byte()).collect();
            let mut b: Vec<_> = (0..n + 21).map(|_| byte()).collect();
            if n > 32 {
                b[19..n + 19].copy_from_slice(&a);
                b.drain(32..36);
                b[n - 7] = 255;
            }
            let score = smith_waterman(&a, &b);
            check::<i16>(&a, &b, score);
            check::<i32>(&b, &a, score);
        }
        let a: Vec<_> = (0..=255).collect();
        let b = [&[5; 31][..], &a, &[254; 15], &a].concat();
        check::<i16>(&a, &b, 512);
        check::<i16>(&[0; 65], &[255; 37], 0);
    }

    #[test]
    fn score_width_changes_without_wrapping() {
        // Tight thresholds keep these searches linear in the test length.
        for n in [16_384, 32_737, 32_738] {
            let a = vec![0; n];
            let mut b = a.clone();
            b[n / 2] = 255;
            let optimum = 2 * n - 3;
            let h = search::<true>(&a, &b, optimum).unwrap().unwrap();
            assert_eq!((h.score as usize, h.start), (optimum, (0, 0)));
            assert_eq!((h.query_end as usize, h.target_end as usize), (n, n));
            assert!(search::<false>(&a, &b, optimum + 1).unwrap().is_none());
        }
    }
}
