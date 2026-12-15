//! Smith–Waterman in horizontal strips. At step k, lane i compares row i
//! with column k-i. Its left neighbor is the previous vector; shifting that
//! vector by one lane supplies the upper neighbors. Only the last row of a
//! strip survives into the next strip, including one vertical gap state
//! per affine piece. N=0 specializes the fixed linear kernel to H alone.

use super::{Hit, Scoring, trace};
use crate::{Error, Run, wavefront::matching_words};
use wide::{i8x32, i16x32, i32x16};

#[cfg(any(
    all(target_arch = "aarch64", target_feature = "neon"),
    all(target_arch = "x86_64", target_feature = "avx512bw"),
))]
mod striped;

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
    // Include the skew of the last lane. Two byte vectors share a
    // history block; round up at each strip so it starts on a block.
    fn pitch<T: Lane>(self, cols: usize) -> usize {
        let steps = cols.min(self.below + self.above + T::WIDTH) + T::WIDTH - 1;
        steps.div_ceil(size_of::<Block>() / T::BYTES)
    }

    fn blocks<T: Lane>(self, rows: usize, cols: usize) -> usize {
        let strips = rows.min(cols + self.below).div_ceil(T::WIDTH);
        strips.saturating_mul(self.pitch::<T>(cols))
    }
}

// Traceback and striped scoring reuse the same 64-byte blocks.
type Block = [u8; 64];
const FORWARD_BLOCKS: usize = 64 * 1024 / size_of::<Block>();
const REVERSE_BLOCKS: usize = 12 * 1024 * 1024 / size_of::<Block>();

trait Lane: Copy + Into<i32> {
    const WIDTH: usize;
    const BYTES: usize = Self::WIDTH * size_of::<Self>();
    const PAD: Self;
    const ZERO: Self;

    fn symbol(byte: u8) -> Self;
    fn widen(score: i8) -> Self;
    fn value(self) -> usize { (self.into() - Self::ZERO.into()) as usize }
    fn score(strip: &[Block], cell: usize) -> usize;

    fn strip<const LOCATE: bool, const REVERSE: bool, const N: usize, const RECORD: bool>(
        rows: &[u8], columns: &[Self], edge: &mut [Self], gaps: [&mut [Self]; N], lo: usize, costs: Scoring,
        history: &mut [Block],
    ) -> Peak;
}

// The strip index fits in one signed lane, or two bytes in the narrow
// trial. No lane has to hold an offset along the longer input.
macro_rules! lanes {
    ($lane:ty, $vec:ty, $width:literal) => {
        impl Lane for $lane {
            const WIDTH: usize = $width;
            const PAD: Self = -1;
            // Store H + MIN. Signed saturation then implements max(0, H)
            // without a separate clamp. Promote before the next strip
            // could saturate at the positive end.
            const ZERO: Self = Self::MIN;
            fn symbol(byte: u8) -> Self { byte as Self }
            fn widen(score: i8) -> Self { (i32::from(Self::ZERO) + score.value() as i32) as Self }

            #[inline]
            fn score(strip: &[Block], cell: usize) -> usize {
                let raw = Self::from_ne_bytes(strip.as_flattened().as_chunks::<{size_of::<Self>()}>().0[cell]);
                raw.value()
            }

            #[inline]
            fn strip<const LOCATE: bool, const REVERSE: bool, const N: usize, const RECORD: bool>(
                rows: &[u8], columns: &[Self], edge: &mut [Self], gaps: [&mut [Self]; N], lo: usize, costs: Scoring,
                history: &mut [Block],
            ) -> Peak {
                type V = $vec;
                let costs = if N == 0 { Scoring::FIXED } else { costs };
                let reward = V::splat(costs.reward as Self);
                let mismatch = V::splat(-(costs.mismatch as Self));
                let open = V::splat(costs.gaps[0].open as Self);
                let extend = V::splat(costs.gaps[0].extend as Self);
                // For bytes the caller first excludes pad collisions.
                let mut symbols = [-2; $width];
                for (i, dst) in symbols[..rows.len()].iter_mut().enumerate() {
                    *dst = Self::symbol(rows[if REVERSE { rows.len() - 1 - i } else { i }]);
                }
                let symbols = V::from_array(symbols);
                let mut corner = [Self::ZERO; $width];
                corner[0] = edge[$width - 2];
                let mut diag = V::from_array(corner);
                let mut left = V::splat(Self::ZERO);
                let (mut horizontal, mut vertical) = (left, left);
                let (mut long_h, mut long_v) = (left, left);
                let mut best = left;
                let mut ends = V::ZERO;
                let mut high_bytes = V::ZERO;
                debug_assert_eq!(columns.len(), edge.len());
                for (k, bytes) in columns.windows($width).rev().enumerate() {
                    // A fixed shuffle keeps the carry between SIMD registers;
                    // rotating the full array can spill every lane to the stack.
                    let shift = |v: V, top| V::from_array(std::array::from_fn(|i| if i == 0 { top } else { v.as_array()[i - 1] }));
                    let up = shift(left, edge[k + $width - 1]);
                    let equal = symbols.simd_eq(V::from_array(bytes.try_into().unwrap()));
                    let paired = diag.saturating_add(equal.select(reward, mismatch));
                    let gap = if N == 0 {
                        left.max(up).saturating_sub(extend)
                    } else {
                        // Pass the states by value so the fixed shifts stay
                        // in registers. Each pair extends only itself. A
                        // reopen from H cannot underprice a whole gap:
                        // the lowest slope used paid its opening at least once.
                        let update = |v: V, h: V, carry: &mut [Self], open: V, extend: V| {
                            let above = shift(v, carry[k + $width - 1]);
                            let v = above.max(up.saturating_sub(open)).saturating_sub(extend);
                            let h = h.max(left.saturating_sub(open)).saturating_sub(extend);
                            carry[k] = v.to_array()[$width - 1];
                            (v, h)
                        };
                        (vertical, horizontal) = update(vertical, horizontal, gaps[0], open, extend);
                        let short = vertical.max(horizontal);
                        if N == 1 { short } else {
                            let g = costs.gaps[1];
                            (long_v, long_h) = update(long_v, long_h, gaps[1],
                                V::splat(g.open as Self), V::splat(g.extend as Self));
                            short.max(long_v.max(long_h))
                        }
                    };
                    let h = paired.max(gap);
                    if RECORD {
                        history.as_flattened_mut().as_chunks_mut::<{size_of::<V>()}>().0[k] = h.to_ne_bytes();
                    }
                    if LOCATE {
                        let improved = h.simd_gt(best);
                        ends = improved.select(V::splat(k as Self), ends);
                        if size_of::<Self>() == 1 {
                            high_bytes = improved.select(V::splat((k >> 8) as Self), high_bytes);
                        }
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
                let k = if size_of::<Self>() == 1 {
                    usize::from(ends.to_array()[row] as u8) + 256 * usize::from(high_bytes.to_array()[row] as u8)
                } else { ends.to_array()[row] as usize };
                Peak { score, row: row + 1, col: lo + k + 1 - row }
            }
        }
    };
}

lanes!(i8, i8x32, 32);
lanes!(i16, i16x32, 32);
lanes!(i32, i32x16, 16);

#[derive(Default)]
pub(super) struct Workspace {
    bytes: Vec<i8>,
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

fn prepare_blocks(storage: &mut Vec<Block>, blocks: usize) -> Result<&mut [Block], Error> {
    if storage.len() < blocks {
        storage.try_reserve_exact(blocks - storage.len())?;
        storage.resize(blocks, [0; size_of::<Block>()]);
    }
    Ok(&mut storage[..blocks])
}

impl Recording<'_> {
    fn walk<T: Lane, const REVERSE: bool>(
        &mut self, rows: &[u8], cols: &[u8], band: Band, end: &Peak, costs: Scoring,
    ) -> Result<(usize, usize), Error> {
        let pitch = band.pitch::<T>(cols.len());
        let at = |i: usize, j: usize| {
            if i == 0 || j == 0 { return 0; }
            let lane = (i - 1) % T::WIDTH;
            let r = i - 1 - lane;
            let lo = r.saturating_sub(band.below);
            // The skewed strip includes partial vectors on both sides.
            // A trial may reach the goal inside one of those vectors.
            let hi = ((r + T::WIDTH).min(rows.len()) + band.above).min(cols.len());
            let step = j - 1 + lane;
            if step < lo || step >= hi + T::WIDTH - 1 { return 0; }
            let offset = r / T::WIDTH * pitch;
            T::score(&self.history[offset..], (step - lo) * T::WIDTH + lane)
        };
        let (r, c) = (end.row, end.col);
        let (rows, cols) = if REVERSE { (&rows[rows.len() - r..], &cols[cols.len() - c..]) }
            else { (&rows[..r], &cols[..c]) };
        trace::from_scores::<REVERSE>(rows, cols, self.swapped, costs, end.score as usize, at, self.runs)
    }
}

// The only state crossing a strip boundary besides the bottom edge
// and vertical gap scores. Preserve it when changing score widths.
#[derive(Default)]
struct Frontier {
    row: usize,
    peak: Peak,
    first: usize,
    last: usize,
}

impl<T: Lane> Scratch<'_, T> {
    fn scan<const LOCATE: bool, const REVERSE: bool, const N: usize, const RECORD: bool>(
        &mut self, rows: &[u8], cols: &[u8], band: Band, goal: usize, floor: usize, history: &mut [Block],
    ) -> Peak {
        self.advance::<LOCATE, REVERSE, N, RECORD>(rows, cols, band, (floor, goal), history, Frontier::default()).peak
    }

    fn advance<const LOCATE: bool, const REVERSE: bool, const N: usize, const RECORD: bool>(
        &mut self, rows: &[u8], cols: &[u8], band: Band, (floor, goal): (usize, usize),
        history: &mut [Block], front: Frontier,
    ) -> Frontier {
        let Frontier { row, mut peak, mut first, mut last } = front;
        let pad = T::WIDTH - 1;
        let len = cols.len() + 2 * pad;
        let (symbols, state) = self.cells[..(2 + N) * len].split_at_mut(len);
        if row == 0 { state.fill(T::ZERO); }
        let (edge, gaps) = state.split_at_mut(len);
        symbols[..pad].fill(T::PAD);
        symbols[pad + cols.len()..].fill(T::PAD);
        for (i, dst) in symbols[pad..pad + cols.len()].iter_mut().enumerate() {
            *dst = T::symbol(cols[if REVERSE { i } else { cols.len() - 1 - i }]);
        }
        let mut boundary = peak.score as usize;
        for r in (row..rows.len()).step_by(T::WIDTH) {
            let end = (r + T::WIDTH).min(rows.len());
            let mut lo = r.saturating_sub(band.below);
            let mut hi = (end + band.above).min(cols.len());
            if !REVERSE && !RECORD && r > 0 {
                // Every continuation crosses the previous strip's bottom.
                // Even matching all remaining rows cannot make up a larger
                // deficit. The first feasible column moves only to the
                // right; across the whole scan this inspects O(cols) cells.
                let reward = self.costs.reward;
                // Ties cannot displace the earliest endpoint. Even with
                // no caller cutoff, a hit can rule out a long trailing clip.
                let want = floor.max(peak.score as usize + 1);
                let need = want.saturating_sub((rows.len() - r).saturating_mul(reward));
                if need > 0 {
                    first = first.max(lo).max(1);
                    while first <= last && edge[first + pad - 1].value() < need { first += 1; }
                    if first > last { break; }
                    lo = lo.max(first - 1);
                }
                // No continuing prefix scores more than the previous
                // strip's maximum. A new local start has prefix score 0.
                // At least this many pairs must fit, including this strip.
                let pairs = want.saturating_sub(boundary).div_ceil(reward);
                hi = hi.min(cols.len() - pairs + end - r);
                if hi < last {
                    // The right boundary can retreat and advance again.
                    // Don't let old carries bridge a pruned strip.
                    let stale = hi + pad..last + pad;
                    edge[stale.clone()].fill(T::ZERO);
                    for plane in gaps.chunks_exact_mut(len) { plane[stale.clone()].fill(T::ZERO); }
                }
            }
            if lo >= hi { break; }
            last = hi;
            let block = if REVERSE { &rows[rows.len() - end..rows.len() - r] } else { &rows[r..end] };
            let window = lo..hi + 2 * pad;
            let mut planes = gaps.chunks_exact_mut(len);
            let vertical = std::array::from_fn(|_| &mut planes.next().unwrap()[window.clone()]);
            let offset = if RECORD { r / T::WIDTH * band.pitch::<T>(cols.len()) } else { 0 };
            let hit = T::strip::<LOCATE, REVERSE, N, RECORD>(
                block, &symbols[cols.len() - hi..len - lo], &mut edge[window], vertical, lo, self.costs,
                &mut history[offset..],
            );
            boundary = hit.score as usize;
            if hit.score > peak.score {
                peak = Peak { row: r + hit.row, ..hit };
                if peak.score as usize >= goal { return Frontier { row: end, peak, first, last }; }
            }
        }
        Frontier { row: rows.len(), peak, first, last }
    }

    // The forward scan chose the first optimum in row-major order. Every
    // optimum on these prefixes must end at their common corner. Thus even
    // an incomplete reverse scan certifies both starts if it reaches goal.
    fn recover<const N: usize>(
        &mut self, rows: &[u8], cols: &[u8], goal: usize, mut record: Option<Recording<'_>>,
    ) -> Result<Peak, Error> {
        let costs = self.costs;
        // Drifting d rows from the pinned corner costs at least open +
        // d*extend, leaving at most min(rows.len()-d, cols.len()) matches.
        let reward = costs.reward as u64;
        // Charge all drift at the smallest extension used by the path:
        // that piece opened at least once. Thus at least one whole-gap
        // price fits, and the union of the two cones is admissible.
        let mut exact = Band { below: 0, above: 0 };
        for g in &costs.gaps[..N.max(1)] {
            let extend = g.extend as u64;
            let slack = |n: usize| (reward * n as u64).saturating_sub(goal as u64 + g.open as u64);
            let (a, b) = (slack(rows.len()), slack(cols.len()));
            let radius = |x: u64, y: u64| (x / (reward + extend)).min(y / extend) as usize;
            exact.below = exact.below.max(radius(a, b));
            exact.above = exact.above.max(radius(b, a));
        }
        let width = exact.below + exact.above;
        // Cheap paths and bands exceeding the history budget use global
        // traceback on the selected spans.
        let mut attempt = |band: Band| -> Result<Peak, Error> {
            // Unit-edit traceback is particularly cheap on sparse paths.
            // Keep reverse scores only for a large similarity deficit.
            if width >= 2 * T::WIDTH && (N != 0 || width >= rows.len().min(cols.len()) / 3)
                && let Some(rec) = record.as_mut()
            {
                let blocks = band.blocks::<T>(rows.len(), cols.len());
                if blocks <= REVERSE_BLOCKS {
                    let history = prepare_blocks(rec.history, blocks)?;
                    let back = self.scan::<true, true, N, true>(rows, cols, band, goal, 0, history);
                    if back.score as usize == goal {
                        let start = rec.walk::<T, true>(rows, cols, band, &back, costs)?;
                        debug_assert_eq!(start, (0, 0));
                    }
                    return Ok(back);
                }
            }
            Ok(self.scan::<true, true, N, false>(rows, cols, band, goal, 0, &mut []))
        };
        // Opposing gaps often cancel. Widen geometrically while a trial
        // is substantially narrower than the exact band. Only a trial
        // reaching the known score can emit a path.
        let mut radius = (rows.len().min(cols.len()).isqrt() / 3).max(T::WIDTH / 2);
        // A moderate imbalance can come from one net gap. Include the
        // opposite corner in the first trial in that case; never pin it.
        let drift = rows.len().abs_diff(cols.len());
        let drift = if drift >= radius && drift <= rows.len().min(cols.len()) / 4 { drift } else { 0 };
        while width > 4 * radius + T::WIDTH {
            let band = Band {
                below: exact.below.min(radius + if rows.len() > cols.len() { drift } else { 0 }),
                above: exact.above.min(radius + if rows.len() < cols.len() { drift } else { 0 }),
            };
            let back = attempt(band)?;
            if back.score as usize == goal { return Ok(back); }
            radius *= 2;
        }
        attempt(exact)
    }
}

pub(super) fn search<const LOCATE: bool>(
    q: &[u8], t: &[u8], minimum: usize,
) -> Result<Option<Hit<(i32, i32)>>, Error> {
    Workspace::default().search::<LOCATE, 0>(q, t, minimum, Scoring::FIXED, None)
}

// Byte lanes use -1 to pad columns and -2 to pad partial row vectors.
// Neither may occur as a literal on the opposite side, even in reverse.
fn byte_symbols(q: &[u8], t: &[u8]) -> bool {
    let (rows, cols) = if q.len() < t.len() { (t, q) } else { (q, t) };
    memchr::memchr(255, rows).is_none() && memchr::memchr(254, cols).is_none()
}

impl Workspace {
    pub(super) fn search<const LOCATE: bool, const N: usize>(
        &mut self, q: &[u8], t: &[u8], minimum: usize, costs: Scoring, runs: Option<&mut Vec<Run>>,
    ) -> Result<Option<Hit<(i32, i32)>>, Error> {
        let n = q.len().min(t.len());
        // The biased scores have an unsigned range, but the individual
        // increments and strip positions must fit as signed integers.
        let max_lane = costs.gaps[..N].iter().fold(costs.reward.max(costs.mismatch), |m, g| m.max(g.open).max(g.extend));
        let maximum = n * costs.reward;
        if (n + i16::WIDTH - 2).max(max_lane) <= i16::MAX as usize && maximum <= u16::MAX as usize {
            let narrow = max_lane <= i8::MAX as usize;
            // SSE2 has signed word max but no signed byte max. For the
            // fixed linear kernel the extra byte operations cost more
            // than the narrower storage saves.
            let prefer_bytes = N != 0 || !cfg!(all(target_arch = "x86_64", not(target_feature = "sse4.1")));
            if prefer_bytes && narrow && maximum <= u8::MAX as usize && byte_symbols(q, t) {
                return solve::<i8, LOCATE, N>(q, t, minimum, costs, &mut self.bytes, None, &mut self.history, runs);
            }
            let bytes = (narrow && maximum > u8::MAX as usize).then_some(&mut self.bytes);
            solve::<i16, LOCATE, N>(q, t, minimum, costs, &mut self.compact, bytes, &mut self.history, runs)
        } else {
            solve::<i32, LOCATE, N>(q, t, minimum, costs, &mut self.wide, None, &mut self.history, runs)
        }
    }
}

fn prepare<T: Lane, const N: usize>(cells: &mut Vec<T>, n: usize, costs: Scoring) -> Result<Scratch<'_, T>, Error> {
    // The shorter input fits in i32, but four padded planes can exceed
    // usize on 32-bit targets before Vec gets to check their byte size.
    let len = (n + 2 * (T::WIDTH - 1)).checked_mul(2 + N).ok_or(Error::InputTooLong)?;
    if cells.len() < len {
        cells.try_reserve_exact(len - cells.len())?;
        cells.resize(len, T::ZERO);
    }
    Ok(Scratch { cells, costs })
}

// Pick a window for a lower bound, never the region of the exact search.
// An off-center hit may have no overlap with the main diagonal. Try a few
// short words from the shorter input; even a spurious hit yields a valid
// trial, and an absent seed says nothing about the optimum.
fn trial_rows<'a>(rows: &'a [u8], cols: &[u8]) -> Option<(usize, &'a [u8])> {
    let n = cols.len();
    if n < 128 { return None; }
    let drift = rows.len() - n;
    let full = (n >= 256 && drift <= n / 4).then_some((0, rows));
    if drift < 64 { return full; }
    const WORD: usize = 12;
    for k in [n / 2, n / 4, 3 * (n / 4)] {
        if let Some(i) = memchr::memmem::find(&rows[k..k + drift + WORD], &cols[k..k + WORD]) {
            // A seed near either corner can indicate one big internal
            // gap, not clipping. Keep both corners when that is cheap.
            if full.is_some() && i.min(drift - i) < 32 { return full; }
            return Some((i, &rows[i..i + n]));
        }
    }
    full
}

fn solve<T: Lane, const LOCATE: bool, const N: usize>(
    q: &[u8], t: &[u8], minimum: usize, costs: Scoring, cells: &mut Vec<T>,
    bytes: Option<&mut Vec<i8>>, history: &mut Vec<Block>, runs: Option<&mut Vec<Run>>,
) -> Result<Option<Hit<(i32, i32)>>, Error> {
    let swapped = q.len() < t.len();
    let (rows, cols) = if swapped { (t, q) } else { (q, t) };
    let (m, n) = (rows.len(), cols.len());
    let orient = |i: usize, j: usize| if swapped { (j as i32, i as i32) } else { (i as i32, j as i32) };
    let maximum = n * costs.reward;
    // A cheap strip around the main diagonal can prove a good lower bound
    // on related sequences. A missed alignment only widens the exact scan.
    let mut floor = minimum;
    let trial = if n - floor.div_ceil(costs.reward) > T::WIDTH + 16 { trial_rows(rows, cols) } else { None };
    if let Some((offset, rows)) = trial {
        let exact = |i| {
            let (query_end, target_end) = orient(i + n, n);
            Hit { score: maximum as i32, start: orient(i, 0), query_end, target_end }
        };
        // A seed is not a certificate, but equality of its entire window
        // proves both the maximum score and the placement without any DP.
        if m != n && rows == cols { return Ok(Some(exact(offset))); }
        let mut scratch = prepare::<T, N>(cells, n, costs)?;
        let trial = Band { below: rows.len() - n + 8, above: 8 };
        // Restricting a trial to the short piece still witnesses a valid
        // lower bound and avoids the second pair of gap states.
        let hit = if N == 2 {
            scratch.scan::<false, false, 1, false>(rows, cols, trial, maximum, 0, &mut [])
        } else {
            scratch.scan::<false, false, N, false>(rows, cols, trial, maximum, 0, &mut [])
        };
        // A trial over all rows can also reach the ceiling. Only an
        // exact substring scores that much, so recover its offset in
        // linear time if needed, without another DP scan.
        if hit.score as usize == maximum {
            if !LOCATE { return Ok(Some(Hit { score: hit.score, ..Hit::default() })); }
            let i = memchr::memmem::find(rows, cols).expect("the maximum certifies containment");
            return Ok(Some(exact(offset + i)));
        }
        floor = floor.max(hit.score as usize);
    }
    // A weak trial leaves most of the matrix in the exact band. For
    // medium inputs the striped profile is small enough to scan it all.
    // On NEON require a trial across all rows. A weak offset window
    // can hide a high-scoring hit and force two full striped passes.
    #[cfg(any(
        all(target_arch = "aarch64", target_feature = "neon"),
        all(target_arch = "x86_64", target_feature = "avx512bw"),
    ))]
    if !LOCATE && N == 1 && (256..=4096).contains(&n) && maximum <= u16::MAX as usize
        && floor <= maximum / 3
        && (cfg!(target_arch = "x86_64") || trial.is_some_and(|(_, window)| window.len() == m))
        && let Some(score) = striped::score(rows, cols, costs, floor, history)?
    {
        return Ok((score >= minimum).then(|| Hit { score: score as i32, ..Hit::default() }));
    }
    let mut trace = runs.map(|runs| Recording { history, runs, swapped });
    // At (i,j) at most min(i,j)+min(m-i,n-j) bytes can be paired.
    let pairs = floor.div_ceil(costs.reward);
    let band = Band { below: m - pairs, above: n - pairs };
    // When the entire forward band fits in a small buffer, keep it and
    // walk straight back to zero, avoiding a second scan altogether.
    let mut direct = trace.as_mut().and_then(|rec| {
        let blocks = band.blocks::<T>(m, n);
        (N != 0 && blocks <= FORWARD_BLOCKS).then_some((rec, blocks))
    });
    // Only diagonal matches increase H. If the previous maximum is
    // below this threshold even an entire matching strip fits in u8.
    let promote = 256usize.saturating_sub(costs.reward.saturating_mul(i8::WIDTH));
    let end = if let Some((rec, blocks)) = direct.as_mut() {
        let history = prepare_blocks(rec.history, *blocks)?;
        prepare::<T, N>(cells, n, costs)?.scan::<true, false, N, true>(rows, cols, band, maximum, 0, history)
    } else if floor < promote && n >= 128 && let Some(bytes) = bytes && byte_symbols(rows, cols) {
        let mut small = prepare::<i8, N>(bytes, n, costs)?;
        let front = small.advance::<LOCATE, false, N, false>(rows, cols, band, (floor, promote), &mut [], Frontier::default());
        if front.row == m { front.peak } else {
            // i8 and i16 use identical strip geometry. Re-bias H and
            // every open vertical gap, not just the winning piece.
            debug_assert_eq!(T::WIDTH, i8::WIDTH);
            let mut scratch = prepare::<T, N>(cells, n, costs)?;
            let len = n + 2 * (T::WIDTH - 1);
            let state = len..(2 + N) * len;
            for (dst, &src) in scratch.cells[state.clone()].iter_mut().zip(&small.cells[state]) {
                *dst = T::widen(src);
            }
            scratch.advance::<LOCATE, false, N, false>(rows, cols, band, (floor, maximum), &mut [], front).peak
        }
    } else {
        prepare::<T, N>(cells, n, costs)?.scan::<LOCATE, false, N, false>(rows, cols, band, maximum, floor, &mut [])
    };
    if (end.score as usize) < minimum { return Ok(None); }
    let mut hit = Hit { score: end.score, ..Hit::default() };
    if LOCATE && end.score > 0 {
        let (r, c) = (end.row, end.col);
        let (i, j) = if let Some((rec, _)) = direct {
            rec.walk::<T, false>(rows, cols, band, &end, costs)?
        } else if matching_words::<true>(&rows[..r], &cols[..c]) * costs.reward == end.score as usize {
            let len = end.score as usize / costs.reward;
            (r - len, c - len)
        } else {
            let back = prepare::<T, N>(cells, c, costs)?.recover::<N>(&rows[..r], &cols[..c], end.score as usize, trace)?;
            debug_assert_eq!(back.score, end.score);
            (r - back.row, c - back.col)
        };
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
        for minimum in [0, score, score + 1] {
            if minimum > 2 * a.len().min(b.len()) { continue; }
            let want = (score >= minimum).then_some(score as i32);
            let mut history = vec![];
            let run = solve::<T, false, 0>(a, b, minimum, Scoring::FIXED, &mut vec![], None, &mut history, None).unwrap();
            assert_eq!(run.map(|h| h.score), want);
            let located = solve::<T, true, 0>(a, b, minimum, Scoring::FIXED, &mut vec![], None, &mut history, None).unwrap();
            assert_eq!(located.as_ref().map(|h| h.score), want);
            if let Some(h) = located {
                let q = h.start.0 as usize..h.query_end as usize;
                let t = h.start.1 as usize..h.target_end as usize;
                check_spans(a, b, &q, &t, (q.len() + t.len() - score) / 3, score);
            }
        }
    }

    #[test]
    fn four_padded_planes_must_fit_before_reserving() {
        // The first width that wraps to zero, independent of pointer size.
        let n = usize::MAX / 4 + 1 - 2 * (i32::WIDTH - 1);
        assert!(matches!(prepare::<i32, 2>(&mut Vec::new(), n, Scoring::FIXED), Err(Error::InputTooLong)));
    }

    #[test]
    fn byte_only_search_needs_no_wider_scratch() {
        let q = [b'A'; 128];
        let mut t = [b'B'; 200];
        t[0] = b'A';
        t[199] = b'A';
        let mut ws = Workspace::default();
        let score = ws.search::<false, 0>(&q, &t, 0, Scoring::FIXED, None).unwrap().unwrap();
        assert_eq!(score.score, 2);
        let loc = ws.search::<true, 0>(&t, &q, 2, Scoring::FIXED, None).unwrap().unwrap();
        assert_eq!((loc.score, loc.target_end - loc.start.1, loc.query_end - loc.start.0), (2, 1, 1));
        assert_eq!(ws.compact.capacity() + ws.wide.capacity(), 0);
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
    fn byte_promotion_coordinates_and_padding_collisions() {
        use crate::affine::Gap;
        use crate::tests::local::oracle::two_piece_score;
        let mut ws = Workspace::default();
        let costs = Scoring { reward: 1, mismatch: 6, gaps: [Gap { open: 4, extend: 2 }, Gap { open: 24, extend: 1 }] };
        // The first band misses the optimum. The end column needs more
        // than a byte. Preserve both the peak and its position on promotion.
        for n in [254, 255, 256, 302, 129] {
            for (x, y) in [(b'X', b'Y'), (255, 254), (254, 255)] {
                let mut q = vec![x; 641];
                let mut t = vec![y; 640];
                q[11..11 + n].fill(42);
                t[321..321 + n].fill(42);
                let score = two_piece_score::<false>(&q, &t, [1, 6, 4, 2, 24, 1]) as usize;
                assert_eq!(score, n);
                let hit = ws.search::<true, 2>(&q, &t, 0, costs, None).unwrap().unwrap();
                assert_eq!((hit.score, hit.start, hit.target_end), (n as i32, (11, 321), (321 + n) as i32));
                let val = ws.search::<false, 2>(&q, &t, 0, costs, None).unwrap().unwrap();
                assert_eq!(val.score as usize, score);
            }
        }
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
