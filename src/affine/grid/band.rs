//! Find an upper bound in a thin corridor, then certify the answer in
//! growing rows of tiles. No result from the thin corridor is accepted by
//! itself. Both walls move only to the right.

use super::{Decline, Edge, MAX_EDGES, Model, PAD, Slab, TILE, W, Workspace, fill, grow, kernel, missing};
use std::ops::Range;

// Allow displacement from either endpoint diagonal. Only the quality
// of a feasible upper price depends on this margin.
fn margins(n: usize, m: usize) -> (usize, usize) {
    let extra = (n.min(m).isqrt() / 2).max(16);
    (n.saturating_sub(m) + extra, m.saturating_sub(n) + extra)
}

// Two interleaved strips can move the walls every 64 rows. For
// traceback, lengthen the tiles if this would save too many edges.
// The geometry spans at most left + right + rows columns, rounded
// out to tile boundaries. Each column of tiles saves n side entries
// and one full top per slab. The actual cap is enforced at checkpoint.
fn height<const SAVE: bool>(n: usize, m: usize, width: usize) -> usize {
    if W != 32 { return TILE; }
    let mut rows = TILE.min(2 * W);
    while SAVE && rows < TILE {
        let columns = m.div_ceil(TILE).min((width + rows + TILE - 1).div_ceil(TILE));
        let edges = columns.saturating_mul(n + TILE * n.div_ceil(rows));
        if edges <= MAX_EDGES / 4 { break; }
        rows *= 2;
    }
    rows
}

impl Model {
    // Choose a single gap to account for the length difference. Start
    // with the gap at the left edge, then slide it one letter at a time.
    // Only one paired letter changes at each step. This is an upper
    // bound: replace any clipped mismatch by cheaper opposing gaps.
    fn one_gap(self, q: &[u8], t: &[u8]) -> i64 {
        let (a, b) = if q.len() <= t.len() { (q, t) } else { (t, q) };
        let drift = b.len() - a.len();
        let mut misses = a.iter().zip(&b[drift..]).filter(|(x, y)| x != y).count();
        let mut best = misses;
        if drift != 0 {
            for (i, &x) in a.iter().enumerate() {
                misses += usize::from(x != b[i]);
                misses -= usize::from(x != b[i + drift]);
                best = best.min(misses);
            }
        }
        self.gap(drift) + best as i64 * i64::from(self.mismatch)
    }

    // If the shorter axis uses k gap bytes, the other needs k + drift.
    // Combining all runs in each direction can only make them cheaper.
    pub(super) fn band(self, n: usize, m: usize, upper: i64) -> (usize, usize) {
        let drift = n.abs_diff(m);
        let (mut lo, mut hi) = (0, n.min(m) + 1);
        while hi - lo > 1 {
            let k = (lo + hi) / 2;
            if self.gap(k) + self.gap(k + drift) <= upper { lo = k; } else { hi = k; }
        }
        (n.saturating_sub(m) + lo, m.saturating_sub(n) + lo)
    }

    // Only one direction can reach this part of a wall. Carry the offers
    // across the corner, including an opening paid on the previous slab.
    // No new opening inside a straight run can beat extending one of the
    // two original offers. Return the price increase and the next corner.
    pub(super) fn wall(self, origin: Edge, edges: &mut [Edge]) -> (i64, Edge) {
        let p = i64::from(self.first.start);
        let r = i64::from(self.second.start);
        let mut first = p - origin.credit();
        let mut second = if self.dual() {
            r + i64::from(origin.second) - i64::from(origin.delta)
        } else { first };
        let mut cost = 0;
        for e in edges {
            let price = first.min(second);
            *e = Edge::boundary((price - cost) as i8);
            cost = price;
            first += i64::from(self.first.extend);
            second += i64::from(self.second.extend);
        }
        (cost, Edge {
            delta: 0,
            first: (first - cost - p).min(0) as i8,
            second: (second - cost - r).min(0) as i8,
        })
    }
}

impl Workspace {
    // Rectangles around the two endpoint diagonals overlap at every
    // step. Along the bottom and right edges we can integrate differences
    // to price a real path, even if a better path left the corridor.
    fn pilot(&mut self, model: Model, q: &[u8], full: usize, columns: Range<usize>) -> i64 {
        const STEP: usize = 64;
        let (n, m) = (q.len(), columns.len());
        if n == 0 || m == 0 { return model.gap(n + m); }
        let (left, right) = margins(n, m);
        let symbols = kernel::columns(&self.symbols[..full + 2 * PAD], columns.start, m);
        let (side, top) = self.edges.split_at_mut(TILE);
        let mut bottom = Edge::default();
        let mut east = Edge::default();
        let mut cost = 0;
        let mut end = 0;
        for (k, rows) in q.chunks(STEP).enumerate() {
            let start = k * STEP;
            let lo = start.saturating_sub(left);
            let hi = (start + rows.len() + right).min(m);
            let edge = if lo == 0 { bottom } else { top[lo - 1] };
            let side = &mut side[..rows.len()];
            bottom = model.wall(edge, side).1;
            cost += model.wall(east, &mut top[end..hi]).0;
            let s = kernel::columns(symbols, lo, hi - lo);
            fill::<false>(model, rows, s, &mut top[lo..], side, &mut []);
            east = *side.last().unwrap();
            cost += side.iter().map(|e| i64::from(e.delta)).sum::<i64>();
            end = hi;
        }
        cost
    }

    // A stretch between two literal matches often has just one shift.
    // Spend a full corridor on it only if that walk is expensive.
    fn between(&mut self, model: Model, q: &[u8], t: &[u8], columns: Range<usize>) -> i64 {
        let price = model.one_gap(q, &t[columns.clone()]);
        let drift = model.gap(q.len().abs_diff(columns.len()));
        if price <= drift + q.len().min(columns.len()) as i64 / 4 {
            price
        } else {
            self.pilot(model, q, t.len(), columns)
        }
    }

    // The diagonal pilot can miss a displacement that is undone later.
    // When a sampled word suggests one, try an increasing chain of literal
    // matches. None of the placements constrains the exact sweep.
    fn displaced(&mut self, model: Model, q: &[u8], t: &[u8], upper: i64) -> Option<i64> {
        const WORD: usize = 16;
        const STRIDE: usize = 256;
        let (n, m) = (q.len(), t.len());
        let radius = (n.max(m) / 4).clamp(512, 8192);
        let find = |i: usize, col: usize, center: usize| {
            let lo = col.max(center.saturating_sub(radius));
            let hi = m.min(center + radius + WORD);
            memchr::memmem::find(t.get(lo..hi)?, &q[i..i + WORD]).map(|k| lo + k)
        };
        let (left, right) = margins(n, m);
        let samples = (STRIDE..n - WORD).step_by(STRIDE);
        if !samples.clone().any(|i| find(i, 0, i).is_some_and(|j| j + left < i || j > i + right)) {
            return None;
        }

        // A false match can lead to a long detour. Cap that work with
        // a feasible walk that ignores every sampled match.
        let upper = upper.min(model.one_gap(q, t));

        let (mut row, mut col) = (0, 0);
        let mut cost = 0;
        for i in samples {
            let center = col + (i - row);
            let j = if t.get(center..center + WORD) == Some(&q[i..i + WORD]) {
                center
            } else if let Some(j) = find(i, col, center) {
                j
            } else {
                continue;
            };
            cost += self.between(model, &q[row..i], t, col..j);
            // The remaining length difference must still be paid.
            if cost + model.gap((n - i).abs_diff(m - j)) >= upper {
                return Some(upper.min(self.pilot(model, q, m, 0..m)));
            }
            row = i + WORD;
            col = j + WORD;
        }
        let total = cost + self.between(model, &q[row..], t, col..m);
        // A low complete price can spare the ordinary diagonal pilot.
        // Even then only the separate certified sweep decides the answer.
        Some(if total <= model.gap(n.abs_diff(m)) + n.min(m) as i64 / 2 {
            upper.min(total)
        } else {
            total.min(upper).min(self.pilot(model, q, m, 0..m))
        })
    }

    pub(super) fn upper_bound(&mut self, model: Model, q: &[u8], t: &[u8], limit: usize) -> i64 {
        let (n, m) = (q.len(), t.len());
        let short = n.min(m);
        let drift = model.gap(n.abs_diff(m));
        let upper = limit.min(i64::MAX as usize) as i64;
        if short >= 2048 && upper > drift + short as i64 / 4
            && let Some(price) = self.displaced(model, q, t, upper)
        {
            return price;
        }
        upper.min(self.pilot(model, q, m, 0..m))
    }

    pub(super) fn banded<const SAVE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], upper: i64,
    ) -> Result<i64, Decline> {
        let (n, m) = (q.len(), t.len());
        let (left, right) = model.band(n, m, upper);
        let height = height::<SAVE>(n, m, left + right);
        let (down, across) = missing::suffixes(model, q, t, height, (left, right), &mut self.bounds)?;
        let symbols = &self.symbols[..m + 2 * PAD];
        let (side, top) = self.edges.split_at_mut(TILE);
        self.saved.clear();
        let room = self.rows.room();
        if SAVE {
            self.height = height;
            grow(&mut self.history, kernel::vectors(height, TILE))?;
            grow(&mut self.slabs, n.div_ceil(height))?;
        }

        let (mut lo, mut hi) = (0, 0);
        let mut bottom = Edge::default();
        let mut east = Edge::default();
        let mut origin = 0;
        let mut cost = 0;
        for (k, rows) in q.chunks(height).enumerate() {
            let i = k * height + rows.len();
            // At this column the remaining inputs are of equal length.
            let center = i as i64 + m as i64 - n as i64;
            let side = &mut side[..rows.len()];
            let (extra, corner) = model.wall(bottom, side);
            bottom = corner;
            origin += extra;
            cost = origin;
            if SAVE {
                self.slabs[k] = Slab { column: lo, offset: self.saved.len() };
            }
            let mut start = lo;
            loop {
                let j = (start + TILE).min(m);
                if j > hi {
                    east = model.wall(east, &mut top[hi..j]).1;
                    hi = j;
                }
                if SAVE { checkpoint(&mut self.saved, side, &top[start..j], room)?; }
                let s = kernel::columns(symbols, start, j - start);
                fill::<false>(model, rows, s, &mut top[start..], side, &mut []);
                cost += top[start..j].iter().map(|e| i64::from(e.delta)).sum::<i64>();

                // For k < j, H(i,j) - horizontal credit <= H(i,k) + e*(j-k)
                // by extending the shallowest piece. If j <= center, a path
                // leaving row i there must later pay at least g(center-k)
                // in *new* horizontal gaps. This dominates g(center-j)
                // + e*(j-k). One test thus excludes the entire earlier edge.
                let horizontal = side[rows.len() - 1];
                let vertical = top[j - 1];
                let d = center - j as i64;
                if j < m && d >= 0 && (j + left <= i
                    || cost - horizontal.credit() + model.gap(d as usize)
                        + down.get(k + 1).copied().unwrap_or(0) > upper)
                {
                    lo = j;
                    origin = cost;
                    bottom = vertical;
                }
                // Transpose the same test. Don't retract the top wall.
                if j == m || (j == hi && d <= 0 && (j >= i + right
                    || cost - vertical.credit() + model.gap((-d) as usize)
                        + across.get(j.div_ceil(TILE)).copied().unwrap_or(0) > upper))
                {
                    east = horizontal;
                    break;
                }
                start = j;
            }
        }
        debug_assert_eq!(hi, m);
        Ok(cost)
    }
}

// Grow geometrically with a hard cap, including the final reservation.
// A tile saves every incoming state, in left-then-top order.
pub(super) fn checkpoint(saved: &mut Vec<Edge>, side: &[Edge], top: &[Edge], cap: usize) -> Result<(), Decline> {
    let len = saved.len() + side.len() + top.len();
    if len > cap { return Err(Decline::CheckpointLimit); }
    if len > saved.capacity() {
        let capacity = len.max(2 * saved.capacity()).min(cap);
        saved.try_reserve_exact(capacity - saved.len())?;
    }
    saved.extend_from_slice(side);
    saved.extend_from_slice(top);
    Ok(())
}

#[test]
fn price_a_shift_beyond_both_endpoint_diagonals() {
    use crate::affine::tests::oracle::Costs;

    let mut seed = 0x4bb5_b8a3u32;
    let q: Vec<_> = (0..2304).map(|_| {
        seed ^= seed << 13;
        seed ^= seed >> 17;
        seed ^= seed << 5;
        seed as u8
    }).collect();
    let mut t = q.clone();
    t.splice(256..256, std::iter::repeat_n(0, 192));
    t.drain(1280..1472);

    let costs = Costs { mismatch: 6, gaps: &[(4, 3), (24, 2)] };
    let model = Model::new(&costs.aligner()).unwrap();
    let mut ws = Workspace::default();
    let exact = ws.compute::<false>(model, &q, &t, usize::MAX, usize::MAX).unwrap().unwrap();
    let first = ws.pilot(model, &q, t.len(), 0..t.len());
    let revised = ws.upper_bound(model, &q, &t, usize::MAX);
    assert!(first > revised);
    assert!((exact as i64..=2 * model.gap(192)).contains(&revised));
    assert_eq!(ws.upper_bound(model, &q, &t, 99), 99);
}

#[test]
fn slide_one_gap_past_every_paired_byte() {
    use crate::affine::tests::oracle::Costs;

    let costs = Costs { mismatch: 5, gaps: &[(2, 4), (7, 2)] };
    let model = Model::new(&costs.aligner()).unwrap();
    for a in [b"".as_slice(), b"a", b"aba", b"\0\xffa\0", b"abba\x80b"] {
        for b in [b"".as_slice(), b"a", b"aabb", b"bbaabbaba", b"\xffa\0b\x80b\xff"] {
            if a.len() > b.len() { continue; }
            let d = b.len() - a.len();
            let misses = (0..=a.len()).map(|k| {
                let paired = b[..k].iter().chain(&b[k + d..]);
                a.iter().zip(paired).filter(|(x, y)| x != y).count()
            }).min().unwrap();
            let expected = model.gap(d) + misses as i64 * 5;
            assert_eq!(model.one_gap(a, b), expected);
            assert_eq!(model.one_gap(b, a), expected);
        }
    }
}

#[test]
fn reject_an_expensive_detour_through_a_false_match() {
    use crate::affine::tests::oracle::{Costs, global_score};

    let costs = Costs { mismatch: 6, gaps: &[(4, 3), (24, 2)] };
    let model = Model::new(&costs.aligner()).unwrap();
    let mut q = vec![0; 2304];
    q[256..272].fill(1);
    let mut t = q.clone();
    t[256] = 0;
    t[393..409].copy_from_slice(&q[256..272]);
    let mut ws = Workspace::default();
    let opt = global_score(&q, &t, costs);
    assert_eq!(ws.compute::<false>(model, &q, &t, usize::MAX, usize::MAX), Ok(Some(opt)));
    let diagonal = ws.pilot(model, &q, t.len(), 0..t.len());
    let straight = model.one_gap(&q, &t);
    assert!(straight < model.gap(137));
    assert_eq!(ws.displaced(model, &q, &t, i64::MAX), Some(straight.min(diagonal)));
    assert_eq!(ws.compute::<false>(model, &q, &t, opt - 1, usize::MAX), Ok(None));
}
