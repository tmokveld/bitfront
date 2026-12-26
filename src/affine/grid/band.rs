//! Find an upper bound in a thin corridor, then certify the answer in
//! growing rows of tiles. No result from the thin corridor is accepted by
//! itself. Both walls move only to the right.

use super::floors::Rest;
use super::moving::{Front, Save};
use super::{Decline, Edge, MAX_EDGES, Model, PAD, TILE, W, Workspace, fill, grow, kernel, rise};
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

    // Price the walk if it is cheap enough to skip the corridor.
    fn cheap_walk<const CUT: bool>(self, q: &[u8], t: &[u8], short: usize) -> Option<i64> {
        let price = self.one_gap(q, t);
        let d = q.len().abs_diff(t.len());
        // The cheapest pair of opposing runs costs g(1) + g(d+1).
        // For d >= 2 two runs the same way can be cheaper. By concavity
        // their minimum is attained at lengths 1 and d-1.
        let second = if d > 1 { d - 1 } else { d + 1 };
        (price <= self.gap(d) + short as i64 / 4
            || (CUT && price <= self.gap(1) + self.gap(second))).then_some(price)
    }

    // Follow matches from the start. Pay for a substitution or a short gap
    // if five matches follow. Return the price and what is left where
    // nothing does, or two empty ends.
    fn walk<'a>(self, mut q: &'a [u8], mut t: &'a [u8]) -> (i64, &'a [u8], &'a [u8]) {
        const AHEAD: u64 = (1 << 40) - 1;
        let mut paid = 0;
        while let (Some(&a), Some(&b)) = (q.first_chunk(), t.first_chunk()) {
            let [a, b] = [a, b].map(u64::from_le_bytes);
            let same = (a ^ b).trailing_zeros() as usize / 8;
            let (x, y, price) = if same != 0 {
                (same, same, 0)
            } else if (a ^ b) >> 8 & AHEAD == 0 {
                (1, 1, i64::from(self.mismatch))
            } else if let Some(n) = (1..4).find(|n| ((a >> (8 * n)) ^ b) & AHEAD == 0) {
                (n, 0, self.gap(n))
            } else if let Some(n) = (1..4).find(|n| ((b >> (8 * n)) ^ a) & AHEAD == 0) {
                (0, n, self.gap(n))
            } else {
                return (paid, q, t);
            };
            paid += price;
            (q, t) = (&q[x..], &t[y..]);
        }
        // On a single piece the extra probes rarely pay for themselves.
        if !self.dual() { return (paid + self.one_gap(q, t), &[], &[]); }
        // A few mismatches can hide two gaps. Use a single gap only
        // when it cannot cost more than the cheapest pair of runs.
        // Otherwise let the pilot settle the tail. With fewer than
        // eight letters on one side its margins cover the rectangle.
        match self.cheap_walk::<true>(q, t, 0) {
            Some(price) => (paid + price, &[], &[]),
            None => (paid, q, t),
        }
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

// Rows per step of a pilot. Its rectangles overlap more if they are taller, so
// the price is closer. But with 128 rows some pairs of 2,500 letters and more
// took 5 to 10% longer, so this is not derived from the tile.
const PILOT_ROWS: usize = 64;

impl Workspace {
    // Rectangles around the two endpoint diagonals overlap at every
    // step. Along the bottom and right edges we can integrate differences
    // to price a real path, even if a better path left the corridor.
    pub(super) fn pilot(&mut self, model: Model, q: &[u8], full: usize, columns: Range<usize>) -> i64 {
        let (n, m) = (q.len(), columns.len());
        if n == 0 || m == 0 { return model.gap(n + m); }
        let (left, right) = margins(n, m);
        let symbols = kernel::columns(&self.symbols[..full + 2 * PAD], columns.start, m);
        let (side, top) = self.edges.split_at_mut(TILE);
        let mut bottom = Edge::default();
        let mut east = Edge::default();
        let mut cost = 0;
        let mut end = 0;
        for (k, rows) in q.chunks(PILOT_ROWS).enumerate() {
            let start = k * PILOT_ROWS;
            let lo = start.saturating_sub(left);
            let hi = (start + rows.len() + right).min(m);
            let edge = if lo == 0 { bottom } else { top[lo - 1] };
            let side = &mut side[..rows.len()];
            bottom = model.wall(edge, side).1;
            cost += model.wall(east, &mut top[end..hi]).0;
            let s = kernel::columns(symbols, lo, hi - lo);
            fill::<false>(model, rows, s, &mut top[lo..], side, &mut []);
            east = *side.last().unwrap();
            cost += rise(side);
            end = hi;
        }
        cost
    }

    // A displaced pilot already holds the whole target in reverse.
    fn between(&mut self, model: Model, q: &[u8], t: &[u8], columns: Range<usize>) -> i64 {
        model.cheap_walk::<false>(q, &t[columns.clone()], q.len().min(columns.len()))
            .unwrap_or_else(|| self.pilot(model, q, t.len(), columns))
    }

    // A cut probe only needs the letters and edges of the largest
    // interval that actually requires a table.
    pub(super) fn between_words(
        &mut self, model: Model, q: &[u8], t: &[u8], careful: bool,
    ) -> Result<i64, Decline> {
        let short = q.len().min(t.len());
        // A single row block covers the entire rectangle. Remove
        // common ends there, keeping the price test at its old size.
        // The best single gap can slide past a matching flank without
        // increasing the number of mismatches.
        let (q, t) = if !careful && q.len() <= PILOT_ROWS {
            let (x, y) = crate::wavefront::matching_ends(q, t);
            if x + y == short { return Ok(model.gap(q.len().abs_diff(t.len()))); }
            (&q[x..q.len() - y], &t[x..t.len() - y])
        } else {
            (q, t)
        };
        if !careful && let Some(price) = model.cheap_walk::<true>(q, t, short) { return Ok(price); }
        // A walk takes a small part of the time of a table.
        let (paid, q, t) = if careful || short < 16 { (0, q, t) } else { model.walk(q, t) };
        if q.is_empty() && t.is_empty() { return Ok(paid); }
        self.load(t)?;
        grow(&mut self.edges, TILE + t.len() + PAD)?;
        Ok(paid + self.pilot(model, q, t.len(), 0..t.len()))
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
            let window = t.get(lo..hi)?;
            let word = &q[i..i + WORD];
            let k = memchr::memmem::find(window, word)?;
            // On a repeat the first copy can send the pilot far from
            // the real displacement. Prefer to price a longer interval.
            if (lo + k).abs_diff(center) > 32 && memchr::memmem::find(&window[k + 1..], word).is_some() {
                return None;
            }
            Some(lo + k)
        };
        let (left, right) = margins(n, m);
        let samples = (STRIDE..n - WORD).step_by(STRIDE);
        // One displaced word is weak evidence for a whole second pass.
        samples.clone().filter(|&i| find(i, 0, i).is_some_and(|j| j + left < i || j > i + right)).nth(1)?;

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

    pub(super) fn upper_bound(
        &mut self, model: Model, q: &[u8], t: &[u8], limit: usize,
    ) -> Result<i64, Decline> {
        let (n, m) = (q.len(), t.len());
        let short = n.min(m);
        let drift = model.gap(n.abs_diff(m));
        let upper = limit.min(i64::MAX as usize) as i64;
        if short >= 2048 && upper > drift + short as i64 / 4
            && let Some(price) = self.displaced(model, q, t, upper)
        {
            return Ok(price);
        }
        // A diagonal pilot fits in registers on medium rectangles. It
        // only supplies a ceiling. Keep the band out of the final trace.
        if (1024..=8192).contains(&n.max(m)) && short >= 512 {
            let (left, right) = margins(n, m);
            let band = super::corridor::Band::new(left - 1, right - 1);
            if band.pays(n, m) {
                let pilot = self.slide::<false>(model, q, t, band);
                self.band = Default::default();
                return pilot.map(|price| upper.min(price));
            }
        }
        Ok(upper.min(self.pilot(model, q, m, 0..m)))
    }

    /// Certify the price in a band of tiles around the corners' diagonals.
    pub(super) fn banded<const SAVE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], upper: i64,
    ) -> Result<i64, Decline> {
        let (n, m) = (q.len(), t.len());
        let band = model.band(n, m, upper);
        self.height = height::<SAVE>(n, m, band.0 + band.1);
        let rest = Rest::missing(model, q, t, self.height, band)?;
        self.rows.begin(band);
        self.saved.clear();
        let save = if SAVE {
            grow(&mut self.history, kernel::vectors(self.height, TILE))?;
            grow(&mut self.slabs, n.div_ceil(self.height))?;
            Save::Tiles(self.rows.room())
        } else { Save::Nothing };
        self.sweep(model, q, m, 0, Front::default(), (n, m), upper, &rest, save)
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
fn a_gap_crosses_interior_diagonals_without_reopening() {
    use crate::affine::tests::oracle::Costs;
    let model = Model::new(&Costs { mismatch: 4, gaps: &[(6, 2), (24, 1)] }.aligner()).unwrap();
    assert_eq!((model.gap(2), 2 * model.gap(1)), (10, 16));
    for d in [2, 17, 18, 19, 40] {
        let price = model.gap(d);
        assert_eq!(model.band(10, 10 + d, price), (0, d));
        assert_eq!(model.band(10 + d, 10, price), (d, 0));
        let opposite = model.gap(1) + model.gap(d + 1);
        assert_eq!(model.band(10, 10 + d, opposite - 1), (0, d));
        assert_eq!(model.band(10, 10 + d, opposite), (1, d + 1));
    }
}

#[test]
fn a_short_tail_can_be_cheaper_with_two_opposite_gaps() {
    use crate::affine::tests::oracle::{Costs, global_score};
    if !super::SIMD { return; }
    let costs = Costs { mismatch: 6, gaps: &[(4, 3), (24, 2)] };
    let model = Model::new(&costs.aligner()).unwrap();
    let q = b"0123456789abcdef!abcdef";
    let t = b"0123456789abcdefabcdef?";
    let mut ws = Workspace::default();
    assert_eq!(model.one_gap(q, t), 42);
    assert_eq!(global_score(q, t, costs), 14);
    assert_eq!(ws.between_words(model, q, t, false), Ok(14));
    assert_eq!(ws.between_words(model, t, q, false), Ok(14));
}

#[test]
fn a_short_stretch_costs_its_walk_and_the_best_path_after_it() {
    use crate::affine::tests::oracle::{Costs, global_score};
    if !super::SIMD { return; }
    let mut ws = Workspace::default();
    let mut seed = 3571u32;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 17;
        seed ^= seed << 5;
        seed as u8
    };
    for n in 0..=PILOT_ROWS {
        let q: Vec<_> = (0..n).map(|_| next()).collect();
        for m in [n, n / 2, n + 1, n + 23] {
            let mut t = vec![255; m + 11];
            let v = &mut t[5..5 + m];
            for x in &mut *v { *x = next(); }
            let keep = n.min(m) / 3;
            v[..keep].copy_from_slice(&q[..keep]);
            v[m - keep..].copy_from_slice(&q[n - keep..]);
            for costs in [
                Costs { mismatch: 4, gaps: &[(6, 2), (24, 1)] },
                Costs { mismatch: 5, gaps: &[(5, 3)] },
                Costs { mismatch: 19, gaps: &[(3, 1)] },
            ] {
                let model = Model::new(&costs.aligner()).unwrap();
                let exact = global_score(&q, &t[5..5 + m], costs) as i64;
                let d = n.abs_diff(m);
                let price = model.one_gap(&q, &t[5..5 + m]);
                let alt = model.gap(1) + model.gap(if d > 1 { d - 1 } else { d + 1 });
                let cheap = price <= alt || price <= model.gap(d) + n.min(m) as i64 / 4;
                let actual = ws.between_words(model, &q, &t[5..5 + m], false).unwrap();
                let (x, y) = crate::wavefront::matching_ends(&q, &t[5..5 + m]);
                let (paid, a, b) = if n.min(m) < 16 { (0, &q[..], &t[5..5 + m]) } else {
                    model.walk(&q[x..n - y], &t[5 + x..5 + m - y])
                };
                assert_eq!(actual, if cheap { price } else { paid + global_score(a, b, costs) as i64 });
                assert!(actual >= exact);
                assert_eq!(ws.between_words(model, &q, &t[5..5 + m], true), Ok(exact));
            }
        }
    }
}

#[test]
fn a_walk_never_costs_less_than_the_best_path() {
    use crate::affine::tests::oracle::{Costs, global_score};
    if !super::SIMD { return; }
    let mut ws = Workspace::default();
    let mut state = 88_172u64;
    let mut below = |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) % n
    };
    let (mut whole, mut best) = (0, 0);
    for round in 0..3000 {
        let n = 8 + below(150);
        let letters = 2 + below(3);
        let q: Vec<_> = (0..n).map(|_| b"ACGT"[below(letters) as usize]).collect();
        let mut t = Vec::new();
        for &x in &q {
            match below(100) {
                0..3 => t.push(b"ACGT"[below(4) as usize]),
                3 => {}
                4 => t.extend([x; 3]),
                _ => t.push(x),
            }
        }
        let costs = [
            Costs { mismatch: 4, gaps: &[(6, 2), (24, 1)] },
            Costs { mismatch: 5, gaps: &[(1, 3)] },
            Costs { mismatch: 9, gaps: &[(3, 1)] },
        ][round % 3];
        let model = Model::new(&costs.aligner()).unwrap();
        let exact = global_score(&q, &t, costs) as i64;
        let (paid, x, y) = model.walk(&q, &t);
        assert!(q.ends_with(x) && t.ends_with(y));
        assert!(paid + global_score(x, y, costs) as i64 >= exact);
        if x.is_empty() && y.is_empty() { whole += 1; best += usize::from(paid == exact); }
        assert!(ws.between_words(model, &q, &t, false).unwrap() >= exact);
    }
    assert!(whole > 1500 && best > whole / 2, "{whole} {best}");
}

#[test]
fn a_reused_pilot_can_load_just_the_interval() {
    use crate::affine::{Aligner, Gap};
    if !super::SIMD { return; }
    let a = Aligner::two_piece(4, Gap { open: 6, extend: 2 }, Gap { open: 24, extend: 1 }).unwrap();
    let model = Model::new(&a).unwrap();
    let target: Vec<_> = (0..8192).map(|i| ((i * 173) ^ (i / 43)) as u8).collect();
    let mut whole = Workspace::default();
    whole.load(&target).unwrap();
    grow(&mut whole.edges, TILE + target.len() + PAD).unwrap();
    let mut local = Workspace::default();
    for (n, m) in [(260, 513), (129, 31), (65, 65), (63, 257), (379, 200), (620, 490)] {
        let start = 2901 + 3 * n;
        let q = &target[52..52 + n];
        let columns = start..start + m;
        let expected = whole.pilot(model, q, target.len(), columns.clone());
        assert_eq!(local.between_words(model, q, &target[columns], true), Ok(expected));
    }
    assert_eq!(local.symbols.len(), 513 + 2 * PAD);
    assert_eq!(local.edges.len(), TILE + 513 + PAD);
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
    let revised = ws.upper_bound(model, &q, &t, usize::MAX).unwrap();
    assert!(first > revised);
    assert!((exact as i64..=2 * model.gap(192)).contains(&revised));
    assert_eq!(ws.upper_bound(model, &q, &t, 99), Ok(99));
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
    assert_eq!(ws.displaced(model, &q, &t, i64::MAX), None);
    q[768..784].fill(2);
    t[905..921].copy_from_slice(&q[768..784]);
    let opt = global_score(&q, &t, costs);
    assert_eq!(ws.compute::<false>(model, &q, &t, usize::MAX, usize::MAX), Ok(Some(opt)));
    let diagonal = ws.pilot(model, &q, t.len(), 0..t.len());
    let straight = model.one_gap(&q, &t);
    assert!(straight < model.gap(137));
    assert_eq!(ws.displaced(model, &q, &t, i64::MAX), Some(straight.min(diagonal)));
    assert_eq!(ws.compute::<false>(model, &q, &t, opt - 1, usize::MAX), Ok(None));
}
