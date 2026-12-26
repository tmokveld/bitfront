//! A corridor that moves with the best path of a long global pair. A wall may
//! stand only where the price so far plus a bound on the rest exceeds the
//! price of a known script, in every gap state. No better or tied script can
//! cross it, so the sweep has the answer and the ties of the full grid.

use super::floors::{PIECE, Rest};
use super::{Decline, Edge, MAX_EDGES, Model, PAD, RETAIN, Slab, TILE, Workspace, band, fill, grow, kernel};
use crate::{Op, Run};

// Shorter pairs finish sooner without floors. Those cost as much as a sweep
// over some 8,000 columns, or 10,000 if there are many errors. Wider vectors
// speed up the sweep but not the floors. Tests use the same limit everywhere.
const LEAST: usize = 32 * PIECE;
const WIDE: usize = if cfg!(any(test, not(all(target_arch = "x86_64", target_feature = "avx2")))) {
    8192
} else if cfg!(target_feature = "avx512bw") {
    24_000
} else {
    20_000
};

pub(super) enum Outcome {
    Exact(i64),
    // The price of a real script, or the caller's own limit.
    Ceiling(i64),
    Skipped,
}

// The corridor above one row of tiles. The cost belongs to column `lo`. The
// two corner edges carry the gap offers into the walls below and beside it.
#[derive(Clone, Copy, Default)]
struct Front { lo: usize, hi: usize, cost: i64, bottom: Edge, east: Edge }

// The edges of the corridor along the row above a slab.
#[derive(Clone, Copy)]
struct Row { slab: usize, front: Front, offset: usize }

#[derive(Default)]
pub(super) struct Rows {
    rows: Vec<Row>,
    edges: Vec<Edge>,
    every: usize,
    // The first slab whose tiles are in memory.
    loaded: usize,
    band: (usize, usize),
    pub(super) active: bool,
    #[cfg(test)]
    pub(super) room: Option<usize>,
}

impl Rows {
    pub(super) fn release(&mut self) {
        if self.edges.capacity() > RETAIN / size_of::<Edge>() { self.edges = Vec::new(); }
    }

    // The cap on the edges of all tiles, or of the saved rows and one block.
    pub(super) fn room(&self) -> usize {
        #[cfg(test)]
        if let Some(room) = self.room { return room; }
        MAX_EDGES
    }

    fn push(&mut self, slab: usize, front: Front, top: &[Edge]) -> Result<(), Decline> {
        let (len, cap) = (self.edges.len() + top.len(), self.room());
        if len > self.edges.capacity() {
            let capacity = len.max((2 * self.edges.capacity()).min(cap));
            self.edges.try_reserve_exact(capacity - self.edges.len())?;
        }
        self.rows.push(Row { slab, front, offset: self.edges.len() });
        self.edges.extend_from_slice(top);
        Ok(())
    }

    // Save every few rows, half as many whenever they take too much memory.
    fn save(&mut self, slab: usize, front: Front, top: &[Edge]) -> Result<(), Decline> {
        let cap = self.room() / 2;
        while slab.is_multiple_of(self.every) && self.edges.len() + top.len() > cap && self.rows.len() > 1 {
            self.every *= 2;
            let mut end = 0;
            for row in &mut self.rows {
                if !row.slab.is_multiple_of(self.every) { continue; }
                let len = row.front.hi - row.front.lo;
                self.edges.copy_within(row.offset..row.offset + len, end);
                row.offset = end;
                end += len;
            }
            self.rows.retain(|r| r.slab.is_multiple_of(self.every));
            self.edges.truncate(end);
        }
        if slab.is_multiple_of(self.every) { self.push(slab, front, top) } else { Ok(()) }
    }
}

// The horizontal edges of the corridor. Columns to its left are finished, and
// a wall prices the ones to its right when the corridor reaches them.
struct Line<'a> { edges: &'a mut Vec<Edge>, base: usize, width: usize }

impl Line<'_> {
    // Make room up to column `end`. Only lo..hi has to survive.
    fn reach(&mut self, lo: usize, hi: usize, end: usize) -> Result<(), Decline> {
        if end + PAD <= self.base + self.edges.len() { return Ok(()); }
        self.edges.copy_within(lo - self.base..hi - self.base, 0);
        self.base = lo;
        // Moves stay rare if a fifth of the buffer is free after each.
        grow(self.edges, (5 * (end - lo + TILE) / 4).min(self.width - lo) + PAD)
    }

    fn from(&mut self, column: usize) -> &mut [Edge] { &mut self.edges[column - self.base..] }
}

fn rise(edges: &[Edge]) -> i64 { edges.iter().map(|e| i64::from(e.delta)).sum() }

#[derive(Clone, Copy, PartialEq)]
enum Save {
    Nothing,
    Rows,
    // Save the tiles, up to this many edges.
    Tiles(usize),
    // Save the row above this slab and stop.
    Until(usize),
}

// The target column of a cheap path at every 256th row and at the end.
struct Guide { at: Vec<usize>, i: usize, j: usize }

impl Guide {
    fn extend(&mut self, runs: &[Run]) {
        for r in runs {
            if r.op == Op::Delete { self.j += r.len; continue; }
            let slope = usize::from(r.op != Op::Insert);
            while self.at.len() * TILE <= self.i + r.len {
                self.at.push(self.j + slope * (self.at.len() * TILE - self.i));
            }
            self.i += r.len;
            self.j += slope * r.len;
        }
    }

    // Unit-cost paths between places that surely belong together, so that no
    // long list of runs is ever in memory. A wrong place only costs time.
    fn find(q: &[u8], t: &[u8]) -> Result<Vec<usize>, Decline> {
        const SEGMENT: usize = 1 << 14;
        const PROBE: usize = 768;
        let (n, m) = (q.len(), t.len());
        let mut path = Self { at: Vec::with_capacity(n / TILE + 2), i: 0, j: 0 };
        path.at.push(0);
        let mut next = SEGMENT;
        while next + SEGMENT / 2 < n {
            let place = (0..6).find_map(|k| {
                let row = next + k * 2 * PROBE;
                let probe = q.get(row..row + PROBE)?;
                let guess = path.j + row - path.i;
                [1 << 12, 1 << 15].into_iter().find_map(|w| {
                    let lo = guess.saturating_sub(w).max(path.j).min(m);
                    let window = t.get(lo..(guess + PROBE + w).min(m))?;
                    let hit = crate::infix_locate_at_most(probe, window, PROBE * 3 / 10).ok()??;
                    Some((row + PROBE, lo + hit.target.end))
                })
            });
            if let Some((row, column)) = place {
                path.append(&q[..row], &t[..column])?;
                next = row;
            }
            next += SEGMENT;
        }
        path.append(q, t)?;
        if !n.is_multiple_of(TILE) { path.at.push(m); }
        // A gap at the very end belongs to the last row.
        *path.at.last_mut().unwrap() = m;
        Ok(path.at)
    }

    // Continue to the end of these prefixes.
    fn append(&mut self, q: &[u8], t: &[u8]) -> Result<(), Decline> {
        let part = crate::align(&q[self.i..], &t[self.j..]).map_err(|_| Decline::Allocation)?;
        self.extend(&part.runs);
        Ok(())
    }
}

// Columns around the guide for each row of tiles. Unit cost can scatter one
// long gap over a stretch of false matches for free. There the guide advances
// at the wrong rate, so take the whole box, the smallest boxes first.
fn strip(at: &[usize], m: usize) -> Vec<(usize, usize)> {
    const RADIUS: usize = TILE / 2;
    let mut cells: u64 = 3_000_000_000;
    let tiles = at.len() - 1;
    let mut strip: Vec<_> = at.windows(2).map(|w| (w[0].saturating_sub(RADIUS), (w[1] + RADIUS).min(m))).collect();
    let bad = |k: usize| (at[k + 1] - at[k]).abs_diff(TILE) > TILE / 4;
    let mut boxes = vec![];
    let mut k = 0;
    while k < tiles {
        if !bad(k) { k += 1; continue; }
        let first = k;
        let mut last = k;
        while k < tiles && k <= last + 8 {
            if bad(k) { last = k; }
            k += 1;
        }
        k = last + 1;
        boxes.push((first.saturating_sub(2), (last + 3).min(tiles)));
    }
    let area = |&(a, b): &(usize, usize)| ((b - a) * TILE) as u64 * (at[b] - at[a] + 2 * RADIUS) as u64;
    boxes.sort_by_key(area);
    for b in &boxes {
        let Some(left) = cells.checked_sub(area(b)) else { break };
        cells = left;
        let (lo, hi) = (at[b.0].saturating_sub(RADIUS), (at[b.1] + RADIUS).min(m));
        for w in &mut strip[b.0..b.1] { *w = (w.0.min(lo), w.1.max(hi)); }
    }
    strip
}

// How far the guide strays from the diagonals between the two corners.
fn detour(at: &[usize], n: usize, m: usize) -> usize {
    at.iter().enumerate().map(|(k, &j)| {
        let i = (k * TILE).min(n);
        j.saturating_sub(i + m.saturating_sub(n)).max(i.saturating_sub(j + n.saturating_sub(m)))
    }).max().unwrap_or(0)
}

// The share of 1,024 words of 14 letters, spread over q, that occur anywhere
// in t, less twice what chance alone would give. Zero if they fill a third of
// t, as in a tandem repeat, where every piece fits everywhere. Only a hint.
fn shared(q: &[u8], t: &[u8]) -> f64 {
    const K: usize = 14;
    const WORDS: usize = 1024;
    let mask = (1u32 << (2 * K)) - 1;
    let roll = |w: u32, b: u8| (w << 2 | u32::from(b >> 1 & 3)) & mask;
    let slot = |w: u32| (w.wrapping_mul(0x9e37_79b1) >> 14) as usize;
    let mut asked = vec![0u64; 1 << 12];
    let mut words: Vec<u32> = (0..WORDS).map(|k| {
        let i = (q.len() - K) * k / WORDS;
        let w = q[i..i + K].iter().fold(0, |w, &b| roll(w, b));
        asked[slot(w) >> 6] |= 1 << (slot(w) & 63);
        w
    }).collect();
    words.sort_unstable();
    // Equal words share the mark of the first one.
    let place = |w: u32| words.partition_point(|&x| x < w);
    let mut found = [false; WORDS];
    let (mut w, mut total) = (0, 0);
    for (j, &b) in t.iter().enumerate() {
        w = roll(w, b);
        if asked[slot(w) >> 6] >> (slot(w) & 63) & 1 == 0 || j + 1 < K { continue; }
        let k = place(w);
        if words.get(k) != Some(&w) { continue; }
        found[k] = true;
        total += 1;
        if total > t.len() / 3 { return 0.0; }
    }
    let hits = words.iter().filter(|&&w| found[place(w)]).count() as f64;
    let chance = WORDS as f64 * t.len() as f64 / f64::from(1u32 << (2 * K));
    (hits - 2.0 * chance).max(0.0) / WORDS as f64
}

impl Workspace {
    // The price of a real script within these columns.
    fn along(&mut self, model: Model, q: &[u8], m: usize, strip: &[(usize, usize)]) -> Result<i64, Decline> {
        let symbols = &self.symbols[..m + 2 * PAD];
        let mut line = Line { edges: &mut self.edges, base: 0, width: m };
        let mut side = [Edge::default(); TILE];
        let mut at = Front::default();
        let mut cost = 0;
        for (rows, &(lo, hi)) in q.chunks(TILE).zip(strip) {
            let side = &mut side[..rows.len()];
            // Move the left wall along the finished row.
            let lo = lo.min(at.hi) / TILE * TILE;
            if lo > at.lo {
                let done = &line.from(at.lo)[..lo - at.lo];
                at.cost += rise(done);
                at.bottom = done[done.len() - 1];
                at.lo = lo;
            }
            let hi = hi.next_multiple_of(TILE).min(m).max(at.hi);
            line.reach(at.lo, at.hi, hi)?;
            at.east = model.wall(at.east, &mut line.from(at.hi)[..hi - at.hi]).1;
            at.hi = hi;
            let (extra, corner) = model.wall(at.bottom, side);
            at.bottom = corner;
            at.cost += extra;
            let s = kernel::columns(symbols, at.lo, hi - at.lo);
            fill::<false>(model, rows, s, line.from(at.lo), side, &mut []);
            at.east = side[rows.len() - 1];
            cost = at.cost + rise(&line.from(at.lo)[..hi - at.lo]);
        }
        Ok(cost)
    }

    // Fill the rows from `at` down to `end` and return the price there, or
    // anything above `upper` if no script within it gets that far. A wall may
    // stand only where every vertex passes the test, corners included. Its
    // completed price serves all five gap states, whose own are no lower.
    #[allow(clippy::too_many_arguments)]
    fn sweep(
        &mut self, model: Model, q: &[u8], m: usize, first: usize, mut at: Front, end: (usize, usize),
        upper: i64, rest: &Rest, save: Save,
    ) -> Result<i64, Decline> {
        let (left, right) = self.rows.band;
        let e = model.extend() as i64;
        let symbols = &self.symbols[..m + 2 * PAD];
        let mut line = Line { edges: &mut self.edges, base: at.lo, width: end.1 };
        let mut side = [Edge::default(); TILE];
        let mut cost = 0;
        for (k, rows) in q[..end.0].chunks(TILE).enumerate().skip(first) {
            if save == Save::Rows { self.rows.save(k, at, &line.from(at.lo)[..at.hi - at.lo])?; }
            if save == Save::Until(k) {
                self.rows.push(k, at, &line.from(at.lo)[..at.hi - at.lo])?;
                break;
            }
            let i = k * TILE + rows.len();
            // At this column the inputs left are of equal length.
            let center = i as i64 + end.1 as i64 - end.0 as i64;
            let side = &mut side[..rows.len()];
            let least = |f: i64, d: i64| f + (e * d.abs()).max(rest.at(k + 1, (center - d) as usize));
            let (extra, corner) = model.wall(at.bottom, side);
            at.bottom = corner;
            at.cost += extra;
            cost = at.cost;
            if let Save::Tiles(_) = save { self.slabs[k] = Slab { column: at.lo, offset: self.saved.len() }; }
            let mut start = at.lo;
            loop {
                let j = (start + TILE).min(end.1);
                if j > at.hi {
                    line.reach(at.lo, at.hi, j)?;
                    at.east = model.wall(at.east, &mut line.from(at.hi)[..j - at.hi]).1;
                    at.hi = j;
                }
                let top = line.from(start);
                if let Save::Tiles(room) = save { band::checkpoint(&mut self.saved, side, &top[..j - start], room)?; }
                fill::<false>(model, rows, kernel::columns(symbols, start, j - start), top, side, &mut []);
                let top = &top[..j - start];
                cost += rise(top);

                let d = center - j as i64;
                // A path can leave through the bottom of the first tile.
                if j < end.1 && start == at.lo && least(cost, d) > upper {
                    let mut f = cost;
                    let clear = j + left <= i || top.iter().rev().zip(1..).all(|(edge, back)| {
                        f -= i64::from(edge.delta);
                        least(f, d + back) > upper
                    });
                    if clear {
                        at.lo = j;
                        at.cost = cost;
                        at.bottom = top[top.len() - 1];
                    }
                }
                // Or through the right side of the last one. Its rows lie
                // above the row of the bound, on the same diagonals.
                let mut stop = j == end.1;
                if !stop && j == at.hi && least(cost, d) > upper {
                    let mut f = cost;
                    stop = j >= i + right || side.iter().rev().zip(1..).all(|(edge, back)| {
                        f -= i64::from(edge.delta);
                        least(f, d - back) > upper
                    });
                }
                if stop {
                    at.east = side[rows.len() - 1];
                    // No script within the ceiling gets past this row, or
                    // along the last one. The end was never priced.
                    if at.lo == j || j < end.1 && i == end.0 { return Ok(upper + 1); }
                    break;
                }
                start = j;
            }
        }
        Ok(cost)
    }

    /// Certify a corridor on a long pair whose affordable band is wide. Without
    /// an answer the regular search continues with the same limit.
    pub(super) fn moving<const SAVE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], limit: usize,
    ) -> Result<Outcome, Decline> {
        let (n, m) = (q.len(), t.len());
        // Insertions and deletions must not cost more than a mismatch.
        if n.min(m) < LEAST || model.mismatch() < 2 * model.extend() { return Ok(Outcome::Skipped); }
        let mut limit = limit.min(i64::MAX as usize) as i64;
        if !model.wide::<SAVE>(n, m, limit, 0.0) { return Ok(Outcome::Skipped); }
        // Unrelated, repetitive or too noisy to tell.
        let share = shared(q, t);
        if share < 0.006 { return Ok(Outcome::Skipped); }
        // An error costs some 3.5 e, and a unit of e is one column. If that
        // predicts a narrow band, get the usual ceiling first. Continue only
        // if its band is much wider than the errors explain.
        let columns = 3.5 * (1.0 - share.powf(1.0 / 14.0)) * n as f64;
        if columns < 1.25 * WIDE as f64 {
            self.load(t)?;
            grow(&mut self.edges, TILE + m + PAD)?;
            limit = self.upper_bound(model, q, t, limit as usize);
            if !model.wide::<SAVE>(n, m, limit, 1.25 * columns) { return Ok(Outcome::Ceiling(limit)); }
            self.edges = Vec::new();
        }
        self.certify::<SAVE>(model, q, t, limit, (n.min(m) / 2).max((2.5 * columns) as usize), None)
    }

    // Swapped or missing halves need far more columns than the errors explain.
    // The walls would stay wide there, so the floors would be lost work. Give
    // up beyond `most` columns on top of the length difference. The switch
    // forces or forbids the bounds by place, for tests. It also keeps
    // corridors that would hardly pay.
    pub(super) fn certify<const SAVE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], limit: i64, most: usize, places: Option<bool>,
    ) -> Result<Outcome, Decline> {
        let (n, m) = (q.len(), t.len());
        let gap = n.abs_diff(m);
        let guide = Guide::find(q, t)?;
        // The ceiling has to pay for the way there and back.
        if 2 * detour(&guide, n, m) > most { return Ok(Outcome::Skipped); }
        self.load(t)?;
        let upper = limit.min(self.along(model, q, m, &strip(&guide, m))?);
        if places.is_none() && !model.wide::<SAVE>(n, m, upper, 0.0) { return Ok(Outcome::Ceiling(upper)); }
        let band = model.band(n, m, upper);
        // The cheaper long gaps of two pieces widen every band.
        let most = if model.dual() { most.saturating_mul(17) / 10 } else { most };
        if band.0 + band.1 - gap > most { return Ok(Outcome::Ceiling(upper)); }
        let rest = Rest::new(model, q, t, &guide, band, upper, places)?;
        // Without enough evidence the walls would hardly move.
        let slack = (upper - rest.total()) / model.extend() as i64;
        if places.is_none() && slack > (band.0 + band.1) as i64 * 3 / 4 { return Ok(Outcome::Ceiling(upper)); }

        Ok(Outcome::Exact(self.settle::<SAVE>(model, q, m, upper, &rest)?))
    }

    // Sweep the whole pair, for a path with saved rows instead of all tiles.
    pub(super) fn settle<const SAVE: bool>(
        &mut self, model: Model, q: &[u8], m: usize, upper: i64, rest: &Rest,
    ) -> Result<i64, Decline> {
        let n = q.len();
        self.rows.rows.clear();
        self.rows.edges.clear();
        self.rows.every = 8;
        self.rows.band = model.band(n, m, upper);
        self.rows.loaded = usize::MAX;
        let save = if SAVE { Save::Rows } else { Save::Nothing };
        let cost = self.sweep(model, q, m, 0, Front::default(), (n, m), upper, rest, save)?;
        if SAVE {
            self.height = TILE;
            grow(&mut self.edges, 2 * TILE + PAD)?;
            grow(&mut self.history, kernel::vectors(TILE, TILE))?;
            grow(&mut self.slabs, n.div_ceil(TILE))?;
            self.rows.active = true;
        }
        Ok(cost)
    }

    // Load the tiles that a path to (i, j) can visit, from the last saved row
    // above it. `price` is that of the path's own gap state there, so what it
    // cannot pay for lies on no optimal script. The trace enters a new row of
    // tiles from its lower edge, so i is a multiple of the height or the end.
    pub(super) fn resume(&mut self, model: Model, q: &[u8], m: usize, i: usize, j: usize, price: i64) -> Result<(), Decline> {
        let slab = (i - 1) / TILE;
        while slab < self.rows.loaded {
            debug_assert!(i.is_multiple_of(TILE) || i == q.len());
            let row = *self.rows.rows.last().expect("the first row is always saved");
            let at = self.trim(model, row, (i, j), price)?;
            self.saved.clear();
            // One row of tiles always fits. Split a longer block that does not.
            let room = if row.slab == slab { MAX_EDGES } else { self.rows.room().saturating_sub(self.rows.edges.len()) };
            match self.sweep(model, q, m, row.slab, at, (i, j), price, &Rest::default(), Save::Tiles(room)) {
                Err(Decline::CheckpointLimit) if row.slab < slab => {
                    let at = self.trim(model, row, (i, j), price)?;
                    let middle = row.slab + (slab - row.slab).div_ceil(2);
                    self.sweep(model, q, m, row.slab, at, (i, j), price, &Rest::default(), Save::Until(middle))?;
                    assert_eq!(self.rows.rows.last().unwrap().slab, middle, "an optimal script crosses every row");
                }
                done => {
                    let cost = done?;
                    debug_assert!(cost <= price);
                    self.rows.rows.pop();
                    self.rows.edges.truncate(row.offset);
                    self.rows.loaded = row.slab;
                }
            }
        }
        Ok(())
    }

    // Copy a saved row, up to the goal's column and from the first tile where
    // the price leaves enough to get there.
    fn trim(&mut self, model: Model, row: Row, goal: (usize, usize), price: i64) -> Result<Front, Decline> {
        let mut at = row.front;
        let e = model.extend() as i64;
        let center = (row.slab * TILE + goal.1) as i64 - goal.0 as i64;
        at.hi = at.hi.min(goal.1);
        let mut edges = &self.rows.edges[row.offset..][..at.hi - at.lo];
        while edges.len() > TILE {
            let mut f = at.cost;
            let mut clear = f + e * (center - at.lo as i64).abs() > price;
            for (edge, c) in edges[..TILE].iter().zip(at.lo as i64 + 1..) {
                f += i64::from(edge.delta);
                clear &= f + e * (center - c).abs() > price;
            }
            if !clear { break; }
            at.lo += TILE;
            at.cost = f;
            at.bottom = edges[TILE - 1];
            edges = &edges[TILE..];
        }
        grow(&mut self.edges, edges.len() + PAD)?;
        self.edges[..edges.len()].copy_from_slice(edges);
        Ok(at)
    }
}

impl Model {
    // Is the affordable band wide enough to pay for the floors, or too wide
    // to save all of its edges? `least` can ask for more columns.
    fn wide<const SAVE: bool>(self, n: usize, m: usize, limit: i64, least: f64) -> bool {
        let (left, right) = self.band(n, m, limit);
        left + right >= WIDE.max(least as usize) || SAVE && 2 * n.div_ceil(TILE) * (left + right) > MAX_EDGES
    }
}

#[cfg(test)]
mod tests;
