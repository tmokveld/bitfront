//! Packed trials with free query ends. Neither a whole-query mask
//! nor the price on a single intermediate row can rule out a hit.

use super::score::{BATCH, Ring};
use super::{Answer, Border, Fees, Flat, H, Lane, Place, Range, STRIP, State, Table, Tile,
            divide, kernel, lanes};
use crate::graph::clipped::{End, Region};
use crate::graph::trace::Cursor;
use std::array::from_fn;
use wide::{bytemuck::cast, u16x8 as V};

mod similarity;

const TOP: u16 = u16::MAX;

// A positive common unit preserves every price comparison, including
// zero resets and ties. Only the trial works in smaller units. Leave
// the threshold in the caller's units and convert the winning value back
// before any cutoff decision. A refused trial still has the original job.
pub(in crate::graph) fn units<const N: usize, const LOCAL: bool>(
    mut job: Region<'_, N, LOCAL>,
) -> (Region<'_, N, LOCAL>, usize) {
    use crate::affine::gcd;
    let p = &mut job.prices;
    if p.mismatch == 1 || p.extend.contains(&1) { return (job, 1); }
    let mut unit = gcd(p.mismatch as usize, job.reward as usize);
    for f in 0..N {
        // The first byte can exceed usize::MAX, the original fees cannot.
        let open = (p.first[f] - p.extend[f]) as usize;
        unit = gcd(unit, gcd(open, p.extend[f] as usize));
    }
    if unit > 1 {
        let d = unit as u128;
        job.reward /= d;
        p.mismatch /= d;
        for f in 0..N { p.first[f] /= d; p.extend[f] /= d; }
    }
    (job, unit)
}

pub(in crate::graph) fn eligible<const N: usize, const LOCAL: bool>(job: Region<'_, N, LOCAL>) -> bool {
    let (m, w) = (job.query.len(), job.dag.width());
    if m < 24 || w < 16 { return false; }
    let Some(fees) = Fees::<u16, N>::new(job.prices) else { return false };
    if LOCAL {
        // Avoid a likely retry. In any case, test for actual
        // saturation before interpreting the result.
        job.reward * (m.min(w - 1) as u128) < u128::from(TOP)
    } else {
        fees.limit().is_some()
    }
}

pub(in crate::graph) fn attempt<const N: usize, const F: usize, const LOCAL: bool>(
    job: Region<'_, N, LOCAL>, unit: usize, trace: bool, cache: &mut Vec<State<u16, F>>,
) -> Option<Answer> {
    let Region { dag, query, prices, .. } = job;
    let m = query.len();
    if m == 0 || job.reward > u128::from(TOP) { return None; }
    let fees = Fees::<u16, N>::new(prices)?;
    let limit = if LOCAL { usize::from(TOP - 1) } else { fees.limit()? };
    let width = dag.width();
    if !trace {
        let ring = Ring::new(dag.reach(), width, BATCH);
        let value = score(job, fees, ring, cache)?;
        if value > limit as u128 { return None; }
        return Some(Answer { score: (value as usize).checked_mul(unit)?, hit: None });
    }
    let groups = (m.isqrt() / STRIP).max(1);
    let saved = m.div_ceil(groups * STRIP);
    let states = width.checked_mul(saved + groups - 1)?;
    let mut spill = Vec::new();
    let (borders, tiles) = divide(cache, &mut spill, states, width.checked_mul(groups)).ok()?;
    let mut end = initial(job, fees, &mut borders[..width]);
    let mut table = Table {
        dag, query, fees, envelope: None, spans: Vec::new(), limit, groups, saved, pitch: width, borders, tiles,
    };
    let count = m.div_ceil(STRIP);
    for j in 0..count {
        table.region(job, j, j + 1 < count, Some(&mut end));
    }
    if end.value > limit as u128 { return None; }
    let score = (end.value as usize).checked_mul(unit)?;
    end.value = score as u128;
    if end.accept::<LOCAL>(job.limit).ok()?.is_none() {
        return Some(Answer { score, hit: None });
    }
    let mut cursor = Cursor::new(end.row, score, end.rank);
    // The winner can precede the final slab. Only that final slab
    // is still intact. A boundary row belongs to the strip above.
    let last = end.row.saturating_sub(1) / STRIP;
    'slabs: for slab in (0..=last / groups).rev() {
        let start = slab * groups;
        let stop = (last + 1).min(start + groups);
        if slab + 1 != saved {
            for j in start..stop { table.region(job, j, j + 1 < stop, None); }
        }
        for j in (start..stop).rev() {
            let layer = table.layer(j, width);
            let from = j * STRIP;
            let part = &table.part(j)[..STRIP.min(end.row - from)];
            if cursor.clipped::<LOCAL, _>(prices, job.reward, dag, from, part, |i| layer.row(i)).ok()? {
                break 'slabs;
            }
        }
    }
    Some(Answer { score, hit: Some(cursor.placement(dag, end.rank)) })
}

fn initial<const N: usize, const F: usize, const LOCAL: bool>(
    job: Region<'_, N, LOCAL>, fees: Fees<u16, N>, row: &mut [State<u16, F>],
) -> End {
    let mut end = End::new::<LOCAL>();
    if LOCAL {
        row.fill([0; F]);
    } else {
        fees.seeded(job.dag, row, |v| job.cuts[v].prefix <= job.free.graph_prefix);
        if job.query.len() == job.free.query_suffix {
            for &v in job.dag.incoming(job.dag.width()) {
                end.offer::<false>(job.dag, 0, v, u128::from(row[v][H]));
            }
        }
    }
    end
}

fn save<const F: usize>(row: &mut [State<u16, F>], tiles: &[Tile<u16, F>]) {
    for (cell, tile) in row.iter_mut().zip(tiles) {
        *cell = from_fn(|f| tile[f][STRIP - 1]);
    }
}

fn score<const N: usize, const F: usize, const LOCAL: bool>(
    job: Region<'_, N, LOCAL>, fees: Fees<u16, N>, ring: Ring, cache: &mut Vec<State<u16, F>>,
) -> Option<u128> {
    let width = job.dag.width();
    let mut spill = Vec::new();
    let (border, tiles) = divide(cache, &mut spill, width, Some(ring.tiles)).ok()?;
    let mut end = initial(job, fees, border);
    for (j, part) in job.query.chunks(STRIP).enumerate() {
        let block = Block::new(job, fees, j, part);
        let mut retire = |v, row: &mut [State<u16, F>], tiles: &[Tile<u16, F>]| {
            block.scan::<false, F>(&mut end, v, tiles);
            if block.from + block.len < job.query.len() { save(row, tiles); }
        };
        if ring.turns() {
            ring.visit(0..width, border, tiles, |place, ranks, border, tiles| {
                block.fill(border, tiles, place, ranks);
            }, retire);
        } else {
            block.fill(border, tiles, Flat(0), 0..width);
            retire(0, border, tiles);
        }
    }
    Some(end.value)
}

impl<const N: usize, const F: usize> Table<'_, u16, N, F> {
    fn region<const LOCAL: bool>(
        &mut self, job: Region<'_, N, LOCAL>, j: usize, keep: bool, end: Option<&mut End>,
    ) {
        let w = self.pitch;
        let block = Block::new(job, self.fees, j, self.part(j));
        let next = self.offset(j + 1);
        let border = &self.borders[self.offset(j)..][..w];
        let tiles = &mut self.tiles[(j % self.groups) * w..][..w];
        block.fill(border, tiles, Flat(0), 0..w);
        if let Some(end) = end { block.scan::<true, F>(end, 0, tiles); }
        if keep {
            save(&mut self.borders[next..][..w], tiles);
        }
    }
}

struct Block<'a, const N: usize, const LOCAL: bool> {
    job: Region<'a, N, LOCAL>,
    fees: Fees<u16, N>,
    from: usize,
    len: usize,
    letters: [u16; STRIP],
}

impl<'a, const N: usize, const LOCAL: bool> Block<'a, N, LOCAL> {
    fn new(job: Region<'a, N, LOCAL>, fees: Fees<u16, N>, j: usize, part: &[u8]) -> Self {
        Self { job, fees, from: j * STRIP, len: part.len(), letters: lanes(part) }
    }

    fn fill<const F: usize, P: Place>(
        &self, cells: &[State<u16, F>], tiles: &mut [Tile<u16, F>], place: P, mut ranks: Range<usize>,
    ) {
        let border = Border { first: 0, cells };
        let dag = self.job.dag;
        if LOCAL {
            similarity::fill(self, border, tiles, place, ranks);
        } else {
            let free = self.job.free.query_prefix.saturating_sub(self.from).min(STRIP);
            if ranks.start == 0 && free != 0 {
                tiles[0] = kernel::source(self.fees, cells[0], free);
                ranks.start = 1;
            }
            u16::fill(self.fees, dag, &self.letters, border, tiles, place, ranks);
        }
    }

    // The final strip can have padding, including literal zero
    // matches. Only its live prefix can supply an answer or retry.
    fn scan<const TRACE: bool, const F: usize>(&self, end: &mut End, rank: usize, tiles: &[Tile<u16, F>]) {
        let job = self.job;
        if LOCAL {
            for (k, tile) in tiles.iter().enumerate() {
                let h = &tile[H][..self.len];
                let high = if self.len == STRIP {
                    let values: [V; STRIP / 8] = cast(tile[H]);
                    values.into_iter().reduce(V::max).unwrap().reduce_max()
                } else {
                    *h.iter().max().unwrap()
                };
                if !TRACE {
                    end.value = end.value.max(u128::from(high));
                } else if high != 0 && u128::from(high) >= end.value {
                    let first = h.iter().position(|&x| x == high).unwrap();
                    end.offer::<true>(job.dag, self.from + first + 1, rank + k, u128::from(high));
                }
            }
            return;
        }
        let m = job.query.len();
        let earliest = m - job.free.query_suffix;
        if self.from + self.len < earliest { return; }
        for (k, tile) in tiles.iter().enumerate() {
            let v = rank + k;
            let suffix = job.cuts[v].suffix;
            // An earlier row needs a direct sink edge (suffix 0).
            let start = if suffix == 0 {
                earliest.saturating_sub(self.from + 1)
            } else if self.from + self.len == m && suffix <= job.free.graph_suffix {
                self.len - 1
            } else {
                continue;
            };
            for (i, &price) in tile[H][..self.len].iter().enumerate().skip(start) {
                let value = u128::from(price);
                if TRACE {
                    end.offer::<false>(job.dag, self.from + i + 1, v, value);
                } else {
                    end.value = end.value.min(value);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests;
