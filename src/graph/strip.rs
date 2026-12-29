//! One-line global alignment in query strips. Read a narrow computation
//! only on a strict hit. A failed trial never decides a cutoff miss.

use super::scalar::{KEEP_BYTES, Row};
use super::{Aligner, Alignment, Cell, Dag, Ends, Error, Prices, reserved, trace::Cursor};
use std::ops::Range;
use wide::bytemuck::{Pod, cast_slice_mut};

mod envelope;
mod kernel;
#[cfg(test)]
pub(super) mod tests;
use envelope::Envelope;

const STRIP: usize = 64;
const H: usize = 0;
const I: usize = 1;
const D: usize = 2;
type State<T> = [T; 3];
type Tile<T> = [[T; STRIP]; 3];

trait Lane: Pod + Default + Ord + Into<usize> + TryFrom<u128> {
    const LANES: usize;
    const TOP: Self;
    fn add(self, fee: Self) -> Self;
    fn fill(
        c: Fees<Self>, dag: &Dag, part: &[u8], border: Border<'_, Self>,
        tiles: &mut [Tile<Self>], span: Range<usize>,
    );
}

#[derive(Clone, Copy)]
struct Fees<T> {
    first: T,
    extend: T,
    mismatch: T,
}

impl<T: Lane> Fees<T> {
    fn new(p: Prices) -> Option<Self> {
        Some(Self {
            first: p.first[0].try_into().ok()?,
            extend: p.extend[0].try_into().ok()?,
            mismatch: p.mismatch.try_into().ok()?,
        })
    }

    // Saturation followed by subtraction can leave a value as low
    // as TOP - (LANES - 1) * extend. Never accept even equality there.
    fn limit(self) -> Option<usize> {
        T::TOP.into().checked_sub((T::LANES - 1) * self.extend.into() + 1)
    }

    fn gap(self, best: T, open: T) -> T {
        best.add(self.first).min(open.add(self.extend))
    }

    fn start(self, dag: &Dag, row: &mut [State<T>]) {
        row[0] = [T::default(), T::TOP, T::TOP];
        for v in 1..dag.width() {
            let cost = dag.incoming(v).iter().map(|&p| self.gap(row[p][H], row[p][D])).min().unwrap();
            row[v] = [cost, T::TOP, cost];
        }
    }
}

// Save only the ranks filled by the preceding strip. The very first
// border covers every rank. A diagonal can enter a strip from outside
// its span, so look it up in the border's own coordinate system.
#[derive(Default, Clone, Copy)]
struct Border<'a, T> {
    first: usize,
    cells: &'a [State<T>],
}

impl<T: Lane> Border<'_, T> {
    fn at(self, v: usize) -> State<T> {
        v.checked_sub(self.first).and_then(|i| self.cells.get(i)).copied().unwrap_or([T::TOP; 3])
    }
}

#[derive(Default, Clone, Copy)]
struct Layer<'a, T> {
    border: Border<'a, T>,
    tiles: &'a [Tile<T>],
    lo: usize,
    hi: usize,
    row: usize,
}

impl<T> Layer<'_, T> {
    fn row(self, row: usize) -> Self { Self { row, ..self } }
}

impl<T: Lane> Row for Layer<'_, T> {
    fn at(self, v: usize) -> Cell {
        let [h, i, d] = if self.row == 0 {
            self.border.at(v)
        } else if (self.lo..self.hi).contains(&v) {
            std::array::from_fn(|field| self.tiles[v - self.lo][field][self.row - 1])
        } else {
            return Cell::DEAD;
        };
        Cell { best: h.into() as u128, insert: [i.into() as u128], delete: [d.into() as u128] }
    }
}

struct Table<'a, T> {
    dag: &'a Dag,
    query: &'a [u8],
    fees: Fees<T>,
    envelope: Option<Envelope>,
    limit: usize,
    // Save a complete border at the start of every slab. A single
    // slab holds all intermediate borders and tiles. Score only needs
    // one rolling border and one strip, independent of query length.
    groups: usize,
    saved: usize,
    pitch: usize,
    borders: &'a mut [State<T>],
    tiles: &'a mut [Tile<T>],
}

impl<T: Lane> Table<'_, T> {
    // Border zero has full width. The others share the maximum
    // active width. Score-only calls overwrite the initial border.
    fn offset(&self, j: usize) -> usize {
        if self.saved == 0 || j == 0 { return 0; }
        let local = j % self.groups;
        let index = if local == 0 { j / self.groups } else { self.saved + local - 1 };
        self.dag.width() + (index - 1) * self.pitch
    }

    fn border<'a>(&self, cells: &'a [State<T>], j: usize, end: usize) -> Border<'a, T> {
        let prev = if j == 0 { 0..self.dag.width() } else { self.span(j - 1, end) };
        Border { first: prev.start, cells: &cells[self.offset(j)..][..prev.len()] }
    }

    fn span(&self, j: usize, end: usize) -> Range<usize> {
        let Some(mask) = &self.envelope else { return 0..end };
        let mut ranks = mask.span(j * STRIP + 1, self.query.len().min((j + 1) * STRIP));
        ranks.end = ranks.end.min(end);
        ranks
    }

    fn part(&self, j: usize) -> &[u8] {
        &self.query[j * STRIP..self.query.len().min((j + 1) * STRIP)]
    }

    fn layer(&self, j: usize, end: usize) -> Layer<'_, T> {
        let span = self.span(j, end);
        Layer {
            border: self.border(self.borders, j, end),
            tiles: &self.tiles[(j % self.groups) * self.pitch..][..span.len()],
            lo: span.start, hi: span.end, row: self.part(j).len(),
        }
    }

    fn fill(&mut self, j: usize, end: usize, save: bool) -> bool {
        let span = self.span(j, end);
        if span.is_empty() { return false; }
        let part = &self.query[j * STRIP..self.query.len().min((j + 1) * STRIP)];
        let next = self.offset(j + 1);
        let border = self.border(self.borders, j, end);
        let tiles = &mut self.tiles[(j % self.groups) * self.pitch..][..span.len()];
        T::fill(self.fees, self.dag, part, border, tiles, span);
        if !save { return true; }
        let row = &mut self.borders[next..][..tiles.len()];
        let mut best = T::TOP;
        for (cell, tile) in row.iter_mut().zip(tiles) {
            *cell = std::array::from_fn(|field| tile[field][STRIP - 1]);
            best = best.min(cell[H]);
        }
        // Every complete walk passes through this query row.
        best.into() <= self.limit
    }

    fn solve(&mut self, prices: Prices, path: Option<usize>) -> Result<Option<Answer>, Error> {
        let width = self.dag.width();
        let count = self.query.len().div_ceil(STRIP);
        self.fees.start(self.dag, &mut self.borders[..width]);
        for j in 0..count {
            if !self.fill(j, width, j + 1 < count) { return Ok(None); }
        }
        let last = self.layer(count - 1, width);
        let Some((score, rank)) = Ends::Global.finish(self.dag, last, self.limit) else {
            return Ok(None);
        };
        if path.is_none_or(|k| score > k) {
            return Ok(Some(Answer { score, hit: None }));
        }
        let mut cursor = Cursor::for_strip(self.query.len(), score, rank);
        for slab in (0..self.saved).rev() {
            let first = slab * self.groups;
            let stop = count.min(first + self.groups);
            // Reuse the final slab. On refill a predecessor never lies
            // after its destination. This also covers all tie tests.
            let mut end = width;
            if stop < count {
                end = cursor.rank() + 1;
                for j in first..stop {
                    if !self.fill(j, end, j + 1 < stop) { return Ok(None); }
                }
            }
            for j in (first..stop).rev() {
                let layer = self.layer(j, end);
                cursor.trace(prices, self.dag, self.part(j), j == 0, |row| layer.row(row))?;
            }
        }
        Ok(Some(Answer { score, hit: Some(cursor.finish()) }))
    }
}

pub(super) struct Answer {
    pub score: usize,
    pub hit: Option<Alignment>,
}

// A byte solve and its word retry share this backing allocation. Grow
// with slack only on repeated small increases. A refusal to allocate
// extra capacity must not prevent an exact reservation.
fn storage<'a>(
    cache: &'a mut Vec<State<u16>>, spill: &'a mut Vec<State<u16>>, words: usize,
) -> Result<&'a mut [State<u16>], Error> {
    let max = KEEP_BYTES / size_of::<State<u16>>();
    let buffer = if words <= max { cache } else { spill };
    if buffer.capacity() < words {
        let old = buffer.capacity();
        let room = (old + old / 4).min(max).max(words);
        *buffer = Vec::new();
        if room == words || buffer.try_reserve_exact(room).is_err() {
            buffer.try_reserve_exact(words)?;
        }
    }
    if buffer.len() < words { buffer.resize(words, [0; 3]); }
    Ok(&mut buffer[..words])
}

fn attempt<T: Lane>(
    prices: Prices, dag: &Dag, query: &[u8], path: Option<usize>, budget: Option<usize>,
    cache: &mut Vec<State<u16>>,
) -> Result<Option<Answer>, Error> {
    let Some(fees) = Fees::<T>::new(prices) else { return Ok(None) };
    let Some(mut limit) = fees.limit() else { return Ok(None) };
    let m = query.len();
    let mut envelope = None;
    if let Some(k) = budget {
        limit = limit.min(k);
        envelope = Envelope::new(dag, m, limit / fees.extend.into())?;
        if envelope.is_none() { return Ok(None); }
    }

    let (groups, saved) = if path.is_some() {
        let groups = (m.isqrt() / STRIP).max(1);
        (groups, m.div_ceil(groups * STRIP))
    } else { (1, 0) };
    // The same rank spans drive both sizing and filling. Replaying a
    // prefix can shorten them but cannot enlarge them.
    let pitch = envelope.as_ref().map_or(dag.width(), |mask| {
        (0..m.div_ceil(STRIP)).map(|j| {
            mask.span(j * STRIP + 1, m.min((j + 1) * STRIP)).len()
        }).max().unwrap_or(0)
    });
    let rows = saved.saturating_sub(1) + (groups - 1);
    let count = pitch.checked_mul(rows + groups * STRIP)
        .and_then(|n| n.checked_add(dag.width())).ok_or(Error::InputTooLong)?;
    // Only byte and word lanes. The backing array has alignment for
    // both. All offsets fit once the combined reservation succeeds.
    let words = count.checked_mul(size_of::<T>()).ok_or(Error::InputTooLong)?.div_ceil(2);
    let mut spill = Vec::new();
    let buffer = storage(cache, &mut spill, words)?;
    let cells: &mut [State<T>] = cast_slice_mut(buffer);
    let (borders, tiles) = cells[..count].split_at_mut(dag.width() + rows * pitch);
    Table {
        dag, query, fees, envelope, limit, groups, saved, pitch, borders, tiles: cast_slice_mut(tiles),
    }.solve(prices, path)
}

pub(super) fn eligible(p: Prices, dag: &Dag, m: usize) -> bool {
    m >= 24 && dag.width() >= 16 && Fees::<u16>::new(p).and_then(Fees::limit).is_some()
}

// A path limit requests traceback only for a qualifying hit. No limit
// here means score only. Outliers drop before the next attempt.
pub(super) fn solve(a: &mut Aligner, dag: &Dag, q: &[u8], path: Option<usize>) -> Option<Answer> {
    let p = a.prices;
    let try_strips = eligible(p, dag, q.len());
    #[cfg(test)]
    let try_strips = {
        let selected = try_strips || !q.is_empty() && a.control.force == super::adaptive::Force::Strips;
        a.control.last.strips = selected;
        selected
    };
    if !try_strips { return None; }
    a.scratch = Vec::new();
    let trial = if q.len() < 2048 {
        let budget = (q.len() >= 128).then_some(usize::MAX);
        attempt::<u8>(p, dag, q, path, budget, &mut a.packed)
    } else {
        attempt::<u16>(p, dag, q, path, Some(q.len() / 8), &mut a.packed)
    };
    trial.ok().flatten().or_else(|| {
        attempt::<u16>(p, dag, q, path, None, &mut a.packed).ok().flatten()
    })
}
