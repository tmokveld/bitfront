//! Packed affine alignment in query strips. Read a narrow computation
//! only on a strict hit. A failed trial never decides a cutoff miss.

use super::scalar::{KEEP_BYTES, Row};
use super::{Cell, Dag, Ends, Error, Prices, adaptive::{Answer, Request}, reserved, trace::Cursor};
use std::ops::Range;
use wide::bytemuck::{Pod, cast_slice_mut};

mod envelope;
mod kernel;
mod score;
#[cfg(test)]
pub(super) mod tests;
use envelope::Envelope;

const STRIP: usize = 64;
const H: usize = 0;
const I: usize = 1;
const D: usize = 2;
type State<T, const F: usize = 3> = [T; F];
type Tile<T, const F: usize = 3> = [[T; STRIP]; F];

trait Lane: Pod + Default + Ord + Into<usize> + From<u8> + TryFrom<u128> {
    const LANES: usize;
    const TOP: Self;
    fn add(self, fee: Self) -> Self;
    // Fill these ranks in order. No path enters from below rank lo.
    fn fill<const N: usize, const F: usize, P: Place>(
        c: Fees<Self, N>, dag: &Dag, part: &[Self; STRIP], border: Border<'_, Self, F>,
        tiles: &mut [Tile<Self, F>], place: P, lo: usize, ranks: Range<usize>,
    );
}

// One query byte per lane. A partial strip has no outgoing border. No
// live lane depends on a later (possibly padded) byte.
fn lanes<T: Lane>(part: &[u8]) -> [T; STRIP] {
    std::array::from_fn(|i| part.get(i).copied().unwrap_or(0).into())
}

// Where the tile of each rank is stored.
trait Place: Copy {
    fn of(self, rank: usize) -> usize;
}

// Traceback reads every tile of a strip, starting at this rank.
#[derive(Clone, Copy)]
struct Flat(usize);

impl Place for Flat {
    #[inline(always)]
    fn of(self, rank: usize) -> usize { rank - self.0 }
}

#[derive(Clone, Copy)]
struct Fees<T, const N: usize = 1> {
    first: [T; N],
    extend: [T; N],
    mismatch: T,
}

impl<T: Lane, const N: usize> Fees<T, N> {
    fn new(p: Prices<N>) -> Option<Self> {
        let mut first = [T::default(); N];
        let mut extend = first;
        for f in 0..N {
            first[f] = p.first[f].try_into().ok()?;
            extend[f] = p.extend[f].try_into().ok()?;
        }
        Some(Self { first, extend, mismatch: p.mismatch.try_into().ok()? })
    }

    // Saturation followed by subtraction can leave a value as low
    // as TOP - (LANES - 1) * extend. Leave room on every line.
    fn limit(self) -> Option<usize> {
        let slope = self.extend.into_iter().max()?.into();
        T::TOP.into().checked_sub((T::LANES - 1) * slope + 1)
    }

    fn gap(self, f: usize, best: T, open: T) -> T {
        best.add(self.first[f]).min(open.add(self.extend[f]))
    }

    fn start<const F: usize>(self, ends: Ends, dag: &Dag, row: &mut [State<T, F>]) {
        let mut origin = [T::TOP; F];
        origin[H] = T::default();
        if !ends.anchored() {
            row.fill(origin);
            return;
        }
        row[0] = origin;
        for v in 1..dag.width() {
            let mut prices = [T::TOP; F];
            for f in 0..N {
                let d = D + 2 * f;
                let cost = dag.incoming(v).iter().map(|&p| self.gap(f, row[p][H], row[p][d])).min().unwrap();
                prices[d] = cost;
                prices[H] = prices[H].min(cost);
            }
            row[v] = prices;
        }
    }
}

// Save only the ranks filled by the preceding strip. The very first
// border covers every rank. A diagonal can enter a strip from outside
// its span, so look it up in the border's own coordinate system.
#[derive(Default, Clone, Copy)]
struct Border<'a, T, const F: usize> {
    first: usize,
    cells: &'a [State<T, F>],
}

impl<T: Lane, const F: usize> Border<'_, T, F> {
    fn at(self, v: usize) -> State<T, F> {
        v.checked_sub(self.first).and_then(|i| self.cells.get(i)).copied().unwrap_or([T::TOP; F])
    }
}

#[derive(Default, Clone, Copy)]
struct Layer<'a, T, const F: usize> {
    border: Border<'a, T, F>,
    tiles: &'a [Tile<T, F>],
    lo: usize,
    hi: usize,
    row: usize,
}

impl<T, const F: usize> Layer<'_, T, F> {
    fn row(self, row: usize) -> Self { Self { row, ..self } }
}

impl<T: Lane, const N: usize, const F: usize> Row<N> for Layer<'_, T, F> {
    fn at(self, v: usize) -> Cell<N> {
        let state = if self.row == 0 {
            self.border.at(v)
        } else if (self.lo..self.hi).contains(&v) {
            std::array::from_fn(|field| self.tiles[v - self.lo][field][self.row - 1])
        } else {
            return Cell::DEAD;
        };
        Cell {
            best: state[H].into() as u128,
            insert: std::array::from_fn(|f| state[I + 2 * f].into() as u128),
            delete: std::array::from_fn(|f| state[D + 2 * f].into() as u128),
        }
    }
}

struct Table<'a, T, const N: usize, const F: usize> {
    dag: &'a Dag,
    query: &'a [u8],
    fees: Fees<T, N>,
    envelope: Option<Envelope>,
    limit: usize,
    // Save a complete border at the start of every slab. A single
    // slab holds all intermediate borders and tiles.
    groups: usize,
    saved: usize,
    pitch: usize,
    borders: &'a mut [State<T, F>],
    tiles: &'a mut [Tile<T, F>],
}

impl<T: Lane, const N: usize, const F: usize> Table<'_, T, N, F> {
    // Border zero has full width. The others share the maximum
    // active width.
    fn offset(&self, j: usize) -> usize {
        if j == 0 { return 0; }
        let local = j % self.groups;
        let index = if local == 0 { j / self.groups } else { self.saved + local - 1 };
        self.dag.width() + (index - 1) * self.pitch
    }

    fn border<'a>(&self, cells: &'a [State<T, F>], j: usize, end: usize) -> Border<'a, T, F> {
        let prev = if j == 0 { 0..self.dag.width() } else { self.span(j - 1, end) };
        Border { first: prev.start, cells: &cells[self.offset(j)..][..prev.len()] }
    }

    fn span(&self, j: usize, end: usize) -> Range<usize> {
        let Some(mask) = &self.envelope else { return 0..end };
        let mut ranks = mask.strip(j, self.query.len());
        ranks.end = ranks.end.min(end);
        ranks
    }

    fn part(&self, j: usize) -> &[u8] {
        &self.query[j * STRIP..self.query.len().min((j + 1) * STRIP)]
    }

    fn layer(&self, j: usize, end: usize) -> Layer<'_, T, F> {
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
        T::fill(self.fees, self.dag, &lanes(part), border, tiles, Flat(span.start), span.start, span);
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

    fn solve(&mut self, ends: Ends, prices: Prices<N>, cutoff: usize) -> Result<Option<Answer>, Error> {
        let width = self.dag.width();
        let count = self.query.len().div_ceil(STRIP);
        self.fees.start(ends, self.dag, &mut self.borders[..width]);
        for j in 0..count {
            if !self.fill(j, width, j + 1 < count) { return Ok(None); }
        }
        let last = if count == 0 {
            Layer { border: self.border(self.borders, 0, width), ..Default::default() }
        } else { self.layer(count - 1, width) };
        let Some((score, rank)) = ends.finish::<N>(self.dag, last, self.limit) else {
            return Ok(None);
        };
        if score > cutoff { return Ok(Some(Answer { score, hit: None })); }
        let mut cursor = Cursor::for_compact(self.query.len(), score, rank);
        if count == 0 {
            cursor.trace(prices, self.dag, &[], ends.anchored(), |_| last)?;
        }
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
                cursor.trace(prices, self.dag, self.part(j), j == 0 && ends.anchored(), |row| layer.row(row))?;
            }
        }
        Ok(Some(Answer { score, hit: Some(cursor.placement(self.dag, rank)) }))
    }
}

// A byte solve and its word retry share this backing allocation. Grow
// with slack only on repeated small increases. A refusal to allocate
// extra capacity must not prevent an exact reservation.
fn storage<'a, const F: usize>(
    cache: &'a mut Vec<State<u16, F>>, spill: &'a mut Vec<State<u16, F>>, words: usize,
) -> Result<&'a mut [State<u16, F>], Error> {
    let max = KEEP_BYTES / size_of::<State<u16, F>>();
    let buffer = if words <= max { cache } else { spill };
    if buffer.capacity() < words {
        let old = buffer.capacity();
        let room = (old + old / 4).min(max).max(words);
        *buffer = Vec::new();
        if room == words || buffer.try_reserve_exact(room).is_err() {
            buffer.try_reserve_exact(words)?;
        }
    }
    if buffer.len() < words { buffer.resize(words, [0; F]); }
    Ok(&mut buffer[..words])
}

fn attempt<T: Lane, const N: usize, const F: usize>(
    req: Request<'_, N>, path: Option<usize>, budget: Option<usize>,
    cache: &mut Vec<State<u16, F>>,
) -> Result<Option<Answer>, Error> {
    let Request { prices, dag, query, ends, .. } = req;
    let Some(fees) = Fees::<T, N>::new(prices) else { return Ok(None) };
    let Some(mut limit) = fees.limit() else { return Ok(None) };
    let m = query.len();
    let mut envelope = None;
    if let Some(k) = budget {
        debug_assert!(N == 1 && ends == Ends::Global);
        limit = limit.min(k);
        envelope = Envelope::new(dag, m, limit / fees.extend[0].into())?;
        if envelope.is_none() { return Ok(None); }
    }

    // The same rank spans drive both sizing and filling. Replaying a
    // prefix can shorten them but cannot enlarge them.
    let pitch = envelope.as_ref().map_or(dag.width(), |mask| {
        (0..m.div_ceil(STRIP)).map(|j| mask.strip(j, m).len()).max().unwrap_or(0)
    });
    let Some(cutoff) = path else {
        let score = score::solve(req, fees, envelope, limit, score::Ring::new(dag.reach(), pitch, score::BATCH), cache)?;
        return Ok(score.map(|score| Answer { score, hit: None }));
    };
    let groups = (m.isqrt() / STRIP).max(1);
    let saved = m.div_ceil(groups * STRIP);
    let rows = saved.saturating_sub(1) + (groups - 1);
    let states = pitch.checked_mul(rows).and_then(|n| n.checked_add(dag.width())).ok_or(Error::InputTooLong)?;
    let mut spill = Vec::new();
    let (borders, tiles) = divide(cache, &mut spill, states, pitch.checked_mul(groups))?;
    Table {
        dag, query, fees, envelope, limit, groups, saved, pitch, borders, tiles,
    }.solve(ends, prices, cutoff)
}

// Only byte and word lanes. The backing array has alignment for both.
// All offsets fit once the combined reservation succeeds.
fn divide<'a, T: Lane, const F: usize>(
    cache: &'a mut Vec<State<u16, F>>, spill: &'a mut Vec<State<u16, F>>, states: usize, tiles: Option<usize>,
) -> Result<(&'a mut [State<T, F>], &'a mut [Tile<T, F>]), Error> {
    let count = tiles.and_then(|n| n.checked_mul(STRIP)).and_then(|n| n.checked_add(states));
    let words = count.and_then(|n| n.checked_mul(size_of::<T>())).ok_or(Error::InputTooLong)?.div_ceil(2);
    let data: &mut [T] = cast_slice_mut(storage(cache, spill, words)?.as_flattened_mut());
    let (borders, rest) = data.split_at_mut(states * F);
    let tiles = rest.as_chunks_mut::<STRIP>().0.as_chunks_mut::<F>().0;
    Ok((borders.as_chunks_mut::<F>().0, tiles))
}

pub(super) fn eligible<const N: usize>(p: Prices<N>, dag: &Dag, m: usize) -> bool {
    m >= 24 && dag.width() >= 16 && Fees::<u16, N>::new(p).and_then(Fees::limit).is_some()
}

// A path limit requests traceback only for a qualifying hit. No limit
// here means score only. Outliers drop before the next attempt.
pub(super) fn solve<const N: usize, const F: usize>(
    req: Request<'_, N>, trace: bool, cache: &mut Vec<State<u16, F>>,
) -> Option<Answer> {
    let path = trace.then_some(req.cutoff);
    let m = req.query.len();
    // Only a one-line global trial can use the suffix envelope. Free
    // cuts and two-line prices use the complete topological span.
    let masked = req.ends == Ends::Global && N == 1;
    let trial = if masked && m >= 2048 {
        attempt::<u16, N, F>(req, path, Some(m / 8), cache)
    } else if masked || m < 128 {
        let budget = (masked && m >= 128).then_some(usize::MAX);
        attempt::<u8, N, F>(req, path, budget, cache)
    } else { Ok(None) };
    trial.ok().flatten().or_else(|| {
        attempt::<u16, N, F>(req, path, None, cache).ok().flatten()
    })
}
