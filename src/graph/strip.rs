//! Packed affine alignment in query strips. Read a narrow computation
//! only on a strict hit. A failed trial never decides a cutoff miss.

use super::scalar::{KEEP_BYTES, Row};
use super::{Cell, Dag, Ends, Error, Prices, adaptive::{Answer, Request}, reserved, trace::Cursor};
use std::ops::Range;
use wide::bytemuck::{Pod, cast_slice_mut};

mod envelope;
mod kernel;
mod progress;
pub(super) mod region;
mod score;
mod seed;
#[cfg(test)]
pub(super) mod tests;
use envelope::{Envelope, Lengths};
use progress::Progress;
pub(super) use seed::WordGroup;

const STRIP: usize = 64;
const H: usize = 0;
const I: usize = 1;
const D: usize = 2;
type State<T, const F: usize = 3> = [T; F];
type Tile<T, const F: usize = 3> = [[T; STRIP]; F];
type Storage<'a, T, const F: usize> = (&'a mut [State<T, F>], &'a mut [Tile<T, F>]);

trait Lane: Pod + Default + Ord + Into<usize> + From<u8> + TryFrom<u128> {
    const LANES: usize;
    const TOP: Self;
    fn add(self, fee: Self) -> Self;
    // Fill these ranks in order. Within this strip, ignore predecessors
    // below place.first(). They can still contribute on the border.
    fn fill<const N: usize, const F: usize, P: Place>(
        c: Fees<Self, N>, dag: &Dag, part: &[Self; STRIP], border: Border<'_, Self, F>,
        tiles: &mut [Tile<Self, F>], place: P, ranks: Range<usize>,
    );
}

// One query byte per lane. A partial strip has no outgoing border. No
// live lane depends on a later (possibly padded) byte.
fn lanes<T: Lane>(part: &[u8]) -> [T; STRIP] {
    std::array::from_fn(|i| part.get(i).copied().unwrap_or(0).into())
}

// Where the tile of each rank is stored.
trait Place: Copy {
    // The first rank of the strip, even when filling a later batch.
    fn first(self) -> usize;
    fn of(self, rank: usize) -> usize;
}

// Traceback reads every tile of a strip, starting at this rank.
#[derive(Clone, Copy)]
struct Flat(usize);

impl Place for Flat {
    fn first(self) -> usize { self.0 }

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
        self.seeded(dag, row, |_| false);
    }

    // Free graph prefixes have a closed zero and no paid offers.
    fn seeded<const F: usize>(self, dag: &Dag, row: &mut [State<T, F>], free: impl Fn(usize) -> bool) {
        let mut origin = [T::TOP; F];
        origin[H] = T::default();
        row[0] = origin;
        for v in 1..dag.width() {
            if free(v) { row[v] = origin; continue; }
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
    envelope: Option<Envelope<'a>>,
    // Only a moving band needs to remember its forward choices.
    spans: Vec<Range<usize>>,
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
        let mut ranks = self.spans.get(j).cloned().unwrap_or_else(|| mask.strip(j, self.query.len()));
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
        T::fill(self.fees, self.dag, &lanes(part), border, tiles, Flat(span.start), span);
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
        let moving = self.envelope.filter(|mask| mask.changes());
        if let Some(mask) = moving {
            self.spans = reserved(count)?;
            if count != 0 { self.spans.push(mask.strip(0, self.query.len())); }
        }
        self.fees.start(ends, self.dag, &mut self.borders[..width]);
        for j in 0..count {
            if !self.fill(j, width, j + 1 < count) { return Ok(None); }
            if let Some(mask) = moving && j + 1 < count {
                let row = self.border(self.borders, j + 1, width);
                self.spans.push(mask.next(j + 1, self.query.len(), row));
            }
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
                    // We already found an end. A failed replay cannot
                    // certify that this part of a split trial is empty.
                    if !self.fill(j, end, j + 1 < stop) { return Err(Error::InputTooLong); }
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

// The masks of a trial must keep every walk within the limit.
// For separate fills each such walk must fit in one whole mask.
#[derive(Clone, Copy)]
struct Trial<'a> {
    limit: usize,
    mask: Option<Envelope<'a>>,
}

impl Trial<'_> {
    const FULL: Self = Self { limit: usize::MAX, mask: None };
}

fn layout<T: Lane, const N: usize>(
    req: Request<'_, N>, trial: Trial<'_>,
) -> Option<(Fees<T, N>, usize, usize)> {
    let Request { prices, dag, query, .. } = req;
    let fees = Fees::<T, N>::new(prices)?;
    let limit = fees.limit()?;
    let limit = limit.min(trial.limit);
    let envelope = trial.mask;
    let m = query.len();

    // Moving the band or replaying a prefix can only shorten these
    // spans. A wider trial starts from row zero with new borders.
    let pitch = envelope.as_ref().map_or(dag.width(), |mask| {
        (0..m.div_ceil(STRIP)).map(|j| mask.strip(j, m).len()).max().unwrap_or(0)
    });
    Some((fees, limit, pitch))
}

// Keep the rank until any competition between regions is settled.
// In particular a score pass never constructs a placement.
fn finish<T: Lane, const N: usize, const F: usize>(
    req: Request<'_, N>, trial: Trial<'_>, cache: &mut Vec<State<u16, F>>,
) -> Result<Option<(usize, usize)>, Error> {
    let Some((fees, limit, pitch)) = layout::<T, N>(req, trial) else { return Ok(None) };
    let ring = score::Ring::new(req.dag.reach(), pitch, score::BATCH);
    score::solve(req, fees, trial.mask, limit, ring, cache)
}

fn attempt<T: Lane, const N: usize, const F: usize>(
    req: Request<'_, N>, path: Option<usize>, trial: Trial<'_>,
    cache: &mut Vec<State<u16, F>>,
) -> Result<Option<Answer>, Error> {
    let Some(cutoff) = path else {
        let end = finish::<T, N, F>(req, trial, cache)?;
        return Ok(end.map(|(score, _)| Answer { score, hit: None }));
    };
    let Some((fees, limit, pitch)) = layout::<T, N>(req, trial) else { return Ok(None) };
    let Request { prices, dag, query, ends, .. } = req;
    let m = query.len();
    let groups = (m.isqrt() / STRIP).max(1);
    let saved = m.div_ceil(groups * STRIP);
    let rows = saved.saturating_sub(1) + (groups - 1);
    let states = pitch.checked_mul(rows).and_then(|n| n.checked_add(dag.width())).ok_or(Error::InputTooLong)?;
    let mut spill = Vec::new();
    let (borders, tiles) = divide(cache, &mut spill, states, pitch.checked_mul(groups))?;
    Table {
        dag, query, fees, envelope: trial.mask, spans: Vec::new(), limit, groups, saved, pitch, borders, tiles,
    }.solve(ends, prices, cutoff)
}

// Only byte and word lanes. The backing array has alignment for both.
// All offsets fit once the combined reservation succeeds.
fn divide<'a, T: Lane, const F: usize>(
    cache: &'a mut Vec<State<u16, F>>, spill: &'a mut Vec<State<u16, F>>, states: usize, tiles: Option<usize>,
) -> Result<Storage<'a, T, F>, Error> {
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

impl<const N: usize> Prices<N> {
    // The largest price that these lanes can report.
    fn limit<T: Lane>(self) -> usize {
        Fees::<T, N>::new(self).and_then(Fees::limit).unwrap_or(0)
    }
}

// Many alignments that are too expensive for a wavefront still fit in
// a byte. Filling every rank with byte lanes costs half as much as with
// halfwords. Masked halfwords take their place if half of the ranks
// allow at least twice the price. Both choices bound what a failure can
// waste. They do not depend on where the front found its edits.
fn retry<'a, const N: usize>(
    req: Request<'_, N>, lengths: Option<&'a Lengths>,
) -> Option<(bool, Trial<'a>)> {
    let Request { prices, dag, query, ends, .. } = req;
    let m = query.len();
    let (bytes, words) = (prices.limit::<u8>(), prices.limit::<u16>());
    if let Some(lengths) = lengths {
        // Limits that cannot even pay for the difference in length have
        // no mask. They precede all others, so search beyond them.
        let mask = |k| Envelope::new(lengths, m, prices.gaps(k), ends);
        let fits = |k| mask(k).is_none_or(|mask| mask.tiles(m) <= dag.width().saturating_mul(m.div_ceil(STRIP)) / 2);
        let (mut k, mut end) = ((2 * bytes).max(1), words);
        if k < end && fits(k) {
            while end - k > k / 8 {
                let mid = k + (end - k) / 2;
                if fits(mid) { k = mid; } else { end = mid; }
            }
            if let Some(mask) = mask(k) { return Some((false, Trial { limit: k, mask: Some(mask) })); }
        }
        return mask(bytes).map(|mask| (true, Trial { limit: bytes, mask: Some(mask) }));
    }
    Some((true, Trial { limit: bytes, mask: None }))
}

// Schedule work only. Sampling one incoming edge can miss a real walk,
// and unrelated bytes can collide. Neither outcome can rule out a hit.
// Keep the bitmap off the stack of calls that never consider a retry.
#[inline(never)]
fn estimate<const N: usize>(req: Request<'_, N>, limit: usize) -> usize {
    let Request { prices, dag, query, .. } = req;
    let Ok(mut last) = reserved::<u16>(dag.width()) else { return 0 };
    // Eight bytes per word. These two bits distinguish A, C, G and T.
    // Keep short prefixes as words padded with zeros on the left.
    let push = |w: u16, b: u8| (w << 2) | u16::from((b >> 1) & 3);
    let mut seen = [0u64; 1024];
    last.push(0);
    for v in 1..dag.width() {
        let word = push(last[dag.incoming(v)[0]], dag.byte(v));
        last.push(word);
        seen[usize::from(word >> 6)] |= 1u64 << (word & 63);
    }

    // One substitution can erase eight overlapping words. Count runs
    // of missing words in groups of eight, rounding each run up.
    let (mut groups, mut long, mut short, mut single) = (0usize, 0, 0usize, 0);
    let mut count = |n: usize| {
        groups += n.div_ceil(8);
        if n >= 32 { long += n / 8 - 1; }
        short += usize::from(n < 8);
        single += usize::from(n == 8);
    };
    let (mut word, mut run) = (0, 0);
    for (i, &b) in query.iter().enumerate() {
        word = push(word, b);
        if i < 7 { continue; }
        if seen[usize::from(word >> 6)] & (1u64 << (word & 63)) == 0 {
            run += 1;
        } else if run != 0 {
            count(run);
            run = 0;
        }
    }
    if run != 0 { count(run); }

    // Discount alternative arcs. Price sustained absences more like
    // gap extensions and excess short breaks like gap openings. Runs
    // of exactly eight suggest isolated substitutions instead.
    let extra = dag.edge_count() - dag.width();
    let first = *prices.first.iter().min().unwrap() as usize;
    let eight = 8 * *prices.extend.iter().min().unwrap() as usize;
    let edit = (prices.mismatch as usize).min(first).min(eight);
    let price = groups.saturating_sub(extra) * edit
        + long * (eight.min(4 * edit) - edit)
        + short.saturating_sub(single + extra) * (first - edit).min(2 * edit);
    if price <= limit { return price; }

    // Regularly spaced substitutions can disrupt every word at low
    // cost. Keep the trial if lining up the ranks from either end
    // looks cheap. This ignores overhangs and need not follow a walk.
    let n = dag.width() - 1;
    let m = query.len();
    let len = n.min(m);
    let cap = limit / prices.mismatch as usize;
    let similar = |i: usize, v: usize| {
        (0..len).filter(|&j| query[i + j] != dag.byte(v + j + 1)).nth(cap).is_none()
    };
    if similar(0, 0) || (m != n && similar(m - len, n - len)) { 0 } else { price }
}

fn speculate<const F: usize>(
    cache: &mut Vec<State<u16, F>>,
    run: impl FnOnce(&mut Vec<State<u16, F>>) -> Result<Option<Answer>, Error>,
) -> Option<Answer> {
    let kept = cache.capacity();
    let answer = run(cache).ok().flatten();
    // Free what only the trial needed before reserving a larger table.
    if answer.is_none() && cache.capacity() > kept { *cache = Vec::new(); }
    answer
}

fn probe<const N: usize, const F: usize>(
    req: Request<'_, N>, path: Option<usize>, (narrow, trial): (bool, Trial<'_>),
    cache: &mut Vec<State<u16, F>>,
) -> Option<Answer> {
    speculate(cache, |cache| if narrow {
        attempt::<u8, N, F>(req, path, trial, cache)
    } else {
        attempt::<u16, N, F>(req, path, trial, cache)
    })
}

// A path limit requests traceback only for a qualifying hit. No limit
// here means score only. Outliers drop before the next attempt.
pub(super) fn solve<const N: usize, const F: usize>(
    req: Request<'_, N>, trace: bool, refused: bool, cache: &mut Vec<State<u16, F>>,
    group: Option<&WordGroup<'_>>,
) -> Option<Answer> {
    let path = trace.then_some(req.cutoff);
    let Request { dag, query, prices, ends, .. } = req;
    let m = query.len();
    // Reverse lengths serve anchored masks. A large infix trial can
    // instead locate one or two regions during a single forward scan.
    let global = N == 1 && ends == Ends::Global;
    let lengths = if m >= 128 && (global || refused && ends.anchored()) {
        Lengths::new(dag).ok().flatten()
    } else { None };
    let progress = if global && m >= 2048 && lengths.is_some() {
        Progress::new(dag, prices.extend[0] as usize).ok()
    } else { None };
    let first = if m < 128 {
        Some((true, Trial::FULL))
    } else if global {
        let trial = |limit| {
            let mask = Envelope::new(lengths.as_ref()?, m, prices.gaps(limit), ends)?;
            let mask = progress.as_ref().map_or(mask, |p| mask.moving(p, limit));
            Some(Trial { limit, mask: Some(mask) })
        };
        // A long detour can make a halfword strip expensive even for
        // an easy query. Try bytes first only on such broad masks.
        if progress.is_some() && lengths.as_ref().is_some_and(|l| l.spread() >= m / 8)
            && let Some(small) = trial(prices.limit::<u8>())
            && let Some(hit) = probe(req, path, (true, small), cache)
        {
            return Some(hit);
        }
        let (narrow, limit) = if m < 2048 {
            (true, prices.limit::<u8>())
        } else {
            (false, prices.limit::<u16>().min(m / 8))
        };
        trial(limit).map(|trial| (narrow, trial))
    } else if refused {
        retry(req, lengths.as_ref())
            .filter(|&(_, trial)| estimate(req, trial.limit) <= trial.limit)
    } else {
        if let Some(plan) = seed::trial(req, group)
            && let Some(hit) = speculate(cache, |cache| plan.run(req, path, cache))
        {
            return Some(hit);
        }
        None
    };
    if let Some(plan) = first && let Some(hit) = probe(req, path, plan, cache) { return Some(hit); }
    drop(progress);
    drop(lengths);
    attempt::<u16, N, F>(req, path, Trial::FULL, cache).ok().flatten()
}
