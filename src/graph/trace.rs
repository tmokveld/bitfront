//! Read attaining transitions from complete affine prices. In particular,
//! keep tracing a gap even where it costs more than the completed prefix.

use super::scalar::{Cell, KEEP_BYTES, Prices, Row, storage};
use super::{Alignment, Dag, Ends, Error, Placement};
use crate::{Op, Run};

// A tied closing can involve different predecessor IDs, or even an
// opening on one line and an extension on the other. Carry all lines
// still attaining the already chosen suffix of this run.
#[derive(Clone, Copy)]
struct Lines<const N: usize>([bool; N]);

impl<const N: usize> Lines<N> {
    fn attaining<const LOCAL: bool>(
        self, from: [u128; N], fee: [u128; N], to: [u128; N],
    ) -> Option<Self> {
        // A local gap is traced only at positive scores. Reversing
        // the equality excludes every offer that was clipped at zero.
        let (low, high) = if LOCAL { (to, from) } else { (from, to) };
        let keep = std::array::from_fn(|f| self.0[f] && low[f].saturating_add(fee[f]) == high[f]);
        keep.contains(&true).then_some(Self(keep))
    }
}

#[derive(Clone, Copy)]
enum State<const N: usize> { Best, Delete(Lines<N>), Insert(Lines<N>) }

pub(super) struct Cursor<const N: usize> {
    path: Alignment,
    rank: usize,
    state: State<N>,
}

// Keep a full table when it fits the retention budget. Otherwise balance
// saved and active layers. At most three query bytes cannot save a layer.
pub(super) fn spacing<const N: usize>(len: usize, width: usize) -> usize {
    if len <= 3 || len < KEEP_BYTES / size_of::<Cell<N>>() / width {
        len.max(1)
    } else {
        len.isqrt()
    }
}

// Save floor((m-1)/stride) interior layers. One allocation covers
// both the checkpoints and a single slab for filling or recovery.
pub(super) fn history<'a, const N: usize>(
    len: usize, width: usize, stride: usize,
    scratch: &'a mut Vec<Cell<N>>, spill: &'a mut Vec<Cell<N>>,
) -> Result<(&'a mut [Cell<N>], &'a mut [Cell<N>]), Error> {
    let saved = len.saturating_sub(1) / stride;
    let layers = len.min(stride).checked_add(1)
        .and_then(|n| n.checked_add(saved)).ok_or(Error::InputTooLong)?;
    let buffer = storage(scratch, spill, width, layers)?;
    // All subsequent row offsets are bounded by the checked buffer size.
    Ok(buffer.split_at_mut(saved * width))
}

impl<const N: usize> Prices<N> {
    #[cfg(test)]
    pub(super) fn align(
        self, query: &[u8], dag: &Dag, k: usize, scratch: &mut Vec<Cell<N>>, stride: usize,
    ) -> Result<Option<Alignment>, Error> {
        Ok(self.place(Ends::Global, query, dag, k, scratch, stride)?.map(|p| p.alignment))
    }

    pub(super) fn place(
        self, ends: Ends, query: &[u8], dag: &Dag, k: usize, scratch: &mut Vec<Cell<N>>, stride: usize,
    ) -> Result<Option<Placement>, Error> {
        let width = dag.width();
        let mut spill = Vec::new();
        let (checkpoints, table) = history(query.len(), width, stride, scratch, &mut spill)?;
        let saved = checkpoints.len() / width;
        ends.start(self, dag, &mut table[..width]);
        let mut tail = query;
        for checkpoint in checkpoints.chunks_exact_mut(width) {
            let (block, rest) = tail.split_at(stride);
            checkpoint.copy_from_slice(self.fill(dag, block, table));
            table[..width].copy_from_slice(checkpoint);
            tail = rest;
        }
        let last = self.fill(dag, tail, table);
        let Some((score, rank)) = ends.finish(dag, last, k) else { return Ok(None) };
        let mut cursor = Cursor::new(query.len(), score, rank);
        // The final slab is already in memory. Every other slab is
        // reconstructed exactly once from its complete initial layer.
        for block in (0..=saved).rev() {
            let part = if block == saved {
                tail
            } else {
                if block == 0 {
                    ends.start(self, dag, &mut table[..width]);
                } else {
                    table[..width].copy_from_slice(&checkpoints[(block - 1) * width..block * width]);
                }
                let part = &query[block * stride..][..stride];
                self.fill(dag, part, table);
                part
            };
            let to_source = block == 0 && ends.anchored();
            cursor.trace(self, dag, part, to_source, |i| &table[i * width..][..width])?;
        }
        Ok(Some(cursor.placement(dag, rank)))
    }

    // The first row already holds the exact layer just before this block.
    fn fill<'a>(self, dag: &Dag, query: &[u8], table: &'a mut [Cell<N>]) -> &'a [Cell<N>] {
        let mut rows = table.chunks_exact_mut(dag.width());
        let mut prev = rows.next().unwrap();
        debug_assert!(rows.len() >= query.len());
        for (&byte, next) in query.iter().zip(rows) {
            self.layer(dag, Some((prev, byte)), next);
            prev = next;
        }
        prev
    }
}

impl<const N: usize> Cursor<N> {
    // In a successful compact solve a long walk usually has a similar
    // length to the query, and the number of runs follows the score.
    // Cap the hints for sparse alignments and expensive single gaps.
    // If refused, try the ordinary fallible growth as steps are emitted.
    pub fn for_compact(len: usize, score: usize, rank: usize) -> Self {
        let mut cursor = Self::new(len, score, rank);
        let walk = len.saturating_add(score).min(rank).min(4096);
        let runs = score.saturating_add(1).min(2 * walk + 1).min(128);
        let _ = cursor.path.walk.try_reserve_exact(walk);
        let _ = cursor.path.runs.try_reserve_exact(runs);
        cursor
    }

    pub fn placement(self, dag: &Dag, end: usize) -> Placement {
        Placement { start: dag.id(self.rank), end: dag.id(end), alignment: self.finish() }
    }

    pub fn new(len: usize, score: usize, rank: usize) -> Self {
        let path = Alignment { score, query: 0..len, walk: Vec::new(), runs: Vec::new() };
        Self { path, rank, state: State::Best }
    }

    pub fn rank(&self) -> usize { self.rank }

    pub fn finish(mut self) -> Alignment {
        self.path.walk.reverse();
        self.path.runs.reverse();
        self.path
    }

    pub fn trace<R: Row<N>>(
        &mut self, prices: Prices<N>, dag: &Dag, query: &[u8],
        to_source: bool, row: impl Fn(usize) -> R,
    ) -> Result<(), Error> {
        let mut i = query.len();
        // Hand the entire boundary layer to the preceding slab, keeping
        // the vertex and gap state. Deletions stay on that layer. Only
        // an anchored first slab walks through row zero to the source.
        // For an infix, the rank there names the selected starting cut.
        while i != 0 || (to_source && self.rank != 0) {
            i -= self.take::<false, _>(prices, 0, dag, &query[..i], &row)?;
        }
        Ok(())
    }

    // The winning endpoint can be in any slab. Return true at a
    // restart and leave a noninitial seam for the previous slab.
    pub fn clipped<const LOCAL: bool, R: Row<N>>(
        &mut self, prices: Prices<N>, reward: u128, dag: &Dag, begin: usize,
        part: &[u8], row: impl Fn(usize) -> R,
    ) -> Result<bool, Error> {
        let mut i = part.len();
        while i != 0 || begin == 0 {
            // On a cost axis, H=0 identifies exactly the free starts.
            // Interior zero costs may include real matches.
            if matches!(self.state, State::Best) && (LOCAL || i == 0 || self.rank == 0)
                && row(i).at(self.rank).best == 0
            {
                self.path.query.start = begin + i;
                return Ok(true);
            }
            i -= self.take::<LOCAL, _>(prices, reward, dag, &part[..i], &row)?;
        }
        Ok(false)
    }

    // A constrained path can have paid arrivals on a free axis. Only
    // a completed, zero-valued state there may stop the traceback.
    pub(super) fn restart(&mut self, i: usize) -> bool {
        if !matches!(self.state, State::Best) { return false; }
        self.path.query.start = i;
        true
    }

    // Emit one backward edit and return the number of query bytes used.
    pub(super) fn take<const LOCAL: bool, R: Row<N>>(
        &mut self, prices: Prices<N>, reward: u128, dag: &Dag, q: &[u8], row: &impl Fn(usize) -> R,
    ) -> Result<usize, Error> {
        let prev = if q.is_empty() { R::default() } else { row(q.len() - 1) };
        let v = self.rank;
        let op = self.step::<LOCAL, _>(prices, reward, dag, q, prev, row(q.len()));
        let path = &mut self.path;
        if op != Op::Insert {
            path.walk.try_reserve(1)?;
            path.walk.push(dag.id(v));
        }
        if let Some(last) = path.runs.last_mut().filter(|run| run.op == op) {
            // A run cannot be longer than the input it consumes.
            last.len += 1;
        } else {
            path.runs.try_reserve(1)?;
            path.runs.push(Run { op, len: 1 });
        }
        Ok(usize::from(op != Op::Delete))
    }

    fn step<const LOCAL: bool, R: Row<N>>(
        &mut self, prices: Prices<N>, reward: u128, dag: &Dag, q: &[u8], prev: R, row: R,
    ) -> Op {
        let v = self.rank;
        let here = row.at(v);
        if let State::Best = self.state {
            if v != 0 && let Some(&byte) = q.last() {
                let equal = byte == dag.byte(v);
                let fee = if equal { reward } else { prices.mismatch };
                if let Some((p, ())) = predecessor(dag, v, |p| {
                    let from = prev.at(p).best;
                    let tied = if LOCAL && !equal { here.best + fee == from }
                        else { from.saturating_add(fee) == here.best };
                    tied.then_some(())
                }) {
                    self.rank = p;
                    return if equal { Op::Match } else { Op::Mismatch };
                }
            }
            self.state = if here.delete.contains(&here.best) {
                State::Delete(Lines(here.delete.map(|price| price == here.best)))
            } else {
                State::Insert(Lines(here.insert.map(|price| price == here.best)))
            };
        }

        match self.state {
            State::Delete(lines) => {
                // Search every incoming edge for an extension before
                // considering even the lowest-ID opening.
                if let Some((p, kept)) = predecessor(dag, v, |p| {
                    lines.attaining::<LOCAL>(row.at(p).delete, prices.extend, here.delete)
                }) {
                    self.rank = p;
                    self.state = State::Delete(kept);
                } else {
                    let (p, _) = predecessor(dag, v, |p| {
                        lines.attaining::<LOCAL>([row.at(p).best; N], prices.first, here.delete)
                    }).expect("a reachable deletion has an opening or extension");
                    self.rank = p;
                    self.state = State::Best;
                }
                Op::Delete
            }
            State::Insert(lines) => {
                let above = prev.at(v);
                if let Some(kept) = lines.attaining::<LOCAL>(above.insert, prices.extend, here.insert) {
                    self.state = State::Insert(kept);
                } else {
                    debug_assert!(lines.attaining::<LOCAL>([above.best; N], prices.first, here.insert).is_some());
                    self.state = State::Best;
                }
                Op::Insert
            }
            State::Best => unreachable!(),
        }
    }
}

fn predecessor<T>(dag: &Dag, v: usize, test: impl Fn(usize) -> Option<T>) -> Option<(usize, T)> {
    let mut best = None;
    for &p in dag.incoming(v) {
        if let Some(lines) = test(p)
            && best.as_ref().is_none_or(|&(q, _)| dag.id(p) < dag.id(q))
        {
            best = Some((p, lines));
        }
    }
    best
}
