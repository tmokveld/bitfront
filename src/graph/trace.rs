//! Read attaining transitions from complete affine prices. In particular,
//! keep tracing a gap even where it costs more than the completed prefix.

use super::scalar::{Cell, KEEP_BYTES, Prices, Row, storage};
use super::{Alignment, Dag, Ends, Error, Placement};
use crate::{Op, Run};

#[derive(PartialEq, Eq)]
enum State { Best, Delete, Insert }

pub(super) struct Cursor {
    path: Alignment,
    rank: usize,
    state: State,
}

// Keep a full table when it fits the retention budget. Otherwise balance
// saved and active layers. At most three query bytes cannot save a layer.
pub(super) fn spacing(len: usize, width: usize) -> usize {
    if len <= 3 || len < KEEP_BYTES / size_of::<Cell>() / width {
        len.max(1)
    } else {
        len.isqrt()
    }
}

// Save floor((m-1)/stride) interior layers. One allocation covers
// both the checkpoints and a single slab for filling or recovery.
pub(super) fn history<'a>(
    len: usize, width: usize, stride: usize,
    scratch: &'a mut Vec<Cell>, spill: &'a mut Vec<Cell>,
) -> Result<(&'a mut [Cell], &'a mut [Cell]), Error> {
    let saved = len.saturating_sub(1) / stride;
    let layers = len.min(stride).checked_add(1)
        .and_then(|n| n.checked_add(saved)).ok_or(Error::InputTooLong)?;
    let buffer = storage(scratch, spill, width, layers)?;
    // All subsequent row offsets are bounded by the checked buffer size.
    Ok(buffer.split_at_mut(saved * width))
}

impl Prices {
    pub(super) fn align(
        self, query: &[u8], dag: &Dag, k: usize, scratch: &mut Vec<Cell>, stride: usize,
    ) -> Result<Option<Alignment>, Error> {
        Ok(self.place(Ends::Global, query, dag, k, scratch, stride)?.map(|p| p.alignment))
    }

    pub(super) fn place(
        self, ends: Ends, query: &[u8], dag: &Dag, k: usize, scratch: &mut Vec<Cell>, stride: usize,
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
        Ok(Some(Placement {
            start: dag.id(cursor.rank), end: dag.id(rank), alignment: cursor.finish(),
        }))
    }

    // The first row already holds the exact layer just before this block.
    fn fill<'a>(self, dag: &Dag, query: &[u8], table: &'a mut [Cell]) -> &'a [Cell] {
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

impl Cursor {
    pub fn new(len: usize, score: usize, rank: usize) -> Self {
        let path = Alignment { score, query: 0..len, walk: Vec::new(), runs: Vec::new() };
        Self { path, rank, state: State::Best }
    }

    pub fn finish(mut self) -> Alignment {
        self.path.walk.reverse();
        self.path.runs.reverse();
        self.path
    }

    pub fn trace<R: Row>(
        &mut self, prices: Prices, dag: &Dag, query: &[u8],
        to_source: bool, row: impl Fn(usize) -> R,
    ) -> Result<(), Error> {
        let mut i = query.len();
        // Hand the entire boundary layer to the preceding slab, keeping
        // the vertex and gap state. Deletions stay on that layer. Only
        // an anchored first slab walks through row zero to the source.
        // For an infix, the rank there names the selected starting cut.
        while i != 0 || (to_source && self.rank != 0) {
            let prev = if i == 0 { R::default() } else { row(i - 1) };
            let v = self.rank;
            let op = self.step(prices, dag, &query[..i], prev, row(i));
            let path = &mut self.path;
            if op != Op::Delete { i -= 1; }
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
        }
        Ok(())
    }

    fn step<R: Row>(
        &mut self, prices: Prices, dag: &Dag, q: &[u8], prev: R, row: R,
    ) -> Op {
        let v = self.rank;
        let here = row.at(v);
        if self.state == State::Best {
            if v != 0 && let Some(&byte) = q.last() {
                let equal = byte == dag.byte(v);
                let fee = if equal { 0 } else { prices.mismatch };
                if let Some(p) = predecessor(dag, v, |p| prev.at(p).best.saturating_add(fee) == here.best) {
                    self.rank = p;
                    return if equal { Op::Match } else { Op::Mismatch };
                }
            }
            self.state = if here.best == here.delete { State::Delete } else { State::Insert };
        }

        if self.state == State::Delete {
            // Compare extensions across *all* incoming edges before
            // considering even the lowest-ID opening.
            if let Some(p) = predecessor(dag, v, |p| {
                row.at(p).delete.saturating_add(prices.extend) == here.delete
            }) {
                self.rank = p;
            } else {
                self.rank = predecessor(dag, v, |p| {
                    row.at(p).best.saturating_add(prices.first) == here.delete
                }).expect("a reachable deletion has an opening or extension");
                self.state = State::Best;
            }
            Op::Delete
        } else {
            if prev.at(v).insert.saturating_add(prices.extend) != here.insert {
                debug_assert_eq!(prev.at(v).best.saturating_add(prices.first), here.insert);
                self.state = State::Best;
            }
            Op::Insert
        }
    }
}

fn predecessor(dag: &Dag, v: usize, attains: impl Fn(usize) -> bool) -> Option<usize> {
    dag.incoming(v).iter().copied().filter(|&p| attains(p)).min_by_key(|&p| dag.id(p))
}
