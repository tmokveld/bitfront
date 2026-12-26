//! Read attaining transitions from complete affine prices. In particular,
//! keep tracing a gap even where it costs more than the completed prefix.

use super::scalar::{Cell, KEEP_BYTES, Prices, finish, storage};
use super::{Alignment, Dag, Error};
use crate::{Op, Run};

#[derive(PartialEq, Eq)]
enum State { Best, Delete, Insert }

struct Cursor {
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

impl Prices {
    /// With m query bytes and stride b, save floor((m-1)/b) interior
    /// layers and use one table of min(b,m)+1 layers for recomputation.
    /// One allocation covers both. A full trace is a single slab.
    pub(super) fn align(
        self, query: &[u8], dag: &Dag, k: usize, scratch: &mut Vec<Cell>, stride: usize,
    ) -> Result<Option<Alignment>, Error> {
        let width = dag.width();
        let saved = query.len().saturating_sub(1) / stride;
        let layers = query.len().min(stride).checked_add(1)
            .and_then(|n| n.checked_add(saved)).ok_or(Error::InputTooLong)?;
        let mut spill = Vec::new();
        let buffer = storage(scratch, &mut spill, width, layers)?;
        // All row offsets below are bounded by the checked buffer size.
        let (checkpoints, table) = buffer.split_at_mut(saved * width);

        self.layer(dag, None, &mut table[..width]);
        let mut tail = query;
        for checkpoint in checkpoints.chunks_exact_mut(width) {
            let (block, rest) = tail.split_at(stride);
            checkpoint.copy_from_slice(self.fill(dag, block, table));
            table[..width].copy_from_slice(checkpoint);
            tail = rest;
        }
        let last = self.fill(dag, tail, table);
        let Some((score, rank)) = finish(dag, last, k) else { return Ok(None) };
        let mut path = Alignment { score, query: 0..query.len(), walk: Vec::new(), runs: Vec::new() };
        let mut cursor = Cursor { rank, state: State::Best };
        // The final slab is already in memory. Every other slab is
        // reconstructed exactly once from its complete initial layer.
        cursor.trace(self, dag, tail, table, saved == 0, &mut path)?;
        for block in (0..saved).rev() {
            if block == 0 {
                self.layer(dag, None, &mut table[..width]);
            } else {
                let start = (block - 1) * width;
                table[..width].copy_from_slice(&checkpoints[start..start + width]);
            }
            let part = &query[block * stride..][..stride];
            self.fill(dag, part, table);
            cursor.trace(self, dag, part, table, block == 0, &mut path)?;
        }
        path.walk.reverse();
        path.runs.reverse();
        Ok(Some(path))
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
    fn trace(
        &mut self, prices: Prices, dag: &Dag, query: &[u8], table: &[Cell],
        first: bool, path: &mut Alignment,
    ) -> Result<(), Error> {
        let width = dag.width();
        let mut i = query.len();
        // Hand the entire boundary layer to the preceding slab, keeping
        // the vertex and gap state. Deletions stay on that layer. Only
        // the first slab can walk back through layer zero to the source.
        while i != 0 || (first && self.rank != 0) {
            let (above, row) = table.split_at(i * width);
            let prev = if i == 0 { &[] } else { &above[above.len() - width..] };
            let v = self.rank;
            let op = self.step(prices, dag, &query[..i], prev, row);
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

    fn step(&mut self, prices: Prices, dag: &Dag, q: &[u8], prev: &[Cell], row: &[Cell]) -> Op {
        let v = self.rank;
        let here = row[v];
        if self.state == State::Best {
            if v != 0 && let Some(&byte) = q.last() {
                let equal = byte == dag.byte(v);
                let fee = if equal { 0 } else { prices.mismatch };
                if let Some(p) = predecessor(dag, v, |p| prev[p].best.saturating_add(fee) == here.best) {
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
                row[p].delete.saturating_add(prices.extend) == here.delete
            }) {
                self.rank = p;
            } else {
                self.rank = predecessor(dag, v, |p| {
                    row[p].best.saturating_add(prices.first) == here.delete
                }).expect("a reachable deletion has an opening or extension");
                self.state = State::Best;
            }
            Op::Delete
        } else {
            if prev[v].insert.saturating_add(prices.extend) != here.insert {
                debug_assert_eq!(prev[v].best.saturating_add(prices.first), here.insert);
                self.state = State::Best;
            }
            Op::Insert
        }
    }
}

fn predecessor(dag: &Dag, v: usize, attains: impl Fn(usize) -> bool) -> Option<usize> {
    dag.incoming(v).iter().copied().filter(|&p| attains(p)).min_by_key(|&p| dag.id(p))
}
