//! Read attaining transitions from complete affine prices. In particular,
//! keep tracing a gap even where it costs more than the completed prefix.

use super::scalar::{Cell, Prices, finish, storage};
use super::{Alignment, Dag, Error};
use crate::{Op, Run};

#[derive(PartialEq, Eq)]
enum State { Best, Delete, Insert }

struct Cursor {
    rank: usize,
    state: State,
}

impl Prices {
    pub(super) fn align(
        self, query: &[u8], dag: &Dag, k: usize, scratch: &mut Vec<Cell>,
    ) -> Result<Option<Alignment>, Error> {
        let width = dag.width();
        let layers = query.len().checked_add(1).ok_or(Error::InputTooLong)?;
        let mut spill = Vec::new();
        let table = storage(scratch, &mut spill, width, layers)?;
        let mut rows = table.chunks_exact_mut(width);
        let mut prev = rows.next().unwrap();
        self.layer(dag, None, prev);
        for (&byte, next) in query.iter().zip(rows) {
            self.layer(dag, Some((prev, byte)), next);
            prev = next;
        }
        let Some((score, rank)) = finish(dag, prev, k) else { return Ok(None) };
        let mut path = Alignment { score, query: 0..query.len(), walk: Vec::new(), runs: Vec::new() };
        let mut cursor = Cursor { rank, state: State::Best };
        cursor.trace(self, dag, query, table, &mut path)?;
        path.walk.reverse();
        path.runs.reverse();
        Ok(Some(path))
    }
}

impl Cursor {
    fn trace(
        &mut self, prices: Prices, dag: &Dag, query: &[u8], table: &[Cell], path: &mut Alignment,
    ) -> Result<(), Error> {
        let width = dag.width();
        let mut i = query.len();
        while i != 0 || self.rank != 0 {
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
