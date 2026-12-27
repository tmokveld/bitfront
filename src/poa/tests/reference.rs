//! A dense alignment, deliberately for small inputs. The source of truth is
//! the gapped rows. Derive every path and traversal count from scratch.

use super::{oracle::{Input, Model, S, T, replay}, scripts};
use crate::{Op, Run};
use std::collections::BTreeMap;

#[derive(Debug, Default, PartialEq, Eq)]
pub struct State {
    // ID -> (byte, column ID, traversal count)
    pub nodes: BTreeMap<usize, (u8, usize, usize)>,
    pub edges: BTreeMap<(usize, usize), usize>,
    pub order: Vec<usize>,
    pub paths: Vec<Vec<usize>>,
    pub rows: Vec<Vec<Option<u8>>>,
}

impl State {
    pub fn input(&self) -> Input {
        Input {
            nodes: self.nodes.iter().map(|(&id, &(byte, _, _))| (id, byte)).collect(),
            edges: self.edges.keys().copied().collect(),
        }
    }

    // Enumerate every complete walk, including unobserved recombinations.
    // tiny also checks its answer against the whole-gap pairwise oracle.
    pub fn best(&self, read: &[u8], model: Model) -> (u128, Vec<usize>, Vec<Run>) {
        let g = self.input();
        let paths = g.paths().unwrap();
        let answers = paths.iter().map(|p| scripts::tiny(read, &p.text, model)).collect::<Vec<_>>();
        let (p, script) = scripts::winner(&paths, answers.iter());
        let runs = script.runs();
        assert_eq!(replay(read, &g.spell(&p.ids), model, &runs), script.price);
        (script.price, p.ids.clone(), runs)
    }
}

struct Column {
    id: usize,
    alleles: BTreeMap<u8, usize>,
}

pub struct Table {
    columns: Vec<Column>,
    rows: Vec<Vec<Option<u8>>>,
}

impl Table {
    pub fn first(read: &[u8]) -> Self {
        let columns = read.iter().enumerate().map(|(id, &byte)| Column {
            id, alleles: BTreeMap::from([(byte, id + 1)]),
        }).collect();
        Self { columns, rows: vec![read.iter().copied().map(Some).collect()] }
    }

    // Locate the next visited node directly in the current matrix, even
    // when that node is deleted. Index shifts affect every old row.
    pub fn record(&mut self, read: &[u8], walk: &[usize], runs: &[Run]) {
        let mut next = 1 + self.columns.iter().map(|c| c.alleles.len()).sum::<usize>();
        self.rows.push(vec![None; self.columns.len()]);
        let mut query = read.iter();
        let mut path = walk.iter().peekable();
        let mut start = 0;
        for op in runs.iter().flat_map(|run| std::iter::repeat_n(run.op, run.len)) {
            let pos = path.peek().map_or(self.columns.len(), |id| {
                self.columns.iter().position(|c| c.alleles.values().any(|v| v == *id)).unwrap()
            });
            assert!(pos >= start);
            start = pos + 1;
            if op == Op::Insert {
                let column = Column { id: self.columns.len(), alleles: BTreeMap::new() };
                self.columns.insert(pos, column);
                for row in &mut self.rows { row.insert(pos, None); }
            } else {
                let id = path.next().unwrap();
                if op == Op::Delete { continue; }
                assert_eq!(self.columns[pos].alleles.get(query.as_slice().first().unwrap()) == Some(id),
                    op == Op::Match);
            }
            let byte = *query.next().unwrap();
            self.columns[pos].alleles.entry(byte).or_insert_with(|| {
                next += 1;
                next - 1
            });
            self.rows.last_mut().unwrap()[pos] = Some(byte);
        }
        assert!(query.next().is_none() && path.next().is_none());
    }

    pub fn state(&self) -> State {
        let mut state = State { rows: self.rows.clone(), ..State::default() };
        for col in &self.columns {
            state.order.push(col.id);
            for (&byte, &id) in &col.alleles {
                assert!(state.nodes.insert(id, (byte, col.id, 0)).is_none());
            }
        }
        for row in &self.rows {
            assert_eq!(row.len(), self.columns.len());
            let path: Vec<_> = row.iter().zip(&self.columns).filter_map(|(cell, col)| {
                cell.map(|byte| col.alleles[&byte])
            }).collect();
            let mut prev = S;
            for &id in &path {
                state.nodes.get_mut(&id).unwrap().2 += 1;
                *state.edges.entry((prev, id)).or_default() += 1;
                prev = id;
            }
            *state.edges.entry((prev, T)).or_default() += 1;
            state.paths.push(path);
        }
        assert!(state.nodes.values().all(|n| n.2 > 0));
        state
    }
}
