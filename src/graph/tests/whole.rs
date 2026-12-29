//! Independent reference for graphs with too many complete spellings
//! to enumerate. Choose whole gaps, with no affine state, diagonal,
//! graph preparation or traceback code from the production solver.

use super::{D, I, Input, M, S, T, X, affine_oracle::Costs, oracle::replay_costs};
use crate::graph::{Alignment, Ends, Placement};
use crate::Run;
use std::collections::{BTreeMap, VecDeque};

const PAIR: usize = 0;
const DELETE: usize = 1;
const INSERT: usize = 2;
const START: usize = 3;

#[derive(Clone, Copy)]
struct Choice {
    price: usize,
    which: usize,
    before: usize,
}

const NONE: Choice = Choice { price: usize::MAX, which: 0, before: START };

// Try last operations in canonical order, excluding adjacent runs
// of the same kind. Equal candidates keep the earlier reverse key.
fn offer(dest: &mut Choice, prev: [Choice; 3], which: usize, cost: usize, omit: usize) {
    for (before, entry) in prev.into_iter().enumerate() {
        let price = entry.price.saturating_add(cost);
        if before != omit && price < dest.price {
            *dest = Choice { price, which, before };
        }
    }
}

pub(super) struct Reference {
    nodes: Vec<(usize, u8)>,
    parents: Vec<Vec<usize>>,
    stops: Vec<bool>,
    runs: Vec<Vec<Vec<usize>>>,
}

impl Reference {
    pub fn new(g: &Input) -> Self {
        let mut todo = g.nodes.clone();
        let mut index = BTreeMap::from([(S, 0)]);
        let mut nodes = vec![(S, 0)];
        while !todo.is_empty() {
            let j = todo.iter().position(|&(v, _)| {
                g.edges.iter().all(|&(p, u)| u != v || index.contains_key(&p))
            }).unwrap();
            let node = todo.swap_remove(j);
            index.insert(node.0, nodes.len());
            nodes.push(node);
        }
        let mut parents = vec![vec![]; nodes.len()];
        let mut stops = vec![false; nodes.len()];
        for &(p, v) in &g.edges {
            if v == T { stops[index[&p]] = true; } else { parents[index[&v]].push(index[&p]); }
        }
        for list in &mut parents { list.sort_by_key(|&p| nodes[p].0); }

        // With both cuts fixed a longer deletion is strictly dearer.
        // Backward BFS in stable-ID order finds the preferred shortest
        // deletion from every ancestor. For *different* starts compare
        // extension before opening, then ID, at each reversed step.
        let runs = (0..nodes.len()).map(|v| {
            let mut seen = vec![false; nodes.len()];
            let mut paths = Vec::new();
            let mut todo = VecDeque::from([(v, Vec::new())]);
            while let Some((u, path)) = todo.pop_front() {
                for &p in &parents[u] {
                    if seen[p] { continue; }
                    seen[p] = true;
                    let mut next = path.clone();
                    next.push(p);
                    todo.push_back((p, next.clone()));
                    paths.push(next);
                }
            }
            paths.sort_by_cached_key(|path| {
                path.iter().enumerate().map(|(j, &u)| (j + 1 == path.len(), nodes[u].0))
                    .collect::<Vec<_>>()
            });
            paths
        }).collect();
        Self { nodes, parents, stops, runs }
    }

    pub fn solve(&self, q: &[u8], ends: Ends, costs: Costs<'_>) -> Placement {
        let w = self.nodes.len();
        let gaps: Vec<_> = (0..=w.max(q.len())).map(|n| costs.gap(n)).collect();
        let cell = |i: usize, v: usize| i * w + v;
        let mut grid = vec![[NONE; 3]; (q.len() + 1) * w];
        for i in 0..=q.len() {
            for v in 0..w {
                let mut here = [NONE; 3];
                if i == 0 && (v == 0 || ends == Ends::Infix) {
                    here[PAIR].price = 0;
                }
                if i != 0 {
                    let fee = if self.nodes[v].1 == q[i - 1] { 0 } else { costs.mismatch };
                    for &p in &self.parents[v] {
                        offer(&mut here[PAIR], grid[cell(i - 1, p)], p, fee, START);
                    }
                }
                for (k, run) in self.runs[v].iter().enumerate() {
                    let p = *run.last().unwrap();
                    offer(&mut here[DELETE], grid[cell(i, p)], k, gaps[run.len()], DELETE);
                }
                for n in (1..=i).rev() {
                    offer(&mut here[INSERT], grid[cell(i - n, v)], n, gaps[n], INSERT);
                }
                grid[cell(i, v)] = here;
            }
        }
        let mut i = q.len();
        let (score, end, mut kind, mut v) = (0..w)
            .filter(|&v| self.stops[v] || ends != Ends::Global)
            .flat_map(|v| {
                let at = grid[cell(i, v)];
                (0..3).map(move |k| (at[k].price, self.nodes[v].0, k, v))
            }).min().unwrap();
        assert_ne!(score, usize::MAX);
        let mut ids = vec![];
        let mut steps = vec![];
        loop {
            let Choice { which, before, .. } = grid[cell(i, v)][kind];
            if before == START { break; }
            match kind {
                PAIR => {
                    i -= 1;
                    steps.push(if self.nodes[v].1 == q[i] { M } else { X });
                    ids.push(self.nodes[v].0);
                    v = which;
                }
                DELETE => {
                    for &p in &self.runs[v][which] {
                        steps.push(D);
                        ids.push(self.nodes[v].0);
                        v = p;
                    }
                }
                INSERT => {
                    i -= which;
                    steps.extend(std::iter::repeat_n(I, which));
                }
                _ => unreachable!(),
            }
            kind = before;
        }
        assert_eq!(i, 0);
        ids.reverse();
        steps.reverse();
        let runs = steps.chunk_by(|x, y| x == y).map(|s| Run { op: s[0], len: s.len() }).collect();
        Placement { start: self.nodes[v].0, end, alignment: Alignment {
            score, query: 0..q.len(), walk: ids, runs,
        }}
    }
}

pub(super) fn replay(g: &Input, q: &[u8], costs: Costs<'_>, ends: Ends, hit: &Placement) {
    assert_eq!(hit.alignment.query, 0..q.len());
    let mut v = hit.start;
    if ends != Ends::Infix { assert_eq!(v, S); }
    let mut text = vec![];
    for &u in &hit.alignment.walk {
        assert!(g.edges.contains(&(v, u)));
        text.push(g.nodes.iter().find(|n| n.0 == u).unwrap().1);
        v = u;
    }
    assert_eq!(v, hit.end);
    if ends == Ends::Global { assert!(g.edges.contains(&(v, T))); }
    assert_eq!(replay_costs(q, &text, costs, &hit.alignment.runs), hit.alignment.score as u128);
}
