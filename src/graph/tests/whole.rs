//! Independent reference for graphs with too many complete spellings
//! to enumerate. Choose whole gaps, with no affine state, diagonal,
//! graph preparation or traceback code from the production solver.

use super::intervals::Objective;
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
    price: i128,
    which: usize,
    before: usize,
}

const NONE: Choice = Choice { price: i128::MAX, which: 0, before: START };

// Try last operations in canonical order, excluding adjacent runs
// of the same kind. Equal candidates keep the earlier reverse key.
fn offer(dest: &mut Choice, prev: [Choice; 3], which: usize, cost: i128, omit: usize) {
    for (before, entry) in prev.into_iter().enumerate() {
        if before == omit || entry.price == NONE.price { continue; }
        let price = entry.price + cost;
        if price < dest.price {
            *dest = Choice { price, which, before };
        }
    }
}

pub(super) struct Reference {
    nodes: Vec<(usize, u8)>,
    parents: Vec<Vec<usize>>,
    flanks: Vec<(usize, usize)>,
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
        let runs: Vec<Vec<Vec<usize>>> = (0..nodes.len()).map(|v| {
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
        // Read the shortest skipped prefix and suffix directly from
        // the independently enumerated deletion alternatives.
        let mut flanks = vec![(usize::MAX, usize::MAX); nodes.len()];
        flanks[0].0 = 0;
        for (v, paths) in runs.iter().enumerate() {
            if stops[v] { flanks[v].1 = 0; }
            for path in paths {
                let u = *path.last().unwrap();
                if u == 0 { flanks[v].0 = path.len(); }
                if stops[v] { flanks[u].1 = flanks[u].1.min(path.len()); }
            }
        }
        Self { nodes, parents, flanks, runs }
    }

    pub fn solve(&self, q: &[u8], ends: Ends, costs: Costs<'_>) -> Placement {
        let mode = match ends {
            Ends::Global => Objective::Overlap([0; 4]),
            Ends::Prefix => Objective::Prefix,
            Ends::Infix => Objective::Infix,
        };
        self.region(q, mode, costs)
    }

    // Store signed cost (negative similarity in local mode). One entry
    // per last direction and a complete history of whole-run choices.
    // Used only for manageable inputs with representable answers.
    pub fn region(&self, q: &[u8], mode: Objective, costs: Costs<'_>) -> Placement {
        let w = self.nodes.len();
        let gaps: Vec<_> = (0..=w.max(q.len())).map(|n| {
            costs.gaps.iter().map(|&(o, e)| o as i128 + e as i128 * n as i128).min().unwrap()
        }).collect();
        let (reward, [qp, qs, gp, gs]) = match mode {
            Objective::Prefix => (0, [0, 0, 0, w]),
            Objective::Infix => (0, [0, 0, w, w]),
            Objective::Overlap(limits) => (0, limits),
            Objective::Local(r) => (r as i128, [0; 4]),
        };
        let mut winner = None;
        let cell = |i: usize, v: usize| i * w + v;
        let mut grid = vec![[NONE; 3]; (q.len() + 1) * w];
        for i in 0..=q.len() {
            for v in 0..w {
                let mut here = [NONE; 3];
                if reward != 0 || (i == 0 && self.flanks[v].0 <= gp) || (v == 0 && i <= qp) {
                    here[PAIR].price = 0;
                }
                if i != 0 {
                    let fee = if self.nodes[v].1 == q[i - 1] { -reward } else { costs.mismatch as i128 };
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
                let tail = self.flanks[v].1;
                if reward != 0 || (i == q.len() && tail <= gs) || (tail == 0 && q.len() - i <= qs) {
                    let id = self.nodes[v].0;
                    let order = if reward == 0 { (id, i) } else { (i, id) };
                    for (kind, entry) in here.iter().enumerate() {
                        let key = (entry.price, order, kind, v, i);
                        if winner.is_none_or(|old| key < old) { winner = Some(key); }
                    }
                }
            }
        }
        let (price, _, mut kind, mut v, mut i) = winner.unwrap();
        let score = usize::try_from(if reward == 0 { price } else { -price }).unwrap();
        let (end, stop) = (self.nodes[v].0, i);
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
        ids.reverse();
        steps.reverse();
        let runs = steps.chunk_by(|x, y| x == y).map(|s| Run { op: s[0], len: s.len() }).collect();
        Placement { start: self.nodes[v].0, end, alignment: Alignment {
            score, query: i..stop, walk: ids, runs,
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

#[test]
fn complete_matrix_matches_script_enumeration() {
    use super::intervals::{Objective::*, replay, tiny};
    super::differential::tiny_graphs(0xb427_6f90_fdc3_15ab, 140, |g, q| {
        let paths = g.paths().unwrap();
        let table = Reference::new(&g);
        for costs in [
            Costs { mismatch: 1, gaps: &[(0, 2)] },
            Costs { mismatch: 8, gaps: &[(0, 3), (4, 1)] },
        ] {
            for mode in [Prefix, Infix, Local(2), Local(9), Overlap([0; 4]),
                         Overlap([q.len() / 2, q.len().min(2), 2, 1])] {
                let want = tiny(&q, &paths, costs, mode).unwrap();
                replay(&q, &paths, costs, mode, &want);
                assert_eq!(table.region(&q, mode, costs), want, "{q:?} {g:?} {costs:?} {mode:?}");
            }
        }
    });
}
