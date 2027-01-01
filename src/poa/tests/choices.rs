//! Independent consensus from observed paths and column order.
//! Never consult prepared topology, stored supports or production choices.

use super::{oracle::{S, T}, reference::State};
use std::{cmp::Reverse, collections::BTreeMap};

type Counts = BTreeMap<usize, BTreeMap<usize, usize>>;
type Parents = BTreeMap<usize, usize>;

// Enumerate complete assignments of one parent per vertex. Compare the
// vectors of local preferences in column order. At the first difference
// both assignments have the same choices for all earlier vertices.
// Rewalk each assigned prefix from scratch to price it.
fn exhaustive(order: &[usize], counts: &Counts) -> Parents {
    let size = order.iter().map(|v| counts[v].len()).product::<usize>();
    (0..size).map(|mut index| {
        order.iter().map(|&v| {
            let n = counts[&v].len();
            let p = counts[&v].keys().nth(index % n).unwrap();
            index /= n;
            (v, *p)
        }).collect::<Parents>()
    }).max_by_key(|parents| {
        order.iter().map(|v| {
            let p = parents[v];
            let mut prefix = 0u128;
            let mut at = p;
            while at != S {
                prefix += counts[&at][&parents[&at]] as u128;
                at = parents[&at];
            }
            (counts[v][&p], prefix, Reverse(p))
        }).collect::<Vec<_>>()
    }).unwrap()
}

pub fn expected(s: &State) -> (Vec<usize>, Vec<usize>) {
    let mut counts = Counts::new();
    for path in &s.paths {
        let mut p = S;
        for &v in path.iter().chain([&T]) {
            *counts.entry(v).or_default().entry(p).or_default() += 1;
            p = v;
        }
    }
    let mut ranks = vec![0; s.order.len()];
    for (r, &c) in s.order.iter().enumerate() { ranks[c] = r; }
    let mut order: Vec<_> = s.nodes.keys().copied().collect();
    order.sort_by_key(|id| ranks[s.nodes[id].1]);
    order.push(T);

    // Larger graphs can have exponentially many assignments. Filter on
    // counts first, then prefix sums, then take the first remaining ID.
    let mut scores = BTreeMap::from([(S, 0u128)]);
    let mut parents = Parents::new();
    for &v in &order {
        let choices = &counts[&v];
        let highest = *choices.values().max().unwrap();
        let mut tied = choices.keys().filter(|p| choices[*p] == highest);
        let best = tied.clone().map(|p| scores[p]).max().unwrap();
        let &p = tied.find(|p| scores[*p] == best).unwrap();
        parents.insert(v, p);
        scores.insert(v, best + highest as u128);
    }
    // This includes every prefix of the seven-word exhaustive panel.
    if s.nodes.len() <= 8 && s.paths.len() <= 4 {
        assert_eq!(parents, exhaustive(&order, &counts));
    }
    let mut walk = Vec::new();
    let mut weights = Vec::new();
    let mut v = T;
    while v != S {
        let p = parents[&v];
        weights.push(counts[&v][&p]);
        if p != S { walk.push(p); }
        v = p;
    }
    walk.reverse();
    weights.reverse();
    (walk, weights)
}

// Price complete paths from the reference rows, without a recurrence.
// Bound enumeration by vertex count even on arbitrary fuzz inputs.
pub fn additive(g: &crate::poa::Graph, s: &State, key: u8) {
    use crate::poa::{ConsensusError, ConsensusMethod, ConsensusWeights};
    if s.nodes.len() > 10 { return; }
    let paths = s.input().paths().unwrap();
    let one = ConsensusWeights {
        edge_weight: i64::from(key & 7) - 3,
        node_weight: i64::from((key >> 3) & 7) - 3,
        min_edge_support: usize::from(key >> 6),
    };
    for w in [ConsensusWeights::default(), one] {
        let winner = paths.iter().filter_map(|path| {
            let mut last = S;
            let mut value = 0i128;
            for &v in path.ids.iter().chain([&T]) {
                let count = s.edges[&(last, v)];
                if count < w.min_edge_support { return None; }
                let node = s.nodes.get(&v).map_or(0, |n| n.2);
                value += count as i128 * w.edge_weight as i128 + node as i128 * w.node_weight as i128;
                last = v;
            }
            Some((value, path))
        }).max_by(|(x, a), (y, b)| {
            x.cmp(y).then_with(|| b.ids.iter().rev().cmp(a.ids.iter().rev()))
        });
        let got = g.consensus_with(ConsensusMethod::Weighted(w));
        if w == ConsensusWeights::default() {
            assert_eq!(got, g.consensus_with(ConsensusMethod::HeaviestPath));
        }
        let callback = g.consensus_by(|e| {
            let dest = g.node(e.to).map_or(0, |n| n.support);
            (e.support >= w.min_edge_support).then_some(
                e.support as i128 * w.edge_weight as i128 + dest as i128 * w.node_weight as i128,
            )
        });
        assert_eq!(callback, got);
        match winner {
            None => assert_eq!(got, Err(ConsensusError::NoPath)),
            Some((_, path)) => {
                let c = got.unwrap();
                assert_eq!(c.walk, path.ids);
                assert_eq!(c.sequence, path.text);
                let counts = [S].iter().chain(&path.ids).zip(path.ids.iter().chain([&T]))
                    .map(|(&p, &v)| s.edges[&(p, v)]).collect::<Vec<_>>();
                assert_eq!(c.edge_support, counts);
                assert_eq!(c.total_support, counts.iter().map(|&n| n as u128).sum::<u128>());
                assert_eq!(c, g.consensus_from_walk(&path.ids).unwrap());
            }
        }
    }
}

// A whole-read heuristic need not maximize a sum of local scores.
// Replay it against independent gapped rows and their edge counts.
pub fn robust(g: &crate::poa::Graph, s: &State) {
    let method = crate::poa::ConsensusMethod::Robust;
    let old = g.consensus().unwrap();
    let c = g.consensus_with(method).unwrap();
    let spelling: Vec<_> = c.walk.iter().map(|v| s.nodes[v].0).collect();
    let counts: Vec<_> = [S].iter().chain(&c.walk).zip(c.walk.iter().chain([&T]))
        .map(|(&p, &v)| s.edges[&(p, v)]).collect();
    assert_eq!(c.sequence, spelling);
    assert_eq!(c.edge_support, counts);
    assert_eq!(c.total_support, counts.iter().map(|&x| x as u128).sum::<u128>());
    assert_eq!(c, g.consensus_from_walk(&c.walk).unwrap());
    assert_eq!(c, g.consensus_with(method).unwrap());
    assert_eq!(g.consensus().unwrap(), old);
}
