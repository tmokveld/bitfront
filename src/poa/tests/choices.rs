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
