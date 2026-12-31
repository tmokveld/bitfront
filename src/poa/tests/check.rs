//! Check a caller's view, including independent support reconstruction.
//! Also compiled by the progressive fuzz target.

use super::{choices, oracle::{S, T}, reference::State};
use crate::{graph::Dag, poa::Graph};
use std::collections::{BTreeMap, BTreeSet};

pub fn snapshot(dag: &Dag, state: &State) {
    let mut labels = BTreeMap::new();
    let mut rank = BTreeMap::from([(S, 0), (T, dag.nodes().len() + 1)]);
    for (i, (id, byte)) in dag.nodes().enumerate() {
        assert!(rank.insert(id, i + 1).is_none());
        assert!(labels.insert(id, byte).is_none());
    }
    assert_eq!(labels, state.nodes.iter().map(|(&id, n)| (id, n.0)).collect());
    let mut edges = dag.edges().collect::<Vec<_>>();
    for &(from, to) in &edges { assert!(rank[&from] < rank[&to]); }
    edges.sort_unstable();
    assert!(edges.into_iter().eq(state.edges.keys().copied()));
}

pub fn observe(g: &Graph, reads: &[&[u8]]) -> State {
    let mut state = State {
        order: g.columns().to_vec(),
        paths: g.paths().map(|path| path.to_vec()).collect(),
        rows: g.msa().map(|row| {
            assert_eq!(row.len(), g.columns().len());
            row.collect()
        }).collect(),
        ..State::default()
    };
    assert_eq!(g.node(S), None);
    assert_eq!(g.node(T), None);
    let mut rank = vec![None; state.order.len()];
    for (i, &col) in state.order.iter().enumerate() {
        assert!(rank[col].replace(i).is_none());
    }
    let mut members = BTreeSet::new();
    let mut counts = vec![0; g.dag().nodes().len()];
    for (id, byte) in g.dag().nodes() {
        let n = g.node(id).unwrap();
        assert_eq!(n.byte, byte);
        assert!(members.insert((n.column, n.byte)));
        assert!(state.nodes.insert(id, (byte, n.column, n.support)).is_none());
    }
    assert!(state.nodes.keys().copied().eq(1..=counts.len()));
    assert_eq!(g.node(counts.len() + 1), None);

    assert_eq!(state.paths.len(), reads.len());
    assert_eq!(state.rows.len(), reads.len());
    let mut covered = vec![false; rank.len()];
    for ((path, row), &read) in state.paths.iter().zip(&state.rows).zip(reads) {
        assert_eq!(path.len(), read.len());
        assert_eq!(row.len(), rank.len());
        assert!(row.iter().flatten().copied().eq(read.iter().copied()));
        let mut prev = S;
        let mut start = 0;
        for (&id, &byte) in path.iter().zip(read) {
            counts[id - 1] += 1;
            let n = state.nodes[&id];
            assert_eq!(n.0, byte);
            let index = rank[n.1].unwrap();
            assert!(index >= start);
            start = index + 1;
            covered[index] = true;
            assert_eq!(row[index], Some(byte));
            *state.edges.entry((prev, id)).or_default() += 1;
            prev = id;
        }
        *state.edges.entry((prev, T)).or_default() += 1;
    }
    assert!(covered.iter().all(|&yes| yes));
    assert!(counts.iter().all(|&n| n > 0));
    assert!(state.nodes.values().map(|n| n.2).eq(counts));
    assert_eq!(g.edges().len(), state.edges.len());
    let mut observed = BTreeMap::new();
    for e in g.edges() {
        assert!(observed.insert((e.from, e.to), e.support).is_none());
    }
    assert_eq!(observed, state.edges);
    snapshot(g.dag(), &state);
    let (walk, weights) = choices::expected(&state);
    let result = g.consensus().unwrap();
    assert_eq!(g.consensus_from_walk(&walk).unwrap(), result);
    assert_eq!(result.walk, walk);
    assert!(result.sequence.iter().copied().eq(walk.iter().map(|v| state.nodes[v].0)));
    assert_eq!(result.edge_support, weights);
    assert_eq!(result.total_support, weights.iter().map(|&w| w as u128).sum::<u128>());
    state
}
