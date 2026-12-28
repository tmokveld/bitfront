use super::*;
use crate::{Run, graph::Aligner, poa::Graph};

fn worker() -> Aligner { Aligner::new(2, 5, 1).unwrap() }

fn branches() -> Graph {
    let mut g = Graph::from_read(b"AC").unwrap();
    g.add(&mut worker(), b"GT").unwrap();
    g
}

fn verify_retry(mut g: Graph, read: &[u8]) {
    let mut clean = branches();
    assert_eq!(g.add(&mut worker(), read).unwrap(), clean.add(&mut worker(), read).unwrap());
    assert_eq!(format!("{g:?}"), format!("{clean:?}"));
}

#[test]
fn acyclic_nodes_can_induce_a_column_cycle() {
    let mut g = branches();
    let before = format!("{g:?}");
    // AC and GT use columns 0,1. CG would add 1 -> 0. AG would add
    // 0 -> 0. Each would still have an acyclic byte graph.
    for from in [2, 1] {
        let plan = Plan { path: vec![from, 3], fresh: vec![], before: vec![] };
        let edges = plan.edges(&g.edges, g.layout.nodes.len()).unwrap();
        let nodes = g.dag().nodes().collect::<Vec<_>>();
        let arcs = edges.iter().map(|e| (e.from, e.to)).collect::<Vec<_>>();
        Dag::new(&nodes, &arcs).unwrap();
        assert_eq!(g.commit(plan), Err(InvalidGraph));
        assert_eq!(format!("{g:?}"), before);
    }
    verify_retry(g, b"TAG");
}

#[test]
fn invalid_proposals_never_change_the_graph() {
    let mut g = branches();
    let before = format!("{g:?}");
    for plan in [
        Plan { path: vec![5], fresh: vec![(0, 0)], before: vec![4] }, // invalid rank
        Plan { path: vec![5], fresh: vec![(0, 2)], before: vec![] }, // invalid column
        Plan { path: vec![1, 2, 1], fresh: vec![], before: vec![] }, // repeated source
        Plan { path: vec![1, 0], fresh: vec![], before: vec![] }, // invalid ID
        Plan { path: vec![1, 2], fresh: vec![(0, 0)], before: vec![] }, // disconnected byte
    ] {
        assert_eq!(g.commit(plan), Err(InvalidGraph));
        assert_eq!(format!("{g:?}"), before);
    }
    for (walk, op, len) in [
        (vec![1], Op::Match, 2), (vec![2, 1], Op::Delete, 2),
        (vec![1, 2], Op::Insert, 2), (vec![3, 4], Op::Match, 2),
    ] {
        let hit = Alignment { score: 0, query: 0..2, walk, runs: vec![Run { op, len }] };
        assert_eq!(g.record(b"AC", &hit), Err(InvalidGraph));
        assert_eq!(format!("{g:?}"), before);
    }
    verify_retry(g, b"ACCA");
}

#[test]
fn support_exhaustion_even_at_the_last_edge_is_transactional() {
    fn count(g: &mut Graph, index: usize) -> &mut usize {
        if index == 0 { return &mut g.layout.nodes[0].node.support; }
        let key = [(SOURCE, 1), (1, 2), (2, SINK)][index - 1];
        &mut g.edges.iter_mut().find(|e| (e.from, e.to) == key).unwrap().support
    }
    for index in 0..=3 {
        let mut g = branches();
        *count(&mut g, index) = usize::MAX;
        let before = format!("{g:?}");
        assert_eq!(g.add(&mut worker(), b"AC"), Err(InputTooLong));
        assert_eq!(format!("{g:?}"), before);
        *count(&mut g, index) = 1;
        verify_retry(g, b"ATC");
    }
}

#[test]
fn reject_exhausted_ids_dimensions_and_invalid_penalties() {
    assert_eq!(next_id(SINK - 2, 0), Ok(SINK - 1));
    assert_eq!(next_id(SINK - 2, 1), Err(InputTooLong));
    assert_eq!(next_id(SINK, 1), Err(InputTooLong));
    assert_eq!(plus(usize::MAX, 1), Err(InputTooLong));
    assert!(matches!(Plan::new(usize::MAX, 0, 0), Err(InputTooLong)));
    assert!(matches!(Plan::new(3, 2, 2), Err(InvalidGraph)));
    assert!(matches!(Plan::new(3, usize::MAX, 1), Err(InputTooLong)));
    for (x, o, e) in [(0, 1, 1), (1, 0, 0)] {
        assert!(matches!(Aligner::new(x, o, e), Err(Error::InvalidPenalties)));
    }
}

#[test]
fn merge_counts_in_stable_id_order() {
    use std::collections::BTreeMap;
    // IDs on the backbone deliberately decrease, then increase. Cover
    // every recombination of these steps as old and new paths.
    let route = [5, 3, 1, 6, 2, 4];
    let path = |mask: usize| route.iter().enumerate()
        .filter_map(|(i, &v)| (mask >> i & 1 != 0).then_some(v)).collect::<Vec<usize>>();
    let record = |counts: &mut BTreeMap<_, _>, walk: &[usize]| {
        let full = [&[SOURCE][..], walk, &[SINK]].concat();
        for pair in full.windows(2) {
            *counts.entry((pair[0], pair[1])).or_insert(0usize) += 1;
        }
    };
    let list = |counts: &BTreeMap<(usize, usize), usize>| counts.iter()
        .map(|(&(from, to), &support)| Edge { from, to, support }).collect::<Vec<_>>();
    for i in 0..64 {
        let mut counts = BTreeMap::new();
        record(&mut counts, &route);
        record(&mut counts, &path(i));
        let old = list(&counts);
        for j in 0..64 {
            let plan = Plan { path: path(j), fresh: vec![], before: vec![] };
            let mut expected = counts.clone();
            record(&mut expected, &plan.path);
            assert_eq!(plan.edges(&old, 6).unwrap(), list(&expected));
        }
    }
}

#[test]
fn support_only_updates_match_a_full_rebuild() {
    let mut g = Graph::from_read(b"AXC").unwrap();
    let mut a = worker();
    for (read, covered) in [
        (&b"BXD"[..], false), (b"AXD", true), (b"BXC", true),
        (b"AC", false), (b"AC", true), (b"X", false), (b"X", true),
        (b"", false), (b"", true), (b"AXC", true),
    ] {
        let hit = a.align(read, g.dag()).unwrap();
        let plan = g.layout.plan(read, &hit).unwrap();
        assert_eq!(plan.support(&g.layout, &g.edges).unwrap().is_some(), covered);
        let (layout, edges, dag) = plan.prepare(&g.layout, &g.edges).unwrap();
        let old = (g.layout.nodes.as_ptr(), g.edges.as_ptr());
        assert_eq!(g.add(&mut a, read), Ok(hit));
        assert_eq!(g.paths().last().unwrap(), plan.path);
        assert_eq!(g.edges(), edges);
        assert_eq!(format!("{:?}", g.layout), format!("{layout:?}"));
        assert_eq!(format!("{:?}", g.dag()), format!("{dag:?}"));
        if covered { assert_eq!(old, (g.layout.nodes.as_ptr(), g.edges.as_ptr())); }
    }
    let mut empty = Graph::from_read(&[]).unwrap();
    empty.add(&mut a, &[]).unwrap();
    assert_eq!(empty.edges(), [Edge { from: SOURCE, to: SINK, support: 2 }]);
}
