use super::{Aligner, Dag, Error, Input, S, SINK, SOURCE, T, example};
use super::super::{Cell, scalar};
use crate::Op::{Delete as D, Insert as I, Match as M, Mismatch as X};

pub(super) fn check(a: &mut Aligner, dag: &Dag, q: &[u8], expected: Option<usize>) {
    assert_eq!(a.score(q, dag), expected.ok_or(Error::ScoreOverflow), "{q:?} {dag:?}");
    let Some(price) = expected else {
        assert_eq!(a.score_at_most(q, dag, usize::MAX), Ok(None));
        return;
    };
    if price > 0 { assert_eq!(a.score_at_most(q, dag, price - 1), Ok(None)); }
    for k in price..=price.saturating_add(1) {
        assert_eq!(a.score_at_most(q, dag, k), Ok(Some(price)));
    }
}

pub(super) fn validate(input: &Input, valid: bool) {
    let prepared = Dag::new(&input.nodes, &input.edges);
    if !valid {
        assert_eq!(prepared.unwrap_err(), Error::InvalidGraph, "{input:?}");
        return;
    }
    let dag = prepared.unwrap();
    assert_eq!((SOURCE, SINK), (S, T));
    assert_eq!(dag.width(), input.nodes.len() + 1);
    assert_eq!(dag.id(0), S);
    let mut edges = Vec::new();
    for v in 1..=dag.width() {
        let to = if v == dag.width() { T } else {
            assert!(input.nodes.contains(&(dag.id(v), dag.byte(v))));
            dag.id(v)
        };
        for &p in dag.incoming(v) {
            assert!(p < v);
            edges.push((dag.id(p), to));
        }
    }
    let mut expected = input.edges.clone();
    edges.sort_unstable();
    expected.sort_unstable();
    assert_eq!(edges, expected);
}

#[test]
fn every_orientation_on_three_nodes_including_cycles() {
    // All 16 possible arcs respecting endpoints, including self loops.
    for mask in 0..1u32 << 16 {
        let mut g = Input::new(b"CBA", &[]);
        for from in 0..=3 {
            for (i, to) in [1, 2, 3, T].into_iter().enumerate() {
                if mask & (1 << (4 * from + i)) != 0 { g.edges.push((from, to)); }
            }
        }
        g.nodes.reverse();
        g.edges.reverse();
        validate(&g, g.paths().is_some());
    }
}

#[test]
fn reject_invalid_penalties_and_unaddressable_storage() {
    for (x, o, e) in [(0, 0, 1), (1, 0, 0), (0, usize::MAX, 0)] {
        assert!(matches!(Aligner::new(x, o, e), Err(Error::InvalidPenalties)));
    }
    let mut cache = Vec::new();
    let mut spill = Vec::new();
    for (w, h) in [(usize::MAX, 2), (isize::MAX as usize / size_of::<Cell>() + 1, 1)] {
        assert!(matches!(scalar::storage::<1>(&mut cache, &mut spill, w, h), Err(Error::InputTooLong)));
    }
    assert_eq!((cache.capacity(), spill.capacity()), (0, 0));
}

#[test]
fn extreme_prices_and_reuse_after_overflow() {
    let max = usize::MAX;
    let one = Input::chain(b"A");
    example(&one, b"", (max, 0, max), max as u128, &[1], &[D]);
    example(&one, b"C", (max, 0, max), max as u128, &[1], &[X]);
    example(&one, b"C", (max, 0, max / 2), max as u128 - 1, &[1], &[I, D]);
    example(&one, b"CA", (max, 1, max - 1), max as u128, &[1], &[I, M]);
    example(&one, b"CC", (max, 0, max), 2 * max as u128, &[1], &[I, X]);
    let dag = Dag::new(&one.nodes, &one.edges).unwrap();
    let mut worker = Aligner::new(max, 0, max).unwrap();
    for _ in 0..3 {
        check(&mut worker, &dag, b"CC", None);
        check(&mut worker, &dag, b"", Some(max));
        check(&mut worker, &dag, b"A", Some(0));
    }
}

#[test]
fn two_score_rows_even_for_long_queries_and_no_retained_outlier() {
    let chain = |n| {
        let input = Input::chain(&vec![b'A'; n]);
        Dag::new(&input.nodes, &input.edges).unwrap()
    };
    let small = chain(3);
    let large = chain(40_000);
    let mut worker = Aligner::new(2, 5, 1).unwrap();
    check(&mut worker, &small, b"AAA", Some(0));
    assert_eq!(worker.core.scratch.len(), 2 * small.width());
    let capacity = worker.core.scratch.capacity();
    check(&mut worker, &small, &vec![b'A'; 4096], Some(4098));
    assert_eq!(worker.core.scratch.capacity(), capacity);
    check(&mut worker, &large, b"A", Some(40_004));
    assert_eq!(worker.core.scratch.capacity(), capacity);
    check(&mut worker, &small, b"", Some(8));
}
