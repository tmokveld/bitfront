use crate::graph::tests::{oracle, scripts};
use crate::Op::{self, Delete as D, Insert as I, Match as M, Mismatch as X};
use oracle::{Model, S, T};
use reference::{State, Table};
use std::collections::BTreeMap;

mod check;
mod choices;
mod construction;
mod consensus;
mod reference;
mod stress;

const STANDARD: Model = (2, 5, 1);
const MODELS: [Model; 3] = [STANDARD, (1, 0, 1), (15, 5, 1)];

fn step(table: &mut Table, read: &[u8], model: Model, price: u128, ids: &[usize], ops: &[Op]) -> State {
    let (cost, walk, runs) = table.state().best(read, model);
    assert_eq!((cost, walk.as_slice()), (price, ids));
    assert!(runs.iter().flat_map(|r| std::iter::repeat_n(r.op, r.len)).eq(ops.iter().copied()));
    table.record(read, &walk, &runs);
    table.state()
}

#[test]
fn reference_uses_the_second_a_and_preserves_both_starts() {
    let mut table = Table::first(b"AA");
    let state = step(&mut table, b"A", STANDARD, 6, &[1, 2], &[D, M]);
    assert_eq!(state.nodes, BTreeMap::from([(1, (b'A', 0, 1)), (2, (b'A', 1, 2))]));
    assert_eq!(state.paths, [vec![1, 2], vec![2]]);
    assert_eq!(state.edges, BTreeMap::from([((S, 1), 1), ((S, 2), 1), ((1, 2), 1), ((2, T), 2)]));
    assert_eq!(state.rows[1], [None, Some(b'A')]);
    let state = step(&mut table, b"", STANDARD, 6, &[2], &[D]);
    assert_eq!(state.edges[&(S, T)], 1);
    assert_eq!(state.rows[2], [None, None]);
}

#[test]
fn reference_reuses_the_alt_even_when_paired_to_a_different_byte() {
    let mut table = Table::first(b"AC");
    step(&mut table, b"GT", STANDARD, 4, &[1, 2], &[X, X]);
    let state = step(&mut table, b"AT", STANDARD, 2, &[1, 2], &[M, X]);
    assert_eq!(state.nodes[&4], (b'T', 1, 2));
    assert_eq!(state.nodes.len(), 4);
    assert_eq!(state.paths, [vec![1, 2], vec![3, 4], vec![1, 4]]);
    assert_eq!(state.edges[&(1, 4)], 1);
    assert_eq!(state.edges[&(4, T)], 2);
}

#[test]
fn reference_inserts_before_deletion_and_keeps_empty_reads() {
    let mut table = Table::first(b"C");
    let state = step(&mut table, b"A", MODELS[2], 12, &[1], &[I, D]);
    assert_eq!(state.order, [1, 0]);
    assert_eq!(state.rows, [vec![None, Some(b'C')], vec![Some(b'A'), None]]);
    assert_eq!(state.edges, BTreeMap::from([((S, 1), 1), ((S, 2), 1), ((1, T), 1), ((2, T), 1)]));
    let mut empty = Table::first(b"");
    step(&mut empty, b"", STANDARD, 0, &[], &[]);
    let state = step(&mut empty, b"\0-\xff", STANDARD, 8, &[], &[I, I, I]);
    assert_eq!(state.edges[&(S, T)], 2);
    assert_eq!(state.rows, [vec![None; 3], vec![None; 3], vec![Some(0), Some(45), Some(255)]]);
}

#[test]
fn reference_recombines_and_bypasses() {
    let mut table = Table::first(b"ACT");
    step(&mut table, b"GCA", STANDARD, 4, &[1, 2, 3], &[X, M, X]);
    let state = step(&mut table, b"ACA", STANDARD, 0, &[1, 2, 5], &[M; 3]);
    assert_eq!(state.paths, [vec![1, 2, 3], vec![4, 2, 5], vec![1, 2, 5]]);
    assert_eq!(state.nodes[&2].2, 3);
    let mut table = Table::first(b"AAGGC");
    let state = step(&mut table, b"AC", STANDARD, 8, &[1, 2, 3, 4, 5], &[M, D, D, D, M]);
    assert_eq!(state.edges[&(1, 5)], 1);
    assert_eq!(state.rows[1], [Some(b'A'), None, None, None, Some(b'C')]);
}

fn streams(through: usize, mut visit: impl FnMut(&[&[u8]], Model)) {
    const READS: [&[u8]; 7] = [b"", b"A", b"C", b"AA", b"AC", b"CA", b"CC"];
    fn enumerate(n: usize, prefix: &mut Vec<&[u8]>, visit: &mut impl FnMut(&[&[u8]])) {
        if n == 0 {
            visit(prefix);
        } else {
            for read in READS {
                prefix.push(read);
                enumerate(n - 1, prefix, visit);
                prefix.pop();
            }
        }
    }
    let mut total = 0;
    for model in MODELS {
        let (mut count, mut prefixes) = (0, 0);
        for len in 1..=through {
            let before = count;
            enumerate(len, &mut Vec::new(), &mut |reads| {
                count += 1;
                prefixes += reads.len();
                visit(reads, model);
            });
            assert_eq!(count - before, 7usize.pow(len as u32));
        }
        assert_eq!((count, prefixes), if through == 4 { (2800, 10738) } else { (399, 1134) });
        eprintln!("{model:?} {count} streams, {prefixes} prefixes");
        total += count;
    }
    assert_eq!(total, if through == 4 { 8400 } else { 1197 });
}

#[test]
fn parent_assignments_from_read_paths() {
    // Labels and stored traversal counts are irrelevant to this oracle.
    let check = |paths: &[&[usize]], walk: &[usize], edges: &[usize]| {
        let n = paths.iter().flat_map(|p| p.iter().copied()).max().unwrap_or(0);
        let input = State {
            paths: paths.iter().map(|s| s.to_vec()).collect(),
            order: (0..n).collect(),
            nodes: (1..=n).map(|id| (id, (0, id - 1, 0))).collect(),
            ..State::default()
        };
        assert_eq!(choices::expected(&input), (walk.to_vec(), edges.to_vec()));
    };
    check(&[&[], &[]], &[], &[2]);
    check(&[&[], &[1]], &[1], &[1, 1]);
    check(&[&[1, 4], &[1, 4], &[1, 2, 3, 4]], &[1, 4], &[3, 2, 3]);
    check(&[&[1, 4], &[1, 2, 3, 4]], &[1, 2, 3, 4], &[2, 1, 1, 1, 2]);
    check(&[&[2, 3], &[1, 3]], &[1, 3], &[1, 1, 2]);
    check(&[&[1, 3], &[2, 3], &[2, 4]], &[2, 3], &[2, 1, 2]);
}
