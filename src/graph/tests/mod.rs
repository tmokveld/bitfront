use super::{Aligner, Dag, Error, SINK, SOURCE};
use crate::affine::tests::oracle as affine_oracle;
use crate::Op::{self, Delete as D, Insert as I, Match as M, Mismatch as X};
use oracle::{Input, Model, S, T, minimum, replay, whole_gaps};

mod adaptive;
mod batch;
mod clipped;
mod differential;
pub(super) mod exhaustive;
mod intervals;
pub(crate) mod oracle;
mod placement;
mod pieces;
mod regions;
pub(crate) mod scripts;
mod scoring;
mod strands;
mod traceback;
mod walks;
mod whole;

const STANDARD: Model = (2, 5, 1);
const EXPENSIVE: Model = (15, 5, 1);
const MODELS: [Model; 3] = [STANDARD, (1, 0, 1), EXPENSIVE];

fn example(g: &Input, q: &[u8], model: Model, price: u128, walk: &[usize], steps: &[Op]) {
    let paths = g.paths().unwrap();
    let answers = paths.iter().map(|p| scripts::tiny(q, &p.text, model)).collect::<Vec<_>>();
    let (path, script) = scripts::winner(&paths, answers.iter());
    assert_eq!(minimum(&paths, q, model), price.try_into().ok());
    assert_eq!(script.price, price);
    assert_eq!(path.ids, walk);
    assert_eq!(script.steps, steps);
    assert_eq!(replay(q, &g.spell(walk), model, &script.runs()), price);
    let mut worker = Aligner::new(model.0, model.1, model.2).unwrap();
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let expected = price.try_into().ok();
    scoring::check(&mut worker, &dag, q, expected);
    if let Some(hit) = traceback::check(&mut worker, &dag, g, q, model, expected) {
        assert_eq!(hit.walk, walk);
        assert_eq!(hit.runs, script.runs());
    }
}

#[test]
fn an_open_deletion_can_lose_at_the_join_and_win_at_the_sink() {
    let g = Input::new(b"ACG", &[(S, 2), (S, 1), (1, 2), (2, 3), (3, T)]);
    assert_eq!(whole_gaps(b"A", b"C", STANDARD), Some(2));
    assert_eq!(whole_gaps(b"A", b"AC", STANDARD), Some(6));
    assert_eq!(whole_gaps(b"A", b"CG", STANDARD), Some(8));
    example(&g, b"A", STANDARD, 7, &[1, 2, 3], &[M, D, D]);
}

#[test]
fn the_best_prefix_and_open_deletion_come_from_different_predecessors() {
    // At G, X has the cheapest completed prefix (2). Opening there costs
    // 8. The dearer AB prefix (6) offers an extension from B for 7.
    let g = Input::new(b"ABXG", &[(S, 1), (1, 2), (2, 4), (S, 3), (3, 4), (4, T)]);
    assert_eq!(whole_gaps(b"A", b"XG", STANDARD), Some(8));
    example(&g, b"A", STANDARD, 7, &[1, 2, 4], &[M, D, D]);
}

#[test]
fn endpoint_edges_and_recombination_change_the_objective() {
    let mut g = Input::new(b"AC", &[(S, 1), (S, 2), (1, T), (2, T)]);
    example(&g, b"AC", STANDARD, 6, &[1], &[M, I]);
    g.edges.push((1, 2));
    example(&g, b"AC", STANDARD, 0, &[1, 2], &[M, M]);
    example(&g, b"A", STANDARD, 0, &[1], &[M]);
    example(&g, b"C", STANDARD, 0, &[2], &[M]);
    example(&Input::chain(b"ACGG"), b"AC", STANDARD, 7, &[1, 2, 3, 4], &[M, M, D, D]);

    let reads = Input::new(b"ACTGA", &[
        (S, 1), (1, 2), (2, 3), (3, T), (S, 4), (4, 2), (2, 5), (5, T),
    ]);
    assert_eq!(whole_gaps(b"ACA", b"ACT", STANDARD), Some(2));
    assert_eq!(whole_gaps(b"ACA", b"GCA", STANDARD), Some(2));
    example(&reads, b"ACA", STANDARD, 0, &[1, 2, 5], &[M, M, M]);

    // The range of legal lengths contains 2 but neither path has length 2.
    let jump = Input::new(b"AAA", &[(S, 1), (1, T), (1, 2), (2, 3), (3, T)]);
    example(&jump, b"AA", STANDARD, 6, &[1], &[I, M]);
}

#[test]
fn stable_ids_break_ties_even_when_the_spellings_coincide() {
    let mut g = Input {
        nodes: vec![(T - 1, b'A'), (9, b'A'), (3, b'C')],
        edges: vec![(S, T - 1), (T - 1, 3), (S, 9), (9, 3), (3, T)],
    };
    for _ in 0..2 {
        assert_eq!(g.paths().unwrap().len(), 2);
        example(&g, b"AC", STANDARD, 0, &[9, 3], &[M, M]);
        g.edges.reverse();
        g.nodes.reverse();
    }
    example(&Input::chain(b"AA"), b"A", STANDARD, 6, &[1, 2], &[D, M]);
}

#[test]
fn extension_precedes_a_cheaper_id_and_source_precedes_byte_ids() {
    // Both XAG and ACG cost two. At G, opening from A (1) loses
    // to extending from C (4), even at zero opening.
    let g = Input::new(b"AXACG", &[
        (S, 2), (2, 1), (1, 5), (S, 3), (3, 4), (4, 5), (5, T),
    ]);
    example(&g, b"A", (2, 0, 1), 2, &[3, 4, 5], &[M, D, D]);
    example(&Input::chain(b"A"), b"AAX", (2, 0, 1), 2, &[1], &[M, I, I]);
    let mut either = Input::chain(b"AA");
    either.edges.push((S, T));
    example(&either, b"A", STANDARD, 6, &[], &[I]);
}

#[test]
fn all_byte_labels_are_literal() {
    for byte in 0..=255 {
        let g = Input::chain(&[byte]);
        example(&g, &[byte], STANDARD, 0, &[1], &[M]);
        example(&g, &[!byte], STANDARD, 2, &[1], &[X]);
    }
}

#[test]
fn empty_paths_opposing_gaps_and_gaps_across_vertices() {
    let empty = Input::chain(b"");
    example(&empty, b"AAAA", STANDARD, 9, &[], &[I; 4]);
    example(&empty, b"", STANDARD, 0, &[], &[]);
    example(&Input::chain(b"C"), b"A", EXPENSIVE, 12, &[1], &[I, D]);
    example(&Input::chain(b"AAGGC"), b"AC", STANDARD, 8, &[1, 2, 3, 4, 5], &[M, D, D, D, M]);
    example(&Input::chain(b"\0\xff-N"), b"\0\xffnN", STANDARD, 2, &[1, 2, 3, 4], &[M, M, X, M]);
}

#[test]
fn exact_maximum_overflow_and_a_losing_oversized_candidate() {
    let max = usize::MAX;
    let empty = Input::chain(b"");
    example(&empty, b"A", (2, max - 1, 1), max as u128, &[], &[I]);
    example(&empty, b"A", (2, max, 1), max as u128 + 1, &[], &[I]);
    let mut g = Input::chain(b"A");
    g.edges.push((S, T));
    example(&g, b"A", (2, max, 1), 0, &[1], &[M]);
    example(&g, b"C", (max, max, max), max as u128, &[1], &[X]);
}

#[test]
fn malformed_graphs() {
    let cases = [
        Input::new(b"", &[]),
        Input::new(b"A", &[(1, T)]),
        Input::new(b"A", &[(S, 1)]),
        Input::new(b"A", &[(S, T)]),
        Input::new(b"AB", &[(S, 1), (1, T), (S, 2)]),
        Input::new(b"AB", &[(S, 1), (1, T), (2, 1)]),
        Input::new(b"AB", &[(S, 1), (1, 2), (2, 1), (2, T)]),
        Input::new(b"AB", &[(S, T), (1, 2), (2, 1)]),
        Input::new(b"A", &[(S, 1), (1, 1), (1, T)]),
        Input::new(b"A", &[(S, 1), (1, T), (S, 1)]),
        Input::new(b"", &[(S, T), (S, T)]),
        Input::new(b"A", &[(S, 1), (1, T), (1, S)]),
        Input::new(b"A", &[(S, 1), (1, T), (T, 1)]),
        Input::new(b"A", &[(S, 1), (1, T), (1, 2)]),
        Input::new(b"A", &[(S, 1), (1, T), (2, 1)]),
        Input { nodes: vec![(S, 0)], edges: vec![(S, T)] },
        Input { nodes: vec![(T, 0)], edges: vec![(S, T)] },
        Input { nodes: vec![(1, 0), (1, 1)], edges: vec![(S, 1), (1, T)] },
    ];
    for g in cases {
        assert!(g.paths().is_none(), "{g:?}");
        assert_eq!(Dag::new(&g.nodes, &g.edges).unwrap_err(), Error::InvalidGraph, "{g:?}");
    }
}

// Let the progressive tests inspect each individual read, without
// changing any public API or enabling a process-wide switch.
pub(crate) use super::adaptive::{Engine, Force};
pub(crate) use super::wave::Stop;

impl Aligner {
    pub(crate) fn force(&mut self, force: Force) { self.core.control.force = force; }

    pub(crate) fn route(&self) -> &super::adaptive::Route { &self.core.control.last }
}
