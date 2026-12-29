use super::{MODELS, Model, S, STANDARD, State, T, Table, check::{observe, snapshot}, streams};
use crate::{Op, Run, graph::{Aligner, Alignment, Dag, Error}, poa::{Edge, Graph}};

fn worker((x, o, e): Model) -> Aligner { Aligner::new(x, o, e).unwrap() }

// Each forced solver owns the entire stream. A wrong tie can change
// the next graph even when every reported score was correct. Count
// trace retries separately. Scores must finish on the selected route.
pub(super) fn alternatives(
    seed: &[u8], model: Model,
) -> impl FnMut(&[&[u8]], &Alignment, &State) -> usize {
    use crate::graph::tests::{Engine, Force, Stop};
    let mut streams = [
        (Force::Wave, Engine::Wave), (Force::Strips, Engine::Strips), (Force::Wide, Engine::Wide),
    ].map(|(force, engine)| {
        let mut aligner = worker(model);
        aligner.force(force);
        (Graph::from_read(seed).unwrap(), aligner, engine)
    });
    move |reads, hit, expected| {
        let read = reads.last().unwrap();
        let mut retries = 0;
        for (graph, aligner, engine) in &mut streams {
            assert_eq!(aligner.score(read, graph.dag()), Ok(hit.score));
            assert_eq!(aligner.route().engine, Some(*engine), "{:?}", aligner.route());
            let actual = graph.add(aligner, read).unwrap();
            let route = aligner.route();
            if *engine == Engine::Wave && route.wave == Some(Err(Stop::History)) {
                assert!(route.strips);
                assert_eq!(route.engine, Some(Engine::Strips));
                retries += 1;
            } else {
                assert_eq!(route.engine, Some(*engine), "{route:?}");
            }
            assert_eq!(actual, *hit);
            assert_eq!(observe(graph, reads), *expected);
        }
        retries
    }
}

pub(super) fn compare(reads: &[&[u8]], model: Model) {
    let mut check = alternatives(reads[0], model);
    let mut table = Table::first(reads[0]);
    let mut g = Graph::from_read(reads[0]).unwrap();
    let mut a = worker(model);
    let mut expensive = worker((usize::MAX, usize::MAX, usize::MAX));
    for (i, &read) in reads.iter().enumerate() {
        if i != 0 {
            let before = table.state();
            let old = g.snapshot().unwrap();
            let (price, walk, runs) = before.best(read, model);
            let price = usize::try_from(price).unwrap();
            assert_eq!(a.score(read, g.dag()), Ok(price));
            let hit = a.align(read, g.dag()).unwrap();
            assert_eq!((hit.score, &hit.walk, &hit.runs), (price, &walk, &runs));
            assert_eq!(hit.query, 0..read.len());
            assert_eq!(a.score_at_most(read, &old, price), Ok(Some(price)));
            if price > 0 { assert_eq!(a.align_at_most(read, g.dag(), price - 1), Ok(None)); }
            for stride in 1..=read.len().max(1) {
                assert_eq!(a.with_stride(read, &old, stride).unwrap(), hit);
            }

            // Every possible spelling is shorter. A mandatory gap alone
            // exceeds the largest representable cost.
            let too_long = vec![0; before.nodes.len() + 1];
            assert_eq!(g.add(&mut expensive, &too_long), Err(Error::ScoreOverflow));
            assert_eq!(observe(&g, &reads[..i]), before);
            assert_eq!(g.add(&mut a, read).unwrap(), hit);
            snapshot(&old, &before);
            table.record(read, &walk, &runs);
            assert_eq!(check(&reads[..=i], &hit, &table.state()), 0);
            assert_eq!(a.align_at_most(read, &old, price).unwrap(), Some(hit));
        }
        let state = observe(&g, &reads[..=i]);
        assert_eq!(state, table.state(), "{reads:?} {i} {model:?}");
        snapshot(&g.snapshot().unwrap(), &state);
        assert_eq!(a.score(read, g.dag()), Ok(0));
    }
}

#[test]
fn through_three_reads() { streams(3, compare); }

#[test]
#[ignore = "8,400 progressive constructions including all 32,214 prefixes"]
fn through_four_reads() { streams(4, compare); }

#[test]
fn endpoint_tie_alternative_reuse_bypasses_and_recombination() {
    let mut g = Graph::from_read(b"AA").unwrap();
    let mut a = worker(STANDARD);
    let old = g.snapshot().unwrap();
    assert_eq!(a.score(b"", &old), Ok(7));
    let hit = g.add(&mut a, b"A").unwrap();
    assert_eq!(hit.walk, [1, 2]);
    assert_eq!(hit.runs, [Run { op: Op::Delete, len: 1 }, Run { op: Op::Match, len: 1 }]);
    assert_eq!(g.paths().next_back().unwrap(), &[2]);
    assert!(g.edges().contains(&Edge { from: S, to: 2, support: 1 }));
    assert!(!g.edges().iter().any(|e| e.from == 1 && e.to == T));
    assert_eq!(a.score(b"A", &old), Ok(6));
    assert_eq!(a.score(b"A", g.dag()), Ok(0));
    assert_eq!(g.msa().next().unwrap().nth(1), Some(Some(b'A')));

    for reads in [
        [b"ACT".as_slice(), b"GCA", b"ACA", b"GCT"],
        [b"AC", b"GT", b"AT", b"AT"],
        [b"", b"\0-\xff", b"", b"\0-\xff"],
        [b"AC", b"TAC", b"TACG", b"TG"],
        [b"ACG", b"CG", b"A", b"AG"],
        [b"AAGGC", b"AC", b"AGC", b"AGC"],
        [b"AA", b"A", b"AAA", b"AAAA"],
    ] {
        for model in MODELS { compare(&reads, model); }
    }
}

#[test]
fn manual_dag_frozen_and_growing_graph_share_a_worker() {
    let mut a = worker(STANDARD);
    let mut g = Graph::from_read(b"ACT").unwrap();
    let original = g.snapshot().unwrap();
    g.add(&mut a, b"GCA").unwrap();
    let manual = Dag::new(
        &[(5, b'A'), (2, b'C'), (1, b'A'), (3, b'T'), (4, b'G')],
        &[(2, 5), (S, 1), (1, 2), (S, 4), (4, 2), (2, 3), (3, T), (5, T)],
    ).unwrap();
    let hit = a.align(b"ACA", &manual).unwrap();
    assert_eq!((hit.score, &hit.walk[..]), (0, &[1, 2, 5][..]));
    assert_eq!(a.score(b"ACA", &original), Ok(2));
    assert_eq!(g.add(&mut a, b"ACA").unwrap(), hit);
    assert_eq!(g.paths().last().unwrap(), &[1, 2, 5]);
    let frozen = g.snapshot().unwrap();
    g.add(&mut a, b"").unwrap();
    drop(g);
    assert_eq!(a.align(b"ACA", &frozen).unwrap(), hit);
    assert_eq!(a.score(b"", &frozen), Ok(8));
}

#[test]
fn long_additions_use_current_columns_and_remain_transactional() {
    let seed: Vec<u8> = (0..=255).cycle().take(512).collect();
    let mut g = Graph::from_read(&seed).unwrap();
    let mut a = worker(STANDARD);
    let mut costly = worker((usize::MAX, usize::MAX, usize::MAX));
    let mut reads = vec![seed.as_slice()];
    let mut shifted = seed.clone();
    shifted.splice(0..0, [42; 13]);
    shifted.splice(301..301, [255; 55]);
    let mut alt = seed.clone();
    alt[356] ^= 255;
    let far = vec![100; 512];
    for read in [&seed, &shifted, &alt, &seed, &far, &seed] {
        let previous = observe(&g, &reads);
        let old = g.snapshot().unwrap();
        let hit = a.align(read, &old).unwrap();
        let impossible = vec![0; g.columns().len() + 1];
        assert_eq!(g.add(&mut costly, &impossible), Err(Error::ScoreOverflow));
        assert_eq!(observe(&g, &reads), previous);
        assert_eq!(g.add(&mut a, read).unwrap(), hit);
        reads.push(read.as_slice());
        snapshot(&old, &previous);
        assert_eq!(a.align(read, &old).unwrap(), hit);
        observe(&g, &reads);
    }
}
