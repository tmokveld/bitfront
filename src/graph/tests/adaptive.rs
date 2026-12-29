use super::{Aligner, Dag, Input, D, M, S, T};
use crate::graph::adaptive::{Engine, Force, Route};
use crate::graph::wave::Stop;
use crate::poa::Graph;

fn fork(n: usize) -> (Dag, Vec<u8>) {
    let mut q = (0..n).map(|i| (i * 73 % 251) as u8).collect::<Vec<_>>();
    let mut g = Input::chain(&q);
    // A real alternative, followed by a common suffix with a paid edit.
    let branch = n / 3;
    g.nodes.push((T - 1, 252));
    g.edges.extend([(branch, T - 1), (T - 1, branch + 2)]);
    q[branch] = 252;
    q[2 * n / 3] = 253;
    (Dag::new(&g.nodes, &g.edges).unwrap(), q)
}

fn wave(hit: bool) -> Route {
    Route { wave: Some(Ok(hit)), strips: false, engine: Some(Engine::Wave) }
}

#[test]
fn paid_branch_completes_global_score_and_canonical_walk() {
    let (dag, q) = fork(512);
    let mut a = Aligner::new(2, 5, 1).unwrap();
    assert_eq!(a.score(&q, &dag), Ok(2));
    assert_eq!(a.control.last, wave(true));
    let hit = a.align(&q, &dag).unwrap();
    assert_eq!(a.control.last, wave(true));
    assert_eq!(hit.walk[q.len() / 3], T - 1);
    assert_eq!(hit.score, 2);
    for (force, engine) in [
        (Force::Auto, Engine::Wave), (Force::Wave, Engine::Wave),
        (Force::Strips, Engine::Strips), (Force::Wide, Engine::Wide),
    ] {
        a.control.force = force;
        for k in [1, 2, 3, usize::MAX] {
            assert_eq!(a.score_at_most(&q, &dag, k), Ok((k >= 2).then_some(2)));
            assert_eq!(a.control.last.engine, Some(engine));
            if engine == Engine::Wave { assert_eq!(a.control.last, wave(k >= 2)); }
            assert_eq!(a.align_at_most(&q, &dag, k).unwrap().as_ref(), (k >= 2).then_some(&hit));
            assert_eq!(a.control.last.engine, Some(engine));
            if engine == Engine::Wave { assert_eq!(a.control.last, wave(k >= 2)); }
        }
    }
}

#[test]
fn a_failed_wave_retries_the_original_request_and_worker() {
    let (dag, q) = fork(512);
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let hard = [255; 512];
    let want = a.with_stride(&hard, &dag, 13).unwrap();
    let retry = |r: &Route| {
        assert!(matches!(r.wave, Some(Err(Stop::Price | Stop::Work))), "{r:?}");
        assert!(r.strips);
        assert_eq!(r.engine, Some(Engine::Strips));
    };
    for k in [want.score - 1, want.score, usize::MAX] {
        assert_eq!(a.score_at_most(&hard, &dag, k), Ok((k >= want.score).then_some(want.score)));
        retry(&a.control.last);
        assert_eq!(a.align_at_most(&hard, &dag, k).unwrap().as_ref(), (k >= want.score).then_some(&want));
        retry(&a.control.last);
    }
    assert_eq!(a.score(&q, &dag), Ok(2));
    assert_eq!(a.control.last, wave(true));
    let (short, q) = fork(64);
    assert_eq!(a.score(&q, &short), Ok(2));
    assert_eq!(a.control.last, Route { wave: None, strips: true, engine: Some(Engine::Strips) });
}

#[test]
fn progressive_additions_reconsider_the_current_dag() {
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut read = vec![b'A'; 512];
    let mut g = Graph::from_read(&read).unwrap();
    read[128] = b'C';
    assert_eq!(g.add(&mut a, &read).unwrap().score, 2);
    assert_eq!(a.control.last, wave(true));
    read[384] = b'G';
    let want = a.with_stride(&read, g.dag(), 23).unwrap();
    assert_eq!(g.add(&mut a, &read), Ok(want));
    assert_eq!(a.control.last, wave(true));
    assert_eq!(g.paths().len(), 3);
    assert_eq!(g.paths().last().unwrap()[128], 513);
    assert_eq!(g.node(513).unwrap().support, 2);
    let hard = [b'T'; 512];
    let want = a.with_stride(&hard, g.dag(), 23).unwrap();
    assert_eq!(g.add(&mut a, &hard), Ok(want));
    assert_eq!(a.control.last.engine, Some(Engine::Strips));
    assert_eq!(g.paths().len(), 4);
}

#[test]
fn a_wave_must_recover_prices_instead_of_the_first_greedy_parent() {
    let mut a = Aligner::new(2, 5, 1).unwrap();
    a.control.force = Force::Wave;
    let mut g = Graph::from_read(b"AA").unwrap();
    let hit = g.add(&mut a, b"A").unwrap();
    assert_eq!(a.control.last, wave(true));
    assert_eq!(hit.runs.iter().map(|run| run.op).collect::<Vec<_>>(), [D, M]);
    assert_eq!(g.paths().last().unwrap(), [2]);

    for (input, q) in [
        (Input::chain(b"BAABB"), &b"AA"[..]),
        (Input::chain(b"BB"), b"A"),
        (Input::new(b"ABC", &[(S, 1), (1, 2), (1, 3), (2, T), (3, T)]), b""),
        (Input::new(b"AA", &[(S, 1), (S, 2), (1, T), (2, T)]), b"A"),
        (Input::new(b"ABXG", &[(S, 1), (1, 2), (2, 4), (S, 3), (3, 4), (4, T)]), b"A"),
    ] {
        let mut dag = Dag::new(&input.nodes, &input.edges).unwrap();
        for _ in 0..2 {
            let want = a.with_stride(q, &dag, 1).unwrap();
            assert_eq!(a.align(q, &dag), Ok(want));
            assert_eq!(a.control.last, wave(true));
            dag.reverse_incoming();
        }
    }
}
