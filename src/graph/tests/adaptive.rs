use super::{Aligner, Dag, Input, D, I, M, S, T};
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
fn wavefronts_preserve_the_active_two_piece_cache() {
    use crate::affine::Gap;
    use crate::graph::TwoPieceAligner;

    let short = Gap { open: 0, extend: 3 };
    let long = Gap { open: 4, extend: 1 };
    let mut a = TwoPieceAligner::new(6, short, long).unwrap();
    let (dag, q) = fork(512);
    for (n, expected) in [(8, Engine::Wide), (64, Engine::Strips), (8, Engine::Wide)] {
        let (small, text) = fork(n);
        assert_eq!(a.align(&text, &small).unwrap().score, 6);
        assert_eq!(a.core.control.last.engine, Some(expected));
        let kept = a.core.capacities();
        assert_eq!((kept.0 > 0, kept.1 > 0), (n == 8, n == 64));
        assert_eq!(a.score_at_most(&q, &dag, 5), Ok(None));
        assert_eq!(a.core.control.last, wave(false));
        assert_eq!(a.core.capacities(), kept);
        assert_eq!(a.align(&q, &dag).unwrap().score, 6);
        assert_eq!(a.core.control.last, wave(true));
        assert_eq!(a.core.capacities(), kept);
    }
}

#[test]
fn paid_branch_completes_global_score_and_canonical_walk() {
    let (dag, q) = fork(512);
    let mut a = Aligner::new(2, 5, 1).unwrap();
    assert_eq!(a.score(&q, &dag), Ok(2));
    assert_eq!(a.core.control.last, wave(true));
    let hit = a.align(&q, &dag).unwrap();
    assert_eq!(a.core.control.last, wave(true));
    assert_eq!(hit.walk[q.len() / 3], T - 1);
    assert_eq!(hit.score, 2);
    for (force, engine) in [
        (Force::Auto, Engine::Wave), (Force::Wave, Engine::Wave),
        (Force::Strips, Engine::Strips), (Force::Wide, Engine::Wide),
    ] {
        a.core.control.force = force;
        for k in [1, 2, 3, usize::MAX] {
            assert_eq!(a.score_at_most(&q, &dag, k), Ok((k >= 2).then_some(2)));
            assert_eq!(a.core.control.last.engine, Some(engine));
            if engine == Engine::Wave { assert_eq!(a.core.control.last, wave(k >= 2)); }
            assert_eq!(a.align_at_most(&q, &dag, k).unwrap().as_ref(), (k >= 2).then_some(&hit));
            assert_eq!(a.core.control.last.engine, Some(engine));
            if engine == Engine::Wave { assert_eq!(a.core.control.last, wave(k >= 2)); }
        }
    }
}

#[test]
fn a_failed_wave_retries_the_original_request_and_worker() {
    let (dag, q) = fork(512);
    let mut a = Aligner::new(2, 5, 1).unwrap();
    for prefix in [0, 256] {
        let mut hard = q.clone();
        hard[prefix..].fill(255);
        let want = a.with_stride(&hard, &dag, 13).unwrap();
        // Every unavailable byte needs a mismatch or an insertion.
        // Both graph paths have the same length as the query, so each
        // insertion also requires a deletion.
        assert_eq!(want.score, 2 * (q.len() - prefix));
        let fork_id = if prefix == 0 { q.len() / 3 + 1 } else { T - 1 };
        assert_eq!(want.walk[q.len() / 3], fork_id);
        let retry = |r: &Route| {
            if prefix == 0 {
                assert_eq!(r.wave, Some(Err(Stop::Progress)));
                assert!(r.strips);
                assert_eq!(r.engine, Some(Engine::Strips));
            } else { exhausted(r); }
        };
        for k in [want.score - 1, want.score, want.score + 1, usize::MAX] {
            assert_eq!(a.score_at_most(&hard, &dag, k), Ok((k >= want.score).then_some(want.score)));
            retry(&a.core.control.last);
            assert_eq!(a.align_at_most(&hard, &dag, k).unwrap().as_ref(), (k >= want.score).then_some(&want));
            retry(&a.core.control.last);
        }
    }
    assert_eq!(a.score(&q, &dag), Ok(2));
    assert_eq!(a.core.control.last, wave(true));
    let (short, q) = fork(64);
    let want = a.with_stride(&q, &short, 7).unwrap();
    assert_eq!(a.score(&q, &short), Ok(2));
    direct(&a.core.control.last);
    assert_eq!(a.align(&q, &short).unwrap(), want);
    direct(&a.core.control.last);
    for k in [1, 2, 3] {
        assert_eq!(a.score_at_most(&q, &short, k), Ok((k >= 2).then_some(2)));
        direct(&a.core.control.last);
        assert_eq!(a.align_at_most(&q, &short, k).unwrap().as_ref(), (k >= 2).then_some(&want));
        direct(&a.core.control.last);
    }
}

#[test]
fn an_unaffordable_shortcut_cannot_claim_the_window_at_a_join() {
    let q = [b'A'; 512];
    let mut g = Input::chain(&q);
    g.edges.push((32, 481));
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let want = a.with_stride(&q, &dag, 19).unwrap();
    assert_eq!(want.score, 0);
    assert!(want.walk.iter().copied().eq(1..=q.len()));
    // The shortcut also matches its next byte for free, but it leaves
    // only 31 letters for 479 query bytes. It cannot finish within
    // either budget. Only the long path needs a slot at this join.
    for k in [0, usize::MAX] {
        assert_eq!(a.score_at_most(&q, &dag, k), Ok(Some(0)));
        assert_eq!(a.core.control.last, wave(true));
        assert_eq!(a.align_at_most(&q, &dag, k).unwrap().as_ref(), Some(&want));
        assert_eq!(a.core.control.last, wave(true));
    }
}

#[test]
fn two_distant_arrivals_can_both_win_at_zero_cost() {
    use crate::affine::Gap;
    use crate::graph::TwoPieceAligner;
    let mut g = Input::chain(&[b'A'; 768]);
    // Each jump skips 256 bytes. Taking exactly one spells the query.
    // At the first join the two arrivals are 256 diagonals
    // apart. Neither can be discarded on the basis of remaining length.
    g.edges.extend([(32, 289), (353, 610)]);
    let check = |dag: &Dag, force, route| {
        let q = [b'A'; 512];
        let mut one = Aligner::new(2, 5, 1).unwrap();
        let a = Gap { open: 0, extend: 3 };
        let b = Gap { open: 4, extend: 1 };
        let mut two = TwoPieceAligner::new(6, a, b).unwrap();
        one.core.control.force = force;
        two.core.control.force = force;
        assert_eq!(one.score_prefix_at_most(&q, dag, 0), Ok(Some(0)));
        assert_eq!(one.core.control.last, route);
        let hit = one.align_prefix_at_most(&q, dag, 0).unwrap().unwrap();
        assert_eq!(one.core.control.last, route);
        // With a free suffix the smaller end is 512 on the chain.
        assert_eq!((hit.start, hit.end, hit.alignment.score), (S, 512, 0));
        assert!(hit.alignment.walk.iter().copied().eq(1..=512));

        assert_eq!(two.score_at_most(&q, dag, 0), Ok(Some(0)));
        assert_eq!(two.core.control.last, route);
        let hit = two.align_at_most(&q, dag, 0).unwrap().unwrap();
        assert_eq!(two.core.control.last, route);
        // Globally the second shortcut wins at the last join. The
        // predecessor with ID 353 takes priority over 609.
        assert_eq!(hit.score, 0);
        assert!(hit.walk.iter().copied().eq((1..=353).chain(610..=768)));
        assert_eq!(hit.runs.iter().map(|r| (r.op, r.len)).collect::<Vec<_>>(), [(M, 512)]);
    };
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    check(&dag, Force::Auto, wave(true));

    // Eight additional walks spelling C cannot affect either answer.
    // They reduce the slot share below the distance between arrivals.
    for z in 1..=8 {
        g.nodes.push((T - z, b'C'));
        g.edges.extend([(S, T - z), (T - z, T)]);
    }
    let narrow = Dag::new(&g.nodes, &g.edges).unwrap();
    check(&narrow, Force::Auto, Route {
        wave: Some(Err(Stop::Width)), strips: true, engine: Some(Engine::Strips),
    });
    check(&narrow, Force::Wave, wave(true));
}

#[test]
fn fees_fit_but_the_winning_price_needs_wide_rows() {
    use crate::affine::Gap;
    use crate::graph::{Ends, TwoPieceAligner, adaptive::Worker};
    fn check<const N: usize, const F: usize>(
        worker: &mut Worker<N, F>, dag: &Dag, ends: Ends,
    ) {
        // Each paid byte differs. In a free-end mode the whole query
        // can be inserted at the source. Global needs both gaps.
        let gap = 65_534 + 64;
        let price = if ends == Ends::Global { 2 * gap } else { gap };
        let wide = Route { wave: None, strips: true, engine: Some(Engine::Wide) };
        for k in [price - 1, price, price + 1, usize::MAX] {
            let want = (k >= price).then_some(price);
            assert_eq!(worker.score(ends, &[255; 64], dag, k), Ok(want));
            assert_eq!(worker.control.last, wide);
            let hit = worker.place(ends, &[255; 64], dag, k).unwrap();
            assert_eq!(worker.control.last, wide);
            assert_eq!(hit.map(|p| p.alignment.score), want);
        }
    }
    let (dag, _) = fork(64);
    let mut one = Aligner::new(65_535, 65_534, 1).unwrap();
    for ends in [Ends::Global, Ends::Prefix, Ends::Infix] {
        check(&mut one.core, &dag, ends);
    }
    let a = Gap { open: 65_534, extend: 1 };
    let b = Gap { open: 65_530, extend: 2 };
    let mut two = TwoPieceAligner::new(65_535, a, b).unwrap();
    for ends in [Ends::Global, Ends::Prefix, Ends::Infix] {
        check(&mut two.core, &dag, ends);
    }
}

#[test]
#[ignore = "extended release check through all three engines"]
fn wavefront_then_strips_then_wide_in_one_call() {
    let n = 4096;
    let (dag, _) = fork(n);
    let q = vec![255; n];
    // No equal pair and every complete walk has n bytes. Two opposing
    // gaps cost 65,536, cheaper than pairing any of their bytes.
    let mut a = Aligner::new(32, 0, 8).unwrap();
    let retry = Route { wave: Some(Err(Stop::Progress)), strips: true, engine: Some(Engine::Wide) };
    assert_eq!(a.score_at_most(&q, &dag, 65_535), Ok(None));
    assert_eq!(a.core.control.last, retry);
    let hit = a.align_at_most(&q, &dag, 65_536).unwrap().unwrap();
    assert_eq!(a.core.control.last, retry);
    assert_eq!(hit.score, 65_536);
    assert!(hit.walk.iter().copied().eq(1..=n));
    assert_eq!(hit.runs.iter().map(|r| (r.op, r.len)).collect::<Vec<_>>(), [(I, n), (D, n)]);
}

#[test]
fn a_costly_prefix_can_fool_the_forecast_but_not_the_cutoff() {
    let (dag, mut q) = fork(512);
    q[..5].fill(255);
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let want = a.with_stride(&q, &dag, 19).unwrap();
    assert_eq!(want.score, 12);
    // At small caller limits the trial can certify even a miss.
    // Larger limits keep the forecast and retry the original request.
    for k in [6, 11, 12, 13, 50, usize::MAX] {
        let expected = if k <= 13 { wave(k >= 12) } else {
            Route { wave: Some(Err(Stop::Progress)), strips: true, engine: Some(Engine::Strips) }
        };
        assert_eq!(a.score_at_most(&q, &dag, k), Ok((k >= 12).then_some(12)));
        assert_eq!(a.core.control.last, expected);
        assert_eq!(a.align_at_most(&q, &dag, k).unwrap().as_ref(), (k >= 12).then_some(&want));
        assert_eq!(a.core.control.last, expected);
    }
}

#[test]
fn progressive_additions_reconsider_the_current_dag() {
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut read = vec![b'A'; 512];
    let mut g = Graph::from_read(&read).unwrap();
    read[128] = b'C';
    assert_eq!(g.add(&mut a, &read).unwrap().score, 2);
    assert_eq!(a.core.control.last, wave(true));
    read[384] = b'G';
    let want = a.with_stride(&read, g.dag(), 23).unwrap();
    assert_eq!(g.add(&mut a, &read), Ok(want));
    assert_eq!(a.core.control.last, wave(true));
    assert_eq!(g.paths().len(), 3);
    assert_eq!(g.paths().last().unwrap()[128], 513);
    assert_eq!(g.node(513).unwrap().support, 2);
    let hard = [b'T'; 512];
    let want = a.with_stride(&hard, g.dag(), 23).unwrap();
    assert_eq!(g.add(&mut a, &hard), Ok(want));
    assert_eq!(a.core.control.last.engine, Some(Engine::Strips));
    assert_eq!(g.paths().len(), 4);
}

#[test]
fn a_wave_must_recover_prices_instead_of_the_first_greedy_parent() {
    let mut a = Aligner::new(2, 5, 1).unwrap();
    a.core.control.force = Force::Wave;
    let mut g = Graph::from_read(b"AA").unwrap();
    let hit = g.add(&mut a, b"A").unwrap();
    assert_eq!(a.core.control.last, wave(true));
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
            assert_eq!(a.core.control.last, wave(true));
            dag.reverse_incoming();
        }
    }
}

// The callers have already checked these answers against enumeration
// of whole spelled walks and every edit script. Require actual completion
// on each engine, so an exact fallback cannot hide a broken attempt.
pub(super) fn engines<const N: usize, const F: usize>(
    core: &mut crate::graph::adaptive::Worker<N, F>, ends: crate::graph::Ends,
    dag: &Dag, q: &[u8], cuts: (usize, usize), want: &crate::graph::Alignment,
) {
    for (force, engine) in [
        (Force::Wave, Engine::Wave), (Force::Strips, Engine::Strips), (Force::Wide, Engine::Wide),
    ] {
        core.control.force = force;
        let price = want.score;
        let check = |r: &Route, hit: bool| {
            assert_eq!(r.engine, Some(engine), "{force:?} {r:?} {q:?} {dag:?}");
            if engine == Engine::Wave { assert_eq!(r, &wave(hit)); }
        };
        let limits = [price, price.saturating_sub(1), price.saturating_add(1), usize::MAX];
        let count = if dag.width() <= 3 { limits.len() } else { 1 };
        for &k in &limits[..count] {
            assert_eq!(core.score(ends, q, dag, k), Ok((k >= price).then_some(price)));
            check(&core.control.last, k >= price);
            let result = core.place(ends, q, dag, k).unwrap();
            check(&core.control.last, k >= price);
            assert_eq!(result.as_ref().map(|p| &p.alignment), (k >= price).then_some(want),
                       "{force:?} {q:?} {dag:?}");
            if let Some(p) = result { assert_eq!((p.start, p.end), cuts); }
        }
    }
    core.control.force = Force::Auto;
    // Ignore the small-input dispatch threshold. Every trial limit takes
    // several passes, so unoptimized builds check a part of the panel.
    let skip = cfg!(debug_assertions) && !(want.score + dag.width()).is_multiple_of(7);
    if !q.is_empty() && !skip { crate::graph::strip::tests::both_widths(core, ends, dag, q, cuts, want); }
}

fn direct(r: &Route) {
    assert_eq!(r, &Route { wave: None, strips: true, engine: Some(Engine::Strips) });
}

fn exhausted(r: &Route) {
    assert!(matches!(r.wave, Some(Err(Stop::Price | Stop::Work | Stop::Queue | Stop::History))), "{r:?}");
    assert!(r.strips);
    assert_eq!(r.engine, Some(Engine::Strips));
}

#[test]
fn an_open_insertion_spans_two_strip_refills_and_a_partial_last_slab() {
    use crate::affine::Gap;
    use crate::graph::{Ends, TwoPieceAligner, adaptive::Worker};

    fn check<const N: usize, const F: usize>(
        core: &mut Worker<N, F>, ends: Ends, cuts: (usize, usize), cost: usize,
    ) {
        let g = Input::chain(b"ZABCDEFGHIJKLMNOPX");
        let dag = Dag::new(&g.nodes, &g.edges).unwrap();
        // 16,385 bytes. Two strips per slab, one live lane in the last.
        let mut q = b"ABCDEFGH".to_vec();
        q.resize(8 + 16_369, 255);
        q.extend(b"IJKLMNOP");
        core.control.force = Force::Wide;
        let want = core.place(ends, &q, &dag, usize::MAX).unwrap().unwrap();
        assert_eq!(core.control.last.engine, Some(Engine::Wide));
        assert_eq!((want.start, want.end), cuts);
        assert_eq!(want.alignment.score, cost);
        core.control.force = Force::Auto;
        assert_eq!(core.place(ends, &q, &dag, cost), Ok(Some(want)));
        direct(&core.control.last);
        assert_eq!(core.score(ends, &q, &dag, cost - 1), Ok(None));
        direct(&core.control.last);
    }

    let mut single = Aligner::new(11, 5, 1).unwrap();
    check(&mut single.core, Ends::Prefix, (S, 17), 16_374 + 6);
    check(&mut single.core, Ends::Infix, (1, 17), 16_374);
    let short = Gap { open: 0, extend: 3 };
    let long = Gap { open: 5, extend: 1 };
    let mut two = TwoPieceAligner::new(11, short, long).unwrap();
    check(&mut two.core, Ends::Global, (S, 18), 16_374 + 2 * 3);
    check(&mut two.core, Ends::Prefix, (S, 17), 16_374 + 3);
    check(&mut two.core, Ends::Infix, (1, 17), 16_374);
}

#[test]
fn free_ends_and_interior_starts_on_a_paid_branch() {
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut wide = Aligner::new(2, 5, 1).unwrap();
    wide.core.control.force = Force::Wide;
    for (score, path, limited, bounded, start) in [
        (Aligner::score_prefix as fn(&mut Aligner, &[u8], &Dag) -> _,
         Aligner::align_prefix as fn(&mut Aligner, &[u8], &Dag) -> _,
         Aligner::score_prefix_at_most as fn(&mut Aligner, &[u8], &Dag, usize) -> _,
         Aligner::align_prefix_at_most as fn(&mut Aligner, &[u8], &Dag, usize) -> _, 0),
        (Aligner::score_infix, Aligner::align_infix,
         Aligner::score_infix_at_most, Aligner::align_infix_at_most, 17),
    ] {
        for n in [1536, 192] {
            let (dag, text) = fork(n);
            let end = n - 33;
            let q = &text[start..end];
            let want = path(&mut wide, q, &dag).unwrap();
            assert_eq!((want.start, want.end, want.alignment.score), (start, end, 2));
            assert!(want.alignment.walk.contains(&(T - 1)));
            let check = |r: &Route, hit| if n == 192 { direct(r) } else { assert_eq!(r, &wave(hit)) };
            assert_eq!(score(&mut a, q, &dag), Ok(2));
            check(&a.core.control.last, true);
            assert_eq!(path(&mut a, q, &dag).unwrap(), want);
            check(&a.core.control.last, true);
            for k in [1, 2, 3] {
                assert_eq!(limited(&mut a, q, &dag, k), Ok((k >= 2).then_some(2)));
                check(&a.core.control.last, k >= 2);
                assert_eq!(bounded(&mut a, q, &dag, k).unwrap().as_ref(), (k >= 2).then_some(&want));
                check(&a.core.control.last, k >= 2);
            }
            if n == 192 { continue; }
            let mut hard = q.to_vec();
            hard[q.len() / 2..].fill(255);
            let other = path(&mut wide, &hard, &dag).unwrap();
            let cost = other.alignment.score;
            for k in [cost - 1, cost, cost + 1, usize::MAX] {
                assert_eq!(limited(&mut a, &hard, &dag, k), Ok((k >= cost).then_some(cost)));
                exhausted(&a.core.control.last);
                let result = bounded(&mut a, &hard, &dag, k).unwrap();
                assert_eq!(result.as_ref(), (k >= cost).then_some(&other));
                exhausted(&a.core.control.last);
            }
        }
    }
}

#[test]
fn a_paid_gap_inside_a_short_infix_with_several_forks() {
    let text = (0..408).map(|i| (73 * i % 251) as u8).collect::<Vec<_>>();
    let mut g = Input::chain(&text);
    let mut q = text[11..393].to_vec();
    // More than five independent bubbles. The spelling and the walk
    // disagree with the original chain at every one of them.
    for j in 0..8 {
        let v = 37 + 48 * j;
        let id = T - 1 - j;
        g.nodes.push((id, 252));
        g.edges.extend([(v - 1, id), (id, v + 1)]);
        q[v - 1 - 11] = 252;
    }
    q.splice(184..184, [254, 255]);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut wide = Aligner::new(2, 5, 1).unwrap();
    wide.core.control.force = Force::Wide;
    let want = wide.align_infix(&q, &dag).unwrap();
    assert_eq!((want.start, want.end, want.alignment.score), (11, 393, 7));
    assert_eq!(want.alignment.walk.iter().filter(|&&v| v > 408).count(), 8);
    for k in [6, 7, 8, usize::MAX] {
        assert_eq!(a.score_infix_at_most(&q, &dag, k), Ok((k >= 7).then_some(7)));
        assert_eq!(a.core.control.last, wave(k >= 7));
        let got = a.align_infix_at_most(&q, &dag, k).unwrap();
        assert_eq!(got.as_ref(), (k >= 7).then_some(&want));
        assert_eq!(a.core.control.last, wave(k >= 7));
    }
}

#[test]
fn an_unpromising_infix_restarts_with_the_original_cutoff() {
    let g = Input::chain(&[b'A'; 1536]);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let mut q = [b'A'; 1024];
    q[512..].fill(b'X');
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut wide = Aligner::new(2, 5, 1).unwrap();
    wide.core.control.force = Force::Wide;
    let want = wide.align_infix(&q, &dag).unwrap();
    assert_eq!((want.start, want.end, want.alignment.score), (S, 512, 517));
    let retry = Route { wave: Some(Err(Stop::Words)), strips: true, engine: Some(Engine::Strips) };
    for k in [516, 517, 518, usize::MAX] {
        assert_eq!(a.score_infix_at_most(&q, &dag, k), Ok((k >= 517).then_some(517)));
        assert_eq!(a.core.control.last, retry);
        let got = a.align_infix_at_most(&q, &dag, k).unwrap();
        assert_eq!(got.as_ref(), (k >= 517).then_some(&want));
        assert_eq!(a.core.control.last, retry);
    }
    // Suppress the forecast for a real trial at the caller's limit.
    assert_eq!(a.align_infix_at_most(&q, &dag, 0), Ok(None));
    assert_eq!(a.core.control.last, wave(false));
    q.fill(b'A');
    let hit = a.align_infix(&q, &dag).unwrap();
    assert_eq!((hit.start, hit.end, hit.alignment.score), (S, 1024, 0));
    assert_eq!(a.core.control.last, wave(true));
}

#[test]
fn an_inconclusive_byte_trial_cannot_reject_an_affordable_tail() {
    // At unit prices the byte ceiling is 239. Every C costs at least
    // one. Inserting them all ties with substitutions and stops first.
    let input = Input::chain(&[b'A'; 511]);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let mut a = Aligner::new(1, 0, 1).unwrap();
    for price in [240, 239, 238] {
        let mut q = [b'A'; 511];
        let end = q.len() - price;
        q[end..].fill(b'C');
        let want = crate::graph::Placement {
            start: S, end,
            alignment: crate::graph::Alignment {
                score: price, query: 0..q.len(), walk: (1..=end).collect(),
                runs: vec![crate::Run { op: M, len: end }, crate::Run { op: I, len: price }],
            },
        };
        for k in [price - 1, price, price + 1] {
            assert_eq!(a.score_infix_at_most(&q, &dag, k), Ok((price <= k).then_some(price)));
            assert!(matches!(a.core.control.last.wave, Some(Err(_))));
            let got = a.align_infix_at_most(&q, &dag, k).unwrap();
            assert_eq!(got.as_ref(), (price <= k).then_some(&want));
            assert!(matches!(a.core.control.last.wave, Some(Err(_))));
        }
    }
}

#[test]
fn a_costly_head_with_an_exact_suffix_keeps_the_smaller_trial() {
    let input = Input::chain(&[b'A'; 512]);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let mut q = [b'A'; 512];
    q[..55].fill(b'C');
    let mut full = Aligner::new(2, 5, 1).unwrap();
    full.core.control.force = Force::Strips;
    let want = full.align_prefix(&q, &dag).unwrap();
    assert_eq!((want.alignment.score, want.end), (60, 457));

    // Both routes finish in strips. On a fresh worker a full second
    // attempt would retain as many cells as the forced full solve.
    let mut a = Aligner::new(2, 5, 1).unwrap();
    assert_eq!(a.align_prefix_at_most(&q, &dag, 60), Ok(Some(want)));
    assert!(matches!(a.core.control.last, Route { wave: Some(Err(_)), engine: Some(Engine::Strips), .. }));
    let packed = a.core.capacities().1;
    assert!(packed > 0 && packed < full.core.capacities().1);
}

#[test]
fn mutually_exclusive_arms_do_not_count_as_room_for_an_infix() {
    let n = 1152;
    let mut query = vec![b'A'; n];
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut wide = Aligner::new(2, 5, 1).unwrap();
    wide.core.control.force = Force::Wide;
    query[n / 4] = b'X';
    for len in [n - 64, n - 119] {
        let mut g = Input::chain(&vec![b'A'; n]);
        g.edges.push((32, n + 1));
        for i in 1..=len {
            g.nodes.push((n + i, b'A'));
            if i > 1 { g.edges.push((n + i - 1, n + i)); }
        }
        g.edges.push((n + len, n - 31));
        let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
        dag.reverse_incoming();
        let want = wide.align_infix(&query, &dag).unwrap();
        assert_eq!((want.start, want.end, want.alignment.score), (S, n, 2));
        for k in [1, 2, 3, usize::MAX] {
            assert_eq!(a.score_infix_at_most(&query, &dag, k), Ok((k >= 2).then_some(2)));
            assert_eq!(a.core.control.last, wave(k >= 2));
            let hit = a.align_infix_at_most(&query, &dag, k).unwrap();
            assert_eq!(hit.as_ref(), (k >= 2).then_some(&want));
            assert_eq!(a.core.control.last, wave(k >= 2));
        }
    }
}

#[test]
fn both_gap_lines_pay_and_the_same_worker_restarts_in_strips() {
    use crate::affine::Gap;
    use crate::graph::TwoPieceAligner;
    let short = Gap { open: 0, extend: 3 };
    let long = Gap { open: 4, extend: 1 };
    let mut a = TwoPieceAligner::new(6, short, long).unwrap();
    let mut wide = TwoPieceAligner::new(6, long, short).unwrap();
    wide.core.control.force = Force::Wide;
    for n in [1536, 192] {
        let (dag, mut q) = fork(n);
        q.splice(n / 2..n / 2, [255; 8]);
        q.insert(n / 6, 255);
        let want = wide.align(&q, &dag).unwrap();
        assert_eq!(want.score, 3 + 12 + 6);
        assert!(want.walk.contains(&(T - 1)));
        assert!(Aligner::new(6, 0, 3).unwrap().score(&q, &dag).unwrap() > want.score);
        assert!(Aligner::new(6, 4, 1).unwrap().score(&q, &dag).unwrap() > want.score);
        let check = |r: &Route, hit| if n == 192 { direct(r) } else { assert_eq!(r, &wave(hit)) };
        assert_eq!(a.score(&q, &dag), Ok(21));
        check(&a.core.control.last, true);
        assert_eq!(a.align(&q, &dag).unwrap(), want);
        check(&a.core.control.last, true);
        for k in [20, 21, 22] {
            assert_eq!(a.score_at_most(&q, &dag, k), Ok((k >= 21).then_some(21)));
            check(&a.core.control.last, k >= 21);
            assert_eq!(a.align_at_most(&q, &dag, k).unwrap().as_ref(), (k >= 21).then_some(&want));
            check(&a.core.control.last, k >= 21);
        }
        if n == 192 { continue; }
        let mut hard = q.clone();
        hard[n / 2..].fill(255);
        let other = wide.align(&hard, &dag).unwrap();
        let cost = other.score;
        for k in [cost - 1, cost, cost + 1, usize::MAX] {
            assert_eq!(a.score_at_most(&hard, &dag, k), Ok((k >= cost).then_some(cost)));
            exhausted(&a.core.control.last);
            assert_eq!(a.align_at_most(&hard, &dag, k).unwrap().as_ref(), (k >= cost).then_some(&other));
            exhausted(&a.core.control.last);
        }
    }
}

#[test]
fn both_lines_launch_and_finish_with_free_graph_ends() {
    use crate::affine::Gap;
    use crate::graph::{Ends, TwoPieceAligner};

    let short = Gap { open: 0, extend: 3 };
    let long = Gap { open: 4, extend: 1 };
    let mut two = TwoPieceAligner::new(2, short, long).unwrap();
    let mut wide = TwoPieceAligner::new(2, long, short).unwrap();
    wide.core.control.force = Force::Wide;
    for (end, from) in [(Ends::Prefix, 0), (Ends::Infix, 17)] {
        for n in [1536, 192] {
            let (dag, text) = fork(n);
            let stop = n - 33;
            let mut q = text[from..stop].to_vec();
            // The branch has already joined. The long line must
            // continue through the insertion, then pay one mismatch.
            q.splice(n / 2..n / 2, [255; 5]);
            let want = wide.core.place(end, &q, &dag, usize::MAX).unwrap().unwrap();
            assert_eq!((want.start, want.end, want.alignment.score), (from, stop, 11));
            assert!(want.alignment.walk.contains(&(T - 1)));
            for k in [10, 11, 12, usize::MAX] {
                let check = |r: &Route| {
                    if n == 192 { direct(r); } else { assert_eq!(r, &wave(k >= 11)); }
                };
                assert_eq!(two.core.score(end, &q, &dag, k), Ok((k >= 11).then_some(11)));
                check(&two.core.control.last);
                let got = two.core.place(end, &q, &dag, k).unwrap();
                check(&two.core.control.last);
                assert_eq!(got.as_ref(), (k >= 11).then_some(&want));
            }
        }
    }
}
