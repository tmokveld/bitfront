//! Refuse memory at every point of a graph call. Each call must return
//! the exact answer or report the shortage. It must never claim a miss.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

use bitfront::affine::Gap;
use bitfront::graph::{Aligner, Dag, Error, FreeEnds, LocalAligner, OverlapError, SINK, SOURCE, TwoPieceAligner};
use bitfront::poa::Graph;

#[derive(Clone, Copy)]
enum Rule { Never, Only(usize), From(usize), Above(usize) }

thread_local! {
    static RULE: Cell<Rule> = const { Cell::new(Rule::Never) };
    static COUNT: Cell<usize> = const { Cell::new(0) };
}

struct Strict;

#[global_allocator]
static STRICT: Strict = Strict;

fn refuse(size: usize) -> bool {
    let n = COUNT.get();
    COUNT.set(n + 1);
    match RULE.get() {
        Rule::Never => false,
        Rule::Only(k) => n == k,
        Rule::From(k) => n >= k,
        Rule::Above(bytes) => size > bytes,
    }
}

unsafe impl GlobalAlloc for Strict {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        if refuse(l.size()) { std::ptr::null_mut() } else { unsafe { System.alloc(l) } }
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        if refuse(n) { std::ptr::null_mut() } else { unsafe { System.realloc(p, l, n) } }
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) { unsafe { System.dealloc(p, l) } }
}

// Lift the rule before any assertion needs memory of its own.
fn under<R>(rule: Rule, call: impl FnOnce() -> R) -> (R, usize) {
    COUNT.set(0);
    RULE.set(rule);
    let answer = call();
    RULE.set(Rule::Never);
    (answer, COUNT.get())
}

// A chain with one alternative byte and optionally a distant shortcut.
fn fork(n: usize, shortcut: bool) -> (Dag, Vec<u8>) {
    let mut q: Vec<u8> = (0..n).map(|i| (i * 73 % 251) as u8).collect();
    let mut nodes: Vec<_> = q.iter().enumerate().map(|(i, &b)| (i + 1, b)).collect();
    let mut edges: Vec<_> = (1..n).map(|v| (v, v + 1)).collect();
    edges.extend([(SOURCE, 1), (n, SINK), (n / 3, n + 1), (n + 1, n / 3 + 2)]);
    if shortcut { edges.push((1, n)); }
    nodes.push((n + 1, 252));
    q[n / 3] = 252;
    (Dag::new(&nodes, &edges).unwrap(), q)
}

// Every refusal in turn, first alone and then with all later ones. The
// same worker has to recover without any help. Unoptimized builds are
// hundreds of times slower and try every fifth.
fn each<W, A: PartialEq + std::fmt::Debug>(
    fresh: impl Fn() -> W, call: impl Fn(&mut W) -> Result<A, Error>,
) -> (usize, usize) {
    let (want, count) = under(Rule::Never, || call(&mut fresh()));
    let want = want.unwrap();
    let (mut exact, mut short) = (0, 0);
    for k in (0..count).step_by(if cfg!(debug_assertions) { 5 } else { 1 }) {
        for rule in [Rule::Only(k), Rule::From(k)] {
            let mut worker = fresh();
            match under(rule, || call(&mut worker)).0 {
                Ok(got) => { assert_eq!(got, want); exact += 1; }
                Err(e) => { assert_eq!(e, Error::InputTooLong); short += 1; }
            }
            if matches!(rule, Rule::Only(_)) { assert_eq!(call(&mut worker).as_ref(), Ok(&want)); }
        }
    }
    (exact, short)
}

// The shortest query that starts with a wavefront. It finishes the
// first query and refuses the others after some work.
macro_rules! never_a_false_miss {
    ($name:ident, $new:expr, $score:ident, $align:ident) => {
        #[test]
        fn $name() {
            let (dag, mut easy) = fork(384, false);
            easy[300] = 254;
            let (mut mixed, mut late) = (easy.clone(), easy.clone());
            for i in (150..380).step_by(12) { mixed[i] = 254; }
            late[225..].fill(255);
            let mut total = (0, 0);
            let best = $new.$score(&easy, &dag, 9).unwrap().unwrap();
            for (q, k) in [(&easy, best - 1), (&easy, best), (&mixed, 999), (&late, 999)] {
                let score = each(|| $new, |a| a.$score(q, &dag, k));
                let align = each(|| $new, |a| a.$align(q, &dag, k));
                total.0 += score.0 + align.0;
                total.1 += score.1 + align.1;
            }
            // Refusals have to end both in another engine and in an error.
            assert!(total.0 > 20 && total.1 > 20, "{total:?}");
        }
    };
}

fn one() -> Aligner { Aligner::new(2, 5, 1).unwrap() }

fn two() -> TwoPieceAligner {
    TwoPieceAligner::new(4, Gap { open: 6, extend: 2 }, Gap { open: 24, extend: 1 }).unwrap()
}

never_a_false_miss!(global_calls_survive_refusals, one(), score_at_most, align_at_most);
never_a_false_miss!(prefix_calls_survive_refusals, one(), score_prefix_at_most, align_prefix_at_most);
never_a_false_miss!(infix_calls_survive_refusals, one(), score_infix_at_most, align_infix_at_most);
never_a_false_miss!(two_piece_calls_survive_refusals, two(), score_at_most, align_at_most);

never_a_false_miss!(two_piece_prefix_survives_refusals, two(), score_prefix_at_most, align_prefix_at_most);
never_a_false_miss!(two_piece_infix_survives_refusals, two(), score_infix_at_most, align_infix_at_most);

#[test]
fn moving_band_storage_is_optional() {
    let (dag, mut q) = fork(2048, true);
    // A mismatch above the wavefront price range sends this directly
    // to strips. The shortcut makes the first trial broad.
    let fresh = || Aligner::new(33, 5, 1).unwrap();
    q[67] = 255;
    let cost = fresh().score(&q, &dag).unwrap();
    for (exact, short) in [
        each(fresh, |a| a.score_at_most(&q, &dag, cost - 1)),
        each(fresh, |a| a.align_at_most(&q, &dag, cost)),
    ] {
        assert!(exact > 0 && short > 0);
    }
}

#[test]
fn infix_word_scan_can_abandon_any_reservation() {
    let mut q = (0..198).map(|i| (i * 37 % 251) as u8).collect::<Vec<_>>();
    let mut nodes = vec![252; 1200];
    nodes[730..730 + q.len()].copy_from_slice(&q);
    let nodes = nodes.into_iter().enumerate().map(|(i, b)| (i + 1, b)).collect::<Vec<_>>();
    let edges = (0..1200).map(|i| (i, i + 1)).chain([(1200, SINK)]).collect::<Vec<_>>();
    let dag = Dag::new(&nodes, &edges).unwrap();
    q[127] = 255;
    assert_eq!(one().score_infix(&q, &dag), Ok(2));
    for (exact, short) in [
        each(one, |a| a.score_infix_at_most(&q, &dag, 1)),
        each(one, |a| a.align_infix_at_most(&q, &dag, 2)),
    ] {
        assert!(exact > 0 && short > 0);
    }
    // The batch table needs 38,432 bytes. Its heads, an individual
    // scan and a score ring all fit below this allocation ceiling.
    #[cfg(not(target_family = "wasm"))]
    {
        use bitfront::graph::batch::{self, Mode, Scoring};
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let mut batch = batch::Aligner::new(Scoring { mode: Mode::Infix, ..Scoring::default() }).unwrap();
        let reads = [q.as_slice(); 8];
        let scores = pool.install(|| under(Rule::Above(16_384), || batch.score_batch(&reads, &dag)).0);
        assert!(scores.iter().all(|s| *s == Ok(Some(2))));
        assert_eq!(batch.score_batch(&reads, &dag), scores);
    }
}

#[test]
fn two_regions_reserve_only_the_winning_path() {
    // Both copies qualify at price two. On a warm worker the score
    // and path passes need the same scan storage. Only the selected
    // end may reserve a walk and a vector of edit runs.
    let mut q = (0..198).map(|i| (i * 37 % 251) as u8).collect::<Vec<_>>();
    let mut text = vec![252; 1600];
    text[..198].copy_from_slice(&q);
    text[1402..].copy_from_slice(&q);
    let nodes = text.into_iter().enumerate().map(|(i, b)| (i + 1, b)).collect::<Vec<_>>();
    let edges = (0..1600).map(|i| (i, i + 1)).chain([(1600, SINK)]).collect::<Vec<_>>();
    let dag = Dag::new(&nodes, &edges).unwrap();
    q[127] = 255;
    let mut a = one();
    let hit = a.align_infix(&q, &dag).unwrap();
    assert_eq!((hit.start, hit.end, hit.alignment.score), (0, 198, 2));
    let (score, scan) = under(Rule::Never, || a.score_infix(&q, &dag));
    assert_eq!(score, Ok(2));
    let (miss, below) = under(Rule::Never, || a.align_infix_at_most(&q, &dag, 1));
    assert_eq!((miss, below), (Ok(None), scan));
    let (path, recovered) = under(Rule::Never, || a.align_infix_at_most(&q, &dag, 2));
    assert_eq!(path, Ok(Some(hit)));
    assert_eq!(recovered, scan + 2);
}

#[test]
fn a_refused_second_region_never_approves_the_first() {
    // Lower marks visit the last copy first. It costs two. A failure
    // while tracing the winner must never promote the other end.
    let q = (0..198).map(|i| (i * 37 % 251) as u8).collect::<Vec<_>>();
    let mut text = vec![252; 1600];
    text[..198].copy_from_slice(&q);
    text[1402..].copy_from_slice(&q);
    text[1402 + 127] = 255;
    let nodes = text.into_iter().enumerate().map(|(i, b)| (i + 1, b)).collect::<Vec<_>>();
    let edges = (0..1600).map(|i| (i, i + 1)).chain([(1600, SINK)]).collect::<Vec<_>>();
    let dag = Dag::new(&nodes, &edges).unwrap();
    let call = |a: &mut Aligner| a.align_infix_at_most(&q, &dag, 2);
    let (want, count) = under(Rule::Never, || call(&mut one()));
    let hit = want.as_ref().unwrap().as_ref().unwrap();
    assert_eq!((hit.start, hit.end, hit.alignment.score), (0, 198, 0));
    assert_eq!(under(Rule::Only(count - 1), || call(&mut one())).0, want);
    for (exact, short) in [each(one, call), each(one, |a| a.score_infix_at_most(&q, &dag, 0))] {
        assert!(exact > 0 && short > 0);
    }
}

#[test]
fn declining_a_retry_is_optional_even_under_memory_pressure() {
    let (dag, _) = fork(384, false);
    // No node spells 255. Inserting everything costs 389. Ordinarily
    // the worker skips the byte trial, but refusing its word buffer
    // restores the trial and can change which allocations come next.
    let q = [255; 384];
    assert_eq!(one().score_prefix(&q, &dag), Ok(389));
    for k in [388, 389] {
        let (exact, short) = each(one, |a| a.score_prefix_at_most(&q, &dag, k));
        assert!(exact > 0 && short > 0);
        let (exact, short) = each(one, |a| a.align_prefix_at_most(&q, &dag, k));
        assert!(exact > 0 && short > 0);
    }
}

fn local() -> LocalAligner {
    LocalAligner::two_piece(3, 4, Gap { open: 6, extend: 2 }, Gap { open: 24, extend: 1 }).unwrap()
}

fn underlying(error: OverlapError) -> Error {
    match error {
        OverlapError::Alignment(e) => e,
        OverlapError::InvalidFreeEnds => unreachable!(),
    }
}

#[test]
fn clipped_calls_survive_refusals_including_output_growth() {
    let (dag, mut q) = fork(196, true);
    q[..17].fill(255);
    for i in (41..190).step_by(12) { q[i] = 254; }
    let free = FreeEnds { query_prefix: 17, graph_suffix: 9, ..FreeEnds::default() };
    let price = two().score_overlap(&q, &dag, free).unwrap();
    let high = local().score(&q, &dag).unwrap();
    let mut failed = 0;
    for k in [price - 1, price] {
        failed += each(two, |a| a.score_overlap_at_most(&q, &dag, free, k).map_err(underlying)).1;
        failed += each(two, |a| a.align_overlap_at_most(&q, &dag, free, k).map_err(underlying)).1;
    }
    for k in [high, high + 1] {
        failed += each(local, |a| a.score_at_least(&q, &dag, k)).1;
        failed += each(local, |a| a.align_at_least(&q, &dag, k)).1;
    }
    assert!(failed >= 8);
}

#[test]
fn no_path_allocation_or_history_needed_for_clipped_scores() {
    let (dag, q) = fork(176, true);
    // Keep the reward or mismatch above every lane even after removing
    // common units. Either objective must fit exactly two wide rows.
    // The overlap distances are a smaller, separate allocation.
    let price = || Aligner::new(100_001, 80_000, 90_000).unwrap();
    let high = || LocalAligner::new(100_000, 1, 0, 2).unwrap();
    let free = FreeEnds { query_prefix: 2, graph_suffix: 7, ..FreeEnds::default() };
    let bytes = 2 * (176 + 2) * 3 * 16;
    for (limit, fits) in [(bytes, true), (bytes - 1, false)] {
        let mut a = price();
        let mut b = high();
        let overlap = under(Rule::Above(limit), || a.score_overlap(&q, &dag, free)).0;
        let similarity = under(Rule::Above(limit), || b.score(&q, &dag)).0;
        assert_eq!(overlap, if fits { Ok(0) } else { Err(Error::InputTooLong.into()) });
        assert_eq!(similarity, if fits { Ok(17_600_000) } else { Err(Error::InputTooLong) });
        assert_eq!(a.score_overlap(&q, &dag, free), Ok(0));
        assert_eq!(b.score(&q, &dag), Ok(17_600_000));
    }
}

#[test]
fn a_chain_needs_a_border_and_65_tiles() {
    let n = 999;
    let nodes: Vec<_> = (1..=n).map(|v| (v, b'A')).collect();
    let edges: Vec<_> = (0..n).map(|v| (v, v + 1)).chain([(n, SINK)]).collect();
    let dag = Dag::new(&nodes, &edges).unwrap();
    // One byte per price through 127 query bytes and two from there on.
    for (m, lane) in [(127, 1), (128, 2)] {
        let mut q = vec![b'A'; m];
        q[m / 2] = b'B';
        let bytes = lane * 3 * (1000 + 64 * 65);
        for (limit, want) in [(bytes, Ok(2)), (bytes - 1, Err(Error::InputTooLong))] {
            assert_eq!(under(Rule::Above(limit), || one().score_prefix(&q, &dag)).0, want);
        }
        // Both query-clipped modes use words. A retained strip
        // spanning all 1000 ranks or two wide rows would fail.
        let bytes = 2 * 3 * (1000 + 64 * 65);
        let free = FreeEnds { graph_suffix: usize::MAX, ..FreeEnds::default() };
        for (limit, fits) in [(bytes, true), (bytes - 1, false)] {
            let price = under(Rule::Above(limit), || one().score_overlap(&q, &dag, free)).0;
            let high = under(Rule::Above(limit), || LocalAligner::new(2, 1, 0, 2).unwrap().score(&q, &dag)).0;
            assert_eq!(price, if fits { Ok(2) } else { Err(Error::InputTooLong.into()) });
            assert_eq!(high, if fits { Ok(2 * m - 3) } else { Err(Error::InputTooLong) });
        }
    }
}

#[test]
fn a_score_can_finish_with_only_two_wide_rows() {
    let (dag, mut q) = fork(512, true);
    q[200..].fill(255);
    // The shortcut keeps every tile of a strip in use. Two rows of three
    // 16-byte prices take 49,248 bytes.
    let bytes = 2 * (512 + 2) * 3 * 16;
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let want = [a.score(&q, &dag), a.score_prefix(&q, &dag), a.score_infix(&q, &dag)];
    for (limit, fits) in [(bytes, true), (bytes - 1, false)] {
        let mut a = Aligner::new(2, 5, 1).unwrap();
        let got = [
            under(Rule::Above(limit), || a.score(&q, &dag)).0,
            under(Rule::Above(limit), || a.score_prefix(&q, &dag)).0,
            under(Rule::Above(limit), || a.score_infix(&q, &dag)).0,
        ];
        assert_eq!(got, if fits { want } else { [Err(Error::InputTooLong); 3] });
        assert_eq!([a.score(&q, &dag), a.score_prefix(&q, &dag), a.score_infix(&q, &dag)], want);
    }
}

#[test]
fn a_refused_addition_leaves_the_graph_alone() {
    let (_, read) = fork(400, false);
    let mut other = read.clone();
    other[250..].reverse();
    other.drain(40..60);
    let start = || {
        let mut g = Graph::from_read(&read).unwrap();
        let mut a = Aligner::new(2, 5, 1).unwrap();
        g.add(&mut a, &read[..380]).unwrap();
        (g, a)
    };
    let rows = |g: &Graph| g.msa().map(Iterator::collect).collect::<Vec<Vec<_>>>();
    let (mut g, mut a) = start();
    let before = rows(&g);
    let (want, count) = under(Rule::Never, || g.add_with_path(&mut a, &other));
    let want = want.map(|added| (added.alignment, added.read_path.to_vec())).unwrap();
    let after = rows(&g);
    let mut failed = 0;
    for k in 0..count {
        for rule in [Rule::Only(k), Rule::From(k)] {
            let (mut g, mut a) = start();
            let mut got = under(rule, || g.add_with_path(&mut a, &other)).0
                .map(|added| (added.alignment, added.read_path.to_vec()));
            if got.is_err() {
                failed += 1;
                assert_eq!(rows(&g), before);
                got = g.add_with_path(&mut a, &other)
                    .map(|added| (added.alignment, added.read_path.to_vec()));
            }
            assert_eq!(got.as_ref(), Ok(&want));
            assert_eq!(rows(&g), after);
        }
    }
    assert!(failed > 0);
}

#[test]
fn refused_votes_and_rebuilds_preserve_the_owner_through_retry() {
    use bitfront::poa::ConsensusMethod::{HeaviestPath, Robust};
    let fresh = || Graph::from_reads(["ACGC", "ATGC", "ACGC", "ATGC"], &mut one()).unwrap();
    let shape = |dag: &Dag| (dag.nodes().collect::<Vec<_>>(), dag.edges().collect::<Vec<_>>());
    let observe = |g: &Graph| (
        shape(g.dag()),
        g.dag().nodes().map(|(v, _)| (v, g.node(v).unwrap())).collect::<Vec<_>>(),
        g.columns().to_vec(),
        g.edges().to_vec(),
        g.paths().map(<[usize]>::to_vec).collect::<Vec<_>>(),
        g.msa().map(Iterator::collect).collect::<Vec<Vec<_>>>(),
        g.consensus().unwrap(),
        g.consensus_with(HeaviestPath).unwrap(),
        g.consensus_with(Robust).unwrap(),
        g.estimate_template().unwrap(),
    );
    // Reuse all edges, add just a bypass, insert a column, substitute
    // in an existing column or create the direct edge.
    for read in ["ATGC", "AGC", "AXCGC", "AYGC", ""] {
        let q = read.as_bytes();
        let (mut clean, mut aligner) = (fresh(), one());
        let before = observe(&clean);
        let old = clean.snapshot().unwrap();
        let expected = one().align(q, &old).unwrap();
        let (result, count) = under(Rule::Never, || clean.add_with_path(&mut aligner, q));
        let added = result.unwrap();
        assert_eq!(added.alignment, expected);
        let path = added.read_path.to_vec();
        let after = observe(&clean);
        assert_eq!(before.0 == after.0, read == "ATGC");
        let follow = clean.add(&mut aligner, b"!ACGZ").unwrap();
        let later = observe(&clean);
        let mut refused = 0;
        for k in 0..count {
            for rule in [Rule::Only(k), Rule::From(k)] {
                let (mut graph, mut worker) = (fresh(), one());
                let saved = graph.snapshot().unwrap();
                let (attempt, calls) = under(rule, || graph.add_with_path(&mut worker, q));
                assert!(calls > k);
                let actual = match attempt {
                    Ok(ok) => ok,
                    Err(e) => {
                        refused += 1;
                        assert_eq!(e, Error::InputTooLong);
                        assert_eq!(observe(&graph), before, "{read:?} allocation {k}");
                        graph.add_with_path(&mut worker, q).unwrap()
                    }
                };
                assert_eq!(actual.alignment, expected);
                assert_eq!(actual.read_path, path);
                assert_eq!(observe(&graph), after);
                // Force fresh IDs even after the votes-only addition.
                assert_eq!(graph.add(&mut worker, b"!ACGZ").unwrap(), follow);
                assert_eq!(observe(&graph), later);
                drop(graph);
                assert_eq!(shape(&saved), before.0);
                assert_eq!(worker.align(q, &saved).unwrap(), expected);
            }
        }
        assert!(refused > 0);
    }
}

#[test]
fn graph_files_return_allocation_failures_without_partial_targets() {
    use bitfront::graph::io::{Error as FormatError, Target};
    let raw = b"P\tp\tleft+,right+\t*\nS\tright\tAC\nL\tleft\t+\tright\t+\t0M\nS\tleft\tGG\n";
    let t = Target::read_gfa(&raw[..]).unwrap();
    let mut snapshot = Vec::new();
    t.write_snapshot(&mut snapshot).unwrap();
    let q = b"GAC";
    let hit = Aligner::new(2, 5, 1).unwrap().align_infix(q, t.dag()).unwrap();
    for input in [&raw[..], snapshot.as_slice()] {
        let run = || -> Result<usize, FormatError> {
            let graph = Target::read(input)?;
            graph.write_gfa(std::io::sink())?;
            graph.write_snapshot(std::io::sink())?;
            graph.write_gaf(std::io::sink(), "q", q, Some(&hit))?;
            Ok(graph.id_at("right", 1).unwrap())
        };
        let (value, count) = under(Rule::Never, run);
        assert_eq!(value.unwrap(), 4);
        for k in 0..count {
            for rule in [Rule::Only(k), Rule::From(k)] {
                match under(rule, run).0 {
                    Err(FormatError::TooLarge) | Ok(4) => {}
                    other => panic!("refusal {k}/{count}: {other:?}"),
                }
            }
        }
    }
}

#[test]
fn consensus_refusals_never_substitute_a_different_walk() {
    use bitfront::poa::{ConsensusError, ConsensusMethod, ConsensusWeights};
    let graph = Graph::from_reads(["AA", "ABA", "AA", "", "AA"], &mut one()).unwrap();
    let baseline = graph.consensus().unwrap();
    let walk = graph.paths().nth(1).unwrap();
    let call = |method| match method {
        0 => graph.consensus_with(ConsensusMethod::Incoming),
        1 => graph.consensus_with(ConsensusMethod::HeaviestPath),
        2 => graph.consensus_with(ConsensusMethod::Weighted(ConsensusWeights {
            edge_weight: -1, min_edge_support: 2, ..Default::default()
        })),
        3 => graph.consensus_from_walk(walk),
        _ => graph.consensus_by(|e| Some(e.support as i128)),
    };
    for method in 0..5 {
        let (expected, n) = under(Rule::Never, || call(method));
        assert!(expected.is_ok());
        assert_eq!(n, if method == 3 { 3 } else { 6 });
        for k in 0..n {
            for rule in [Rule::Only(k), Rule::From(k)] {
                assert_eq!(under(rule, || call(method)).0, Err(ConsensusError::InputTooLong));
                assert_eq!(graph.consensus().unwrap(), baseline);
                assert_eq!(call(method), expected);
            }
        }
    }
}

#[test]
fn robust_storage_refusals_do_not_select_a_fallback() {
    use bitfront::poa::{ConsensusError, ConsensusMethod::Robust};
    for reads in [
        ["AA", "AAB", "BAA", ""],
        ["AA", "AB", "BC", "CC"], // unspellable draft, secondary projection
        ["AAA", "AA", "AAAA", "AAA"],
        ["ABBABABA", "ABABABA", "ABABBAAB", "AAABABAA"],
    ] {
        let mut g = Graph::from_reads(reads, &mut one()).unwrap();
        let old = g.consensus().unwrap();
        let (answer, allocations) = under(Rule::Never, || g.consensus_with(Robust));
        let answer = answer.unwrap();
        let mut errors = 0;
        for k in 0..allocations {
            for rule in [Rule::Only(k), Rule::From(k)] {
                match under(rule, || g.consensus_with(Robust)).0 {
                    Ok(c) => assert_eq!(c, answer),
                    Err(ConsensusError::InputTooLong) => errors += 1,
                    other => panic!("allocation {k} of {allocations}: {other:?}"),
                }
            }
        }
        assert!(errors >= allocations && errors > 0);
        assert_eq!(g.consensus().unwrap(), old);
        assert_eq!(g.consensus_with(Robust).unwrap(), answer);
        let mut control = Graph::from_reads(reads, &mut one()).unwrap();
        assert_eq!(g.add(&mut one(), b"X"), control.add(&mut one(), b"X"));
        assert_eq!(g.edges(), control.edges());
        assert!(g.paths().eq(control.paths()));
        assert_eq!(g.consensus(), control.consensus());
    }
}

#[test]
fn sparse_gaf_index_can_retry_after_refusal() {
    use bitfront::graph::io::{Error as FormatError, Target};
    let graph = Target::read_gfa(&b"S\ts\tACTG\tbi:Z:900\n"[..]).unwrap();
    let mut worker = Aligner::new(2, 5, 1).unwrap();
    let hit = worker.align_infix(b"TG", graph.dag()).unwrap();
    assert_eq!(hit.start, 901);
    let mut out = std::io::Cursor::new([0u8; 128]);
    let (result, _) = under(Rule::From(0), || {
        graph.write_gaf(&mut out, "q", b"TG", Some(&hit))
    });
    assert!(matches!(result, Err(FormatError::TooLarge)));
    assert_eq!(out.position(), 0);
    assert!(graph.write_gaf(&mut out, "q", b"TG", Some(&hit)).unwrap());
    let expected = b"q\t2\t0\t2\t+\t>s\t4\t2\t4\t2\t2\t255\tcg:Z:2=\tNM:i:0\n";
    assert_eq!(&out.get_ref()[..out.position() as usize], expected);
    let (result, calls) = under(Rule::From(0), || {
        graph.write_gaf(std::io::sink(), "q", b"TG", Some(&hit))
    });
    assert!(result.unwrap());
    assert_eq!(calls, 0);
}

#[test]
fn warm_strand_scores_succeed_without_space_for_either_path() {
    use bitfront::graph::{
        Strand, StrandError,
        StrandPolicy::Both,
        StrandScore,
        batch::{self, Mode},
    };
    let graph = Graph::from_read(b"GGAC").unwrap();
    let d = graph.dag();
    let shortage = StrandError::Alignment(OverlapError::Alignment(Error::InputTooLong));
    // After warmup the solver rows and reverse buffer fit. Overlap
    // also needs one temporary distance table per orientation.
    for (mode, score, allowed) in [
        (Mode::Global, 0, 0),
        (Mode::Prefix, 0, 0),
        (Mode::Infix, 0, 0),
        (Mode::Overlap(FreeEnds::default()), 0, 2),
        (Mode::Local { reward: 2 }, 8, 0),
    ] {
        for second_gap in [None, Some(Gap { open: 0, extend: 3 })] {
            let mut a = batch::Aligner::new(batch::Scoring {
                mode,
                second_gap,
                ..Default::default()
            })
            .unwrap();
            let mut worker = a.strands(Both);
            let want = Ok(Some(StrandScore {
                score,
                strand: Strand::Reverse,
            }));
            assert_eq!(worker.score("GTCC", d), want);
            let rule = Rule::From(allowed);
            assert_eq!(under(rule, || worker.score("GTCC", d)).0, want);
            assert_eq!(under(rule, || worker.align("GTCC", d)).0, Err(shortage));
            assert_eq!(worker.score("GTCC", d), want);
            let mut evidence = worker.evidence();
            let (result, allocations) = under(rule, || evidence.score("GTCC", d));
            assert_eq!(result.map(|v| v.winner().copied()), want);
            assert_eq!(allocations, allowed);
            assert_eq!(under(rule, || evidence.align("GTCC", d)).0, Err(shortage));
            assert_eq!(evidence.score("GTCC", d), result);
        }
    }
}

#[test]
fn strand_refusals_never_publish_an_unverified_winner() {
    use bitfront::graph::{StrandError, StrandPolicy, batch};
    let dag = Graph::from_read(b"GGAC").unwrap().snapshot().unwrap();
    let fresh = || batch::Aligner::new(batch::Scoring::default()).unwrap();
    let shortage = StrandError::Alignment(OverlapError::Alignment(Error::InputTooLong));
    for query in [b"GGAC", b"GTCC"] {
        // Force each allocation in both orders of winning strand. A
        // successful forward trace must not conceal a later refusal.
        for trace in [false, true] {
            let call = |a: &mut batch::Aligner| {
                let mut both = a.strands(StrandPolicy::Both);
                if trace {
                    both.align(query, &dag)
                        .map(|p| p.map(|h| (h.strand, h.score(), Some(h))))
                } else {
                    both.score(query, &dag)
                        .map(|s| s.map(|h| (h.strand, h.score, None)))
                }
            };
            let (expected, count) = under(Rule::Never, || call(&mut fresh()));
            assert!(expected.as_ref().unwrap().is_some());
            assert!(count >= 2);
            for n in 0..count {
                let mut a = fresh();
                let (answer, _) = under(Rule::From(n), || call(&mut a));
                assert!(answer == expected || answer == Err(shortage));
                if n == 0 || n == count - 1 {
                    assert_eq!(answer, Err(shortage));
                }
                assert_eq!(call(&mut a), expected);
            }
        }
    }
    // No allocation to reverse a forward input. Very large reverse
    // queries use temporary space even if the previous call succeeded.
    let empty = Graph::from_read(b"").unwrap();
    let mut a = fresh();
    let q = vec![b'A'; 65537];
    a.strands(StrandPolicy::Reverse)
        .score(&q, empty.dag())
        .unwrap();
    let result = under(Rule::Above(65536), || {
        a.strands(StrandPolicy::Both).score(&q, empty.dag())
    })
    .0;
    assert_eq!(result, Err(shortage));
    let result = under(Rule::Above(65536), || {
        a.strands(StrandPolicy::Forward).score(&q, empty.dag())
    })
    .0;
    assert_eq!(result.unwrap().unwrap().score, q.len() + 5);
}

#[test]
fn template_storage_failures_are_explicit_and_retryable() {
    use bitfront::{estimate_template, poa::{ConsensusError::InputTooLong, TemplateReads}};
    let reads = ["AA", "AB", "BC", "CC"];
    let g = Graph::from_reads(reads, &mut one()).unwrap();
    for existing in [false, true] {
        let call = || if existing { g.estimate_template() } else { estimate_template(reads) };
        let (answer, allocations) = under(Rule::Never, call);
        assert_eq!(answer.unwrap(), b"AC");
        let mut errors = 0;
        for k in 0..allocations {
            for rule in [Rule::Only(k), Rule::From(k)] {
                match under(rule, call).0 {
                    Ok(word) => assert_eq!(word, b"AC"),
                    Err(InputTooLong) => errors += 1,
                    other => panic!("allocation {k} of {allocations}: {other:?}"),
                }
            }
        }
        assert!(errors >= allocations && errors > 0);
        assert_eq!(call().unwrap(), b"AC");
    }
    for k in 0..2 {
        let mut batch = TemplateReads::default();
        assert_eq!(under(Rule::Only(k), || batch.push(b"B")).0, Err(InputTooLong));
        batch.push(b"A").unwrap();
        assert_eq!(batch.estimate(&mut one()).unwrap(), b"A");
    }
}

#[test]
fn diverse_construction_is_fallible_and_repeatable() {
    use bitfront::poa::{ConsensusError::InputTooLong, TemplateReads};
    let mut batch = TemplateReads::default();
    for read in ["AAC", "ABCC", "CABC", "", "ABCC"] {
        batch.push(read.as_bytes()).unwrap();
    }
    let call = || batch.build_diverse(&mut one());
    let (expected, allocations) = under(Rule::Never, call);
    let expected = expected.unwrap();
    let mut errors = 0;
    for k in 0..allocations {
        for rule in [Rule::Only(k), Rule::From(k)] {
            match under(rule, call).0 {
                Err(InputTooLong) => errors += 1,
                Ok(g) => {
                    assert_eq!(g.edges(), expected.edges());
                    assert!(g.paths().eq(expected.paths()));
                }
                other => panic!("allocation {k} of {allocations}: {other:?}"),
            }
        }
    }
    assert!(errors >= allocations && errors > 0);
    let retry = call().unwrap();
    assert_eq!(retry.columns(), expected.columns());
    assert!(retry.paths().eq(expected.paths()));
}

#[test]
fn support_build_is_fallible_and_checked_updates_need_no_storage() {
    use bitfront::graph::{StrandPolicy::Both, batch, support::{Error as Failure, Filter, Support}};
    let (dag, _) = fork(1024, true);
    let build = || Support::new(&dag, Both, Filter::Canonical);
    let (_, n) = under(Rule::Never, build);
    assert!(n > 0);
    for i in 0..n {
        assert!(matches!(under(Rule::Only(i), build).0, Err(Failure::Overflow)));
    }
    let mut table = build().unwrap();
    let mut a = batch::Aligner::new(Default::default()).unwrap();
    let q = b"ACGTAC";
    let h = a.strands(Both).align(q, &dag).unwrap();
    let (result, count) = under(Rule::From(0), || table.observe(q, h.as_ref(), None));
    result.unwrap();
    assert_eq!(count, 0);
    let before = table.totals();
    let mut b = batch::Aligner::new(Default::default()).unwrap();
    assert!(under(Rule::From(0), || table.align(&mut b, q)).0.is_err());
    assert_eq!(table.totals(), before);
    table.align(&mut b, q).unwrap();
    assert_eq!(table.totals().reads, 2);
}

#[test]
fn competing_walk_refusal_is_never_reported_as_absence() {
    use bitfront::graph::{StrandPolicy::Both, StrandError, batch};
    let t = bitfront::graph::io::Target::read_gfa(&include_bytes!("fixtures/graph/parallel.gfa")[..]).unwrap();
    for mode in [batch::Mode::Global, batch::Mode::Local { reward: 3 }, batch::Mode::Infix] {
        let fresh = || batch::Aligner::new(batch::Scoring { mode, ..Default::default() }).unwrap();
        let (_, failures) = each(fresh, |a| {
            a.strands(Both).evidence().alternatives().align("ACT", t.dag()).map_err(|error| match error {
                StrandError::Alignment(OverlapError::Alignment(e)) => e,
                other => panic!("{other:?}"),
            })
        });
        assert!(failures > 0);
    }
}

#[test]
fn compact_alternative_and_full_retry_handle_refusals() {
    use bitfront::graph::{StrandPolicy::Forward, StrandError, batch};
    let fresh = || batch::Aligner::new(Default::default()).unwrap();
    let (near, q) = fork(96, false);
    let nodes = q.iter().enumerate().map(|(i, &b)| (i + 1, b)).collect::<Vec<_>>();
    let mut edges = (0..q.len()).map(|i| (i, i + 1)).collect::<Vec<_>>();
    edges.extend([(1, q.len()), (q.len(), SINK)]);
    let far = Dag::new(&nodes, &edges).unwrap();
    for (dag, retry) in [(&near, false), (&far, true)] {
        let call = |a: &mut batch::Aligner| {
            a.strands(Forward).alternatives().align(&q, dag).map_err(|e| match e {
                StrandError::Alignment(OverlapError::Alignment(e)) => e,
                other => panic!("{other:?}"),
            })
        };
        let (_, failures) = each(fresh, call);
        assert!(failures > 0);
        // With a warm primary the compact table fits, the full history
        // does not. An inconclusive trial still needs the larger table.
        let mut a = fresh();
        let want = call(&mut a).unwrap();
        assert_eq!(want.walks().margin().unwrap() > 8, retry);
        let (got, _) = under(Rule::Above(128 << 10), || call(&mut a));
        if retry { assert_eq!(got, Err(Error::InputTooLong)); }
        else { assert_eq!(got.as_ref(), Ok(&want)); }
        // The full 97 × 194 history now fits under 256 KiB at ordinary
        // prices. A large unused mismatch charge still needs wide fields.
        assert_eq!(under(Rule::Above(256 << 10), || call(&mut a)).0.as_ref(), Ok(&want));
        if retry {
            let mut wide = batch::Aligner::new(batch::Scoring {
                mismatch: usize::MAX, ..Default::default()
            }).unwrap();
            let other = call(&mut wide).unwrap();
            assert_eq!(other, want);
            assert_eq!(under(Rule::Above(256 << 10), || call(&mut wide)).0, Err(Error::InputTooLong));
            assert_eq!(call(&mut wide), Ok(other));
        }
        assert_eq!(call(&mut a), Ok(want));
    }
}

#[test]
fn checking_two_witnesses_is_allocation_free_and_failed_search_is_atomic() {
    use bitfront::graph::{StrandPolicy::Both, batch, support::{Filter, Support}};
    let t = bitfront::graph::io::Target::read_gfa(&include_bytes!("fixtures/graph/parallel.gfa")[..]).unwrap();
    let mut a = batch::Aligner::new(Default::default()).unwrap();
    let mut s = Support::new(t.dag(), Both, Filter::ExcludeTies).unwrap();
    let row = a.strands(Both).evidence().alternatives().align("ACT", t.dag()).unwrap();
    let (checked, allocations) = under(Rule::From(0), || s.observe_walks(b"ACT", &row));
    checked.unwrap();
    assert_eq!(allocations, 0);
    let before = s.totals();
    assert!(under(Rule::From(0), || s.align(&mut a, "ACT")).0.is_err());
    assert_eq!(s.totals(), before);
    s.align(&mut a, "ACT").unwrap();
    assert_eq!(s.totals().walk_ties, Some(2));
}
