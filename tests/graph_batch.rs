//! External callers, with all five objectives checked against the single-query API.
use bitfront::{
    affine::Gap,
    graph::{
        self, Dag, Error, FreeEnds, LocalAligner, OverlapError, Placement, TwoPieceAligner,
        batch::{Aligner, Mode, Request, Scoring},
    },
    poa::Graph,
};
use std::{cell::Cell, num::NonZeroUsize, rc::Rc};

fn limits(a: &mut Aligner, count: usize, bytes: usize) {
    a.set_batch_limits(
        NonZeroUsize::new(count).unwrap(),
        NonZeroUsize::new(bytes).unwrap(),
    );
}

#[test]
fn pull_one_chunk_on_caller_and_release_on_drop() {
    let t = Graph::from_read(b"AC").unwrap();
    let mut a = Aligner::new(Scoring::default()).unwrap();
    let pulls = Cell::new(0);
    let owner = Rc::new(());
    let input = std::iter::repeat_with({
        let owner = Rc::clone(&owner);
        let pulls = &pulls;
        move || {
            let _ = &owner;
            pulls.set(pulls.get() + 1);
            ""
        }
    });
    let mut scores = a.scores_against(input, t.dag());
    assert_eq!(pulls.get(), 0);
    assert_eq!(scores.next(), Some(Ok(Some(7))));
    assert_eq!(pulls.get(), 1024);
    assert_eq!(scores.nth(1022), Some(Ok(Some(7))));
    assert_eq!(pulls.get(), 1024);
    assert_eq!(scores.next(), Some(Ok(Some(7))));
    assert_eq!(pulls.get(), 2048);
    drop(scores);
    assert_eq!(Rc::strong_count(&owner), 1);

    limits(&mut a, 4, 3);
    pulls.set(0);
    let reads = ["", "A", "AC", "ACACAC", "C"]
        .into_iter()
        .inspect(|_| pulls.set(pulls.get() + 1));
    let mut hits = a.alignments_against(reads, t.dag());
    let first = hits.next().unwrap().unwrap().unwrap();
    assert_eq!(pulls.get(), 3);
    assert_eq!(hits.nth(1).unwrap().unwrap().unwrap().alignment.score, 0);
    assert_eq!(pulls.get(), 3);
    assert_eq!(hits.next().unwrap().unwrap().unwrap().alignment.score, 9);
    assert_eq!(pulls.get(), 4);
    drop(hits);
    assert_eq!(pulls.get(), 4);
    assert_eq!(a.score_batch(&["AC", "AC"], t.dag()), [Ok(Some(0)); 2]);
    assert_eq!(first.alignment.walk, [1, 2]);
}

#[test]
fn omitted_and_maximum_bounds_exact_overflow_and_recovery() {
    let empty = Graph::from_read(b"").unwrap();
    let k = usize::MAX;
    let overflow = Err(OverlapError::Alignment(Error::ScoreOverflow));
    for mode in [
        Mode::Global,
        Mode::Prefix,
        Mode::Infix,
        Mode::Overlap(FreeEnds::default()),
    ] {
        let mut a = Aligner::new(Scoring {
            mode,
            gap: Gap { open: 0, extend: k },
            bound: Some(0),
            ..Default::default()
        })
        .unwrap();
        let requests = [
            Request::new("A", Some(k)),
            Request::new("AA", None),
            Request::new("AA", Some(k)),
            Request::new("A", None),
            Request::new("", None),
        ];
        let expected = [Ok(Some(k)), overflow, Ok(None), Ok(Some(k)), Ok(Some(0))];
        assert_eq!(a.score_batch(&requests, empty.dag()), expected);
        let hits = a
            .alignments_against(&requests, empty.dag())
            .map(|result| result.map(|h| h.map(|p| p.alignment.score)))
            .collect::<Vec<_>>();
        assert_eq!(hits, expected);
        assert_eq!(a.score_batch(&["A"], empty.dag()), [Ok(None)]);
    }
    let t = Graph::from_read(b"AA").unwrap();
    let mut a = Aligner::new(Scoring {
        mode: Mode::Local { reward: k },
        ..Default::default()
    })
    .unwrap();
    let requests = [
        Request::new("A", Some(k)),
        Request::new("AA", Some(k)),
        Request::new("", None),
    ];
    assert_eq!(
        a.score_batch(&requests, t.dag()),
        [Ok(Some(k)), overflow, Ok(Some(0))]
    );
    assert_eq!(
        a.align_batch(&requests, t.dag())[1],
        Err(OverlapError::Alignment(Error::ScoreOverflow))
    );
    assert_eq!(a.score_batch(&["Z"], t.dag()), [Ok(Some(0))]);
}

#[test]
fn invalid_configuration_is_eager() {
    for scoring in [
        Scoring {
            mode: Mode::Local { reward: 0 },
            ..Default::default()
        },
        Scoring {
            mismatch: 0,
            ..Default::default()
        },
        Scoring {
            gap: Gap { open: 1, extend: 0 },
            ..Default::default()
        },
        Scoring {
            second_gap: Some(Gap { open: 2, extend: 0 }),
            ..Default::default()
        },
    ] {
        assert!(matches!(
            Aligner::new(scoring),
            Err(Error::InvalidPenalties)
        ));
    }
}

type Slot<T> = Result<Option<T>, OverlapError>;

fn scalar(s: Scoring, q: &[u8], d: &Dag, bound: Option<usize>) -> (Slot<usize>, Slot<Placement>) {
    let Gap { open, extend } = s.gap;
    if let Mode::Local { reward } = s.mode {
        let mut a = match s.second_gap {
            None => LocalAligner::new(reward, s.mismatch, open, extend),
            Some(b) => LocalAligner::two_piece(reward, s.mismatch, s.gap, b),
        }
        .unwrap();
        let k = bound.unwrap_or(0);
        return (
            a.score_at_least(q, d, k).map_err(Into::into),
            a.align_at_least(q, d, k).map_err(Into::into),
        );
    }

    // Use the public calls and normalize only the global cuts.
    macro_rules! calls {
        ($a:ident) => {{
            let k = bound.unwrap_or(usize::MAX);
            match s.mode {
                Mode::Global => (
                    $a.score_at_most(q, d, k).map_err(Into::into),
                    $a.align_at_most(q, d, k).map_err(Into::into).map(|hit| {
                        hit.map(|alignment| Placement {
                            start: graph::SOURCE,
                            end: alignment.walk.last().copied().unwrap_or(graph::SOURCE),
                            alignment,
                        })
                    }),
                ),
                Mode::Prefix => (
                    $a.score_prefix_at_most(q, d, k).map_err(Into::into),
                    $a.align_prefix_at_most(q, d, k).map_err(Into::into),
                ),
                Mode::Infix => (
                    $a.score_infix_at_most(q, d, k).map_err(Into::into),
                    $a.align_infix_at_most(q, d, k).map_err(Into::into),
                ),
                Mode::Overlap(f) => (
                    $a.score_overlap_at_most(q, d, f, k),
                    $a.align_overlap_at_most(q, d, f, k),
                ),
                _ => unreachable!(),
            }
        }};
    }
    if let Some(b) = s.second_gap {
        let mut a = TwoPieceAligner::new(s.mismatch, s.gap, b).unwrap();
        calls!(a)
    } else {
        let mut a = graph::Aligner::new(s.mismatch, open, extend).unwrap();
        calls!(a)
    }
}

fn compare(dag: &Dag, queries: &[Vec<u8>], s: Scoring) {
    let mut a = Aligner::new(s).unwrap();
    let requests: Vec<_> = queries
        .iter()
        .enumerate()
        .map(|(i, q)| Request::new(q, [None, Some(0), Some(12), Some(usize::MAX)][i % 4]))
        .collect();
    let (scores, paths): (Vec<_>, Vec<_>) = requests
        .iter()
        .map(|r| scalar(s, r.query, dag, r.bound))
        .unzip();
    assert_eq!(a.score_batch(&requests, dag), scores);
    assert_eq!(a.align_batch(&requests, dag), paths);
    for (count, bytes) in [(1, 2), (5, 17), (1024, 1 << 20)] {
        limits(&mut a, count, bytes);
        assert_eq!(a.scores_against(&requests, dag).collect::<Vec<_>>(), scores);
        assert_eq!(
            a.alignments_against(requests.iter().copied(), dag)
                .collect::<Vec<_>>(),
            paths
        );
    }
    let (scores, paths): (Vec<_>, Vec<_>) =
        queries.iter().map(|q| scalar(s, q, dag, s.bound)).unzip();
    assert_eq!(
        a.scores_against(queries.iter().cloned(), dag)
            .collect::<Vec<_>>(),
        scores
    );
    assert_eq!(a.align_batch(queries, dag), paths);
}

#[cfg(not(target_family = "wasm"))]
#[test]
fn infix_groups_rebuild_for_each_snapshot() {
    let target = (0..211).map(|i| (i * 37 % 251) as u8).collect::<Vec<_>>();
    let at = |j: usize| {
        let mut text = vec![254; 1000];
        text[j..j + target.len()].copy_from_slice(&target);
        Graph::from_read(&text).unwrap()
    };
    let (early, late) = (at(0), at(789));
    let mut both = vec![254; 1800];
    both[..211].copy_from_slice(&target);
    both[1589..].copy_from_slice(&target);
    both[1589 + 64] = 255;
    let both = Graph::from_read(&both).unwrap();
    let mut queries = (0..9).map(|i| target[i..i + 192].to_vec()).collect::<Vec<_>>();
    queries[1][63] = 255;
    queries[4].clear();
    queries[6].splice(127..127, [255; 7]);
    let scoring = Scoring { mode: Mode::Infix, bound: Some(2), ..Scoring::default() };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
    pool.install(|| {
        compare(early.dag(), &queries, scoring);
        let mut batch = Aligner::new(scoring).unwrap();
        for graph in [&early, &both, &late, &both, &early] {
            let hits = batch.align_batch(&queries, graph.dag());
            for (got, q) in hits.into_iter().zip(&queries) {
                assert_eq!(got, scalar(scoring, q, graph.dag(), scoring.bound).1);
            }
        }
    });
}

#[cfg(not(target_family = "wasm"))]
#[test]
fn uneven_mixed_batches_match_public_workers_in_different_pools() {
    let mut a = graph::Aligner::new(2, 5, 1).unwrap();
    let g = Graph::from_reads(["AC", "AGC", "AC"], &mut a).unwrap();
    let frozen = g.snapshot().unwrap();
    let qs: Vec<_> = ["AC", "AGC", "A", "", "X", "AGC", "T", "AXC", "AC"]
        .map(|s| s.as_bytes().to_vec())
        .into();
    let long = Graph::from_read(&[b'A'; 512]).unwrap();
    // A speculation that must restart, cheap cutoff misses and a wavefront hit.
    let mixed = vec![
        vec![b'T'; 512],
        vec![b'C'; 512],
        vec![b'A'; 512],
        vec![],
        vec![255; 34],
        vec![0; 7],
    ];
    for n in [1, 2, 4] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap();
        pool.install(|| {
            for mode in [
                Mode::Global,
                Mode::Prefix,
                Mode::Infix,
                Mode::Overlap(FreeEnds {
                    query_prefix: 2,
                    graph_suffix: 1,
                    ..FreeEnds::default()
                }),
                Mode::Local { reward: 3 },
            ] {
                for second_gap in [None, Some(Gap { open: 0, extend: 3 })] {
                    let s = Scoring {
                        mode,
                        second_gap,
                        bound: Some(0),
                        ..Scoring::default()
                    };
                    compare(if n == 1 { g.dag() } else { &frozen }, &qs, s);
                }
            }
            compare(
                long.dag(),
                &mixed,
                Scoring {
                    bound: Some(2),
                    ..Default::default()
                },
            );
        });
    }
    assert_eq!(g.paths().len(), 3);
    assert_eq!(g.consensus().unwrap().sequence, b"AC");
}

#[test]
#[cfg(not(target_family = "wasm"))]
fn a_panicking_query_view_never_poisons_a_worker() {
    use std::panic::{AssertUnwindSafe, catch_unwind};

    struct Input(bool);
    impl graph::batch::Query for Input {
        fn request(&self, bound: Option<usize>) -> (&[u8], Option<usize>) {
            assert!(!self.0, "query callback failed");
            (b"AC", bound)
        }
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    pool.install(|| {
        let mut a = Aligner::new(Default::default()).unwrap();
        for text in [b"AC".to_vec(), b"AC".repeat(1024)] {
            let g = Graph::from_read(&text).unwrap();
            let reads = [Input(false), Input(true)];
            assert!(catch_unwind(AssertUnwindSafe(|| a.align_batch(&reads, g.dag()))).is_err());
            assert_eq!(a.score_batch(&[&text; 2], g.dag()), [Ok(Some(0)); 2]);
            assert!(
                a.align_batch(&[&text; 2], g.dag())
                    .iter()
                    .all(|p| { p.as_ref().unwrap().as_ref().unwrap().alignment.score == 0 })
            );
        }
    });
}

#[cfg(not(target_family = "wasm"))]
mod delivery {
    use super::*;
    use bitfront::graph::batch::{Query, placement_window};
    use std::sync::{
        atomic::{AtomicUsize, Ordering::SeqCst},
        mpsc::{SyncSender, sync_channel},
    };

    // One view for the caller's byte accounting. The first subsequent
    // view admits this query to the group, regardless of completion order.
    struct Watched<'a> {
        views: AtomicUsize,
        admitted: &'a AtomicUsize,
        stop: Option<&'a SyncSender<()>>,
    }

    impl Query for Watched<'_> {
        fn request(&self, bound: Option<usize>) -> (&[u8], Option<usize>) {
            if self.views.fetch_add(1, SeqCst) == 1 {
                self.admitted.fetch_add(1, SeqCst);
                if let Some(stop) = self.stop {
                    stop.send(()).unwrap();
                    stop.send(()).unwrap();
                }
            }
            (b"", bound)
        }
    }

    fn chain(n: usize) -> Dag {
        let mut b = graph::DagBuilder::new();
        b.sequence(&vec![b'A'; n]);
        b.build().unwrap()
    }

    #[test]
    fn long_deletions_bound_live_capacity_independently_of_input_chunks() {
        let dag = chain(8192);
        for workers in [1, 4] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            pool.install(|| {
                let w = placement_window(&dag);
                assert_eq!(w, workers * (2 << 20) / size_of::<usize>() / 8192);
                let mut worker = Aligner::new(Default::default()).unwrap();
                let mut peaks = vec![];
                for (limit, count) in [(w, w), (2 * w + 1, 3 * w + 2), (5 * w, 5 * w + 1)] {
                    limits(&mut worker, limit, 1);
                    let admitted = AtomicUsize::new(0);
                    let pulled = Rc::new(Cell::new(0));
                    let input = (0..count).map(|i| {
                        pulled.set(i + 1);
                        Watched {
                            views: AtomicUsize::new(0),
                            admitted: &admitted,
                            stop: None,
                        }
                    });
                    let mut stream = worker.alignments_against(input, &dag);
                    let (mut end, mut peak, mut bytes) = (0, 0, 0);
                    for i in 0..count {
                        let p = stream.next().unwrap().unwrap().unwrap();
                        if i == end {
                            end = (i + w).min(pulled.get());
                            bytes = 0;
                        }
                        assert_eq!(pulled.get(), ((i / limit + 1) * limit).min(count));
                        assert_eq!(admitted.load(SeqCst), end);
                        let h = p.alignment;
                        assert_eq!(h.score, 8197);
                        assert_eq!(
                            h.runs,
                            [bitfront::Run {
                                op: bitfront::Op::Delete,
                                len: 8192
                            }]
                        );
                        bytes += h.runs.capacity() * size_of::<bitfront::Run>()
                            + h.walk.capacity() * size_of::<usize>();
                        assert!(h.walk.into_iter().eq(1..=8192));
                        peak = peak.max(bytes);
                    }
                    assert!(stream.next().is_none());
                    peaks.push(peak);
                }
                assert!(peaks[0] > w * 8192 * size_of::<usize>());
                assert_eq!(peaks, [peaks[0]; 3]);
            });
        }
    }

    #[test]
    fn blocked_first_query_and_early_drop_do_not_start_the_next_group() {
        let dag = chain(4096);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let w = pool.install(|| placement_window(&dag));
        let (stop, observe) = sync_channel(0);
        let admitted = &AtomicUsize::new(0);
        std::thread::scope(|scope| {
            scope.spawn(move || {
                pool.install(|| {
                    let mut a = Aligner::new(Default::default()).unwrap();
                    // On a 32-bit target this is more than 1,024 records.
                    limits(&mut a, 3 * w, 1);
                    let pulls = Cell::new(0);
                    let input = (0..3 * w).map(|i| {
                        pulls.set(i + 1);
                        Watched {
                            views: AtomicUsize::new(0),
                            admitted,
                            stop: (i == 0).then_some(&stop),
                        }
                    });
                    let mut stream = a.alignments_against(input, &dag);
                    let first = stream.next().unwrap().unwrap().unwrap();
                    assert_eq!(pulls.get(), 3 * w);
                    assert_eq!(admitted.load(SeqCst), w);
                    for _ in 1..w - 1 {
                        std::thread::yield_now();
                        assert!(stream.next().unwrap().unwrap().is_some());
                        assert_eq!(admitted.load(SeqCst), w);
                    }
                    drop(stream);
                    assert_eq!(admitted.load(SeqCst), w);
                    assert_eq!(a.score_batch(&[""], &dag), [Ok(Some(4101))]);
                    assert_eq!(first.alignment.walk.len(), 4096);
                })
            });
            observe.recv().unwrap();
            let started = admitted.load(SeqCst);
            observe.recv().unwrap();
            assert!((1..=w).contains(&started));
        });
    }

    #[test]
    fn both_strands_share_one_window_and_only_the_winner_leaves_it() {
        use graph::{Strand, StrandPolicy};

        // Against all As, T needs a mismatch forward but matches in reverse.
        struct Read<'a>(Watched<'a>);
        impl Query for Read<'_> {
            fn request(&self, bound: Option<usize>) -> (&[u8], Option<usize>) {
                self.0.request(bound);
                (b"T", bound)
            }
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        pool.install(|| {
            let dag = chain(8192);
            let w = placement_window(&dag);
            let count = 2 * w + 3;
            let admitted = AtomicUsize::new(0);
            let input = || {
                (0..count).map(|_| {
                    Read(Watched {
                        views: AtomicUsize::new(0),
                        admitted: &admitted,
                        stop: None,
                    })
                })
            };
            let mut a = Aligner::new(Default::default()).unwrap();
            let mut paths = a
                .strands(StrandPolicy::Both)
                .alignments_against(input(), &dag);
            for i in 0..=w {
                let p = paths.next().unwrap().unwrap().unwrap();
                assert_eq!(p.strand, Strand::Reverse);
                assert_eq!(p.score(), 8196);
                assert_eq!(p.oriented.alignment.walk.len(), 8192);
                assert_eq!(admitted.load(SeqCst), if i < w { w } else { 2 * w });
            }
            drop(paths);
            assert_eq!(admitted.swap(0, SeqCst), 2 * w);
            let first = a
                .strands(StrandPolicy::Both)
                .scores_against(input(), &dag)
                .next()
                .unwrap()
                .unwrap()
                .unwrap();
            assert_eq!((first.strand, first.score), (Strand::Reverse, 8196));
            assert_eq!(admitted.load(SeqCst), count);
        });
    }

    #[test]
    fn oversized_walk_makes_progress_and_a_slice_still_returns_every_slot() {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        pool.install(|| {
            let n = (2 << 20) / size_of::<usize>() + 1;
            let dag = chain(n);
            assert_eq!(placement_window(&dag), 1);
            let mut a = Aligner::new(Default::default()).unwrap();
            let mut hits = a.alignments_against(["", ""], &dag);
            for _ in 0..2 {
                assert_eq!(
                    hits.next().unwrap().unwrap().unwrap().alignment.walk.len(),
                    n
                );
            }
            drop(hits);
            let small = chain(1);
            limits(&mut a, 1, 1);
            let rows = a.align_batch(&["A"; 1025], &small);
            assert_eq!(rows.len(), 1025);
            assert!(
                rows.into_iter()
                    .all(|p| p.unwrap().unwrap().alignment.walk == [1])
            );
        });
    }
}

#[test]
fn duplicate_spellings_at_group_and_input_boundaries() {
    use bitfront::{
        Op::*,
        Run,
        graph::{Alignment, SINK, SOURCE},
    };
    // Both paths spell ACG. Pairing G (or deleting the entire path)
    // chooses predecessor 5 over 77. Neither array is in ID order.
    let dag = Dag::new(
        &[(10, b'A'), (77, b'C'), (5, b'C'), (90, b'G')],
        &[
            (10, 77),
            (77, 90),
            (90, SINK),
            (SOURCE, 10),
            (10, 5),
            (5, 90),
        ],
    )
    .unwrap();
    let hit = |score, n, edits: &[(bitfront::Op, usize)]| {
        Some(Placement {
            alignment: Alignment {
                score,
                query: 0..n,
                walk: vec![10, 5, 90],
                runs: edits.iter().map(|&(op, len)| Run { op, len }).collect(),
            },
            start: SOURCE,
            end: 90,
        })
    };
    for second in [false, true] {
        let deletion = if second { 3 } else { 6 };
        let pairs = [(Match, 1), (Mismatch, 1), (Match, 1)];
        let cases: &[(&[u8], _, _)] = &[
            (b"ACG", Some(0), hit(0, 3, &[(Match, 3)])),
            (b"ATG", Some(1), None),
            (
                b"AG",
                Some(deletion),
                hit(deletion, 2, &[(Match, 1), (Delete, 1), (Match, 1)]),
            ),
            (b"", Some(8), hit(8, 0, &[(Delete, 3)])),
            (b"A\xffG", Some(2), hit(2, 3, &pairs)),
            (b"AG", Some(deletion - 1), None),
            (b"A\0G", None, hit(2, 3, &pairs)),
        ];
        let mut a = Aligner::new(Scoring {
            second_gap: second.then_some(Gap { open: 0, extend: 3 }),
            bound: Some(0),
            ..Default::default()
        })
        .unwrap();
        limits(&mut a, 2050, 1 << 20);
        let reads = || cases.iter().cycle().take(2053);
        let requests = || reads().map(|&(q, bound, _)| Request::new(q, bound));
        let mut paths = a.alignments_against(requests(), &dag);
        for (_, _, want) in reads() {
            assert_eq!(paths.next().unwrap().unwrap().as_ref(), want.as_ref());
        }
        assert!(paths.next().is_none());
        drop(paths);
        assert!(
            a.scores_against(requests(), &dag)
                .eq(reads().map(|(_, _, p)| Ok(p.as_ref().map(|h| h.alignment.score))))
        );
    }
}

// Compare complete public scalar calls with the shared two-orientation
// worker, including long exact stretches, retries and mixed bounds.
#[test]
fn strands_match_separate_scalar_calls_on_the_same_branching_graph() {
    use graph::{Strand, StrandPolicy, StrandScore};
    let mut state = 19221u64;
    let n = if cfg!(debug_assertions) { 47 } else { 513 };
    let text: Vec<_> = (0..n)
        .map(|_| {
            state = state * 16807 % 2147483647;
            b"ACGT"[state as usize % 4]
        })
        .collect();
    let mut nodes: Vec<_> = text
        .iter()
        .copied()
        .enumerate()
        .map(|(i, b)| (i + 1, b))
        .collect();
    let mut edges: Vec<_> = (0..n).map(|i| (i, i + 1)).collect();
    let alt = graph::SINK - 1;
    nodes.push((alt, b'T'));
    edges.extend([(n, graph::SINK), (n / 3, alt), (alt, n / 3 + 2)]);
    let d = Dag::new(&nodes, &edges).unwrap();
    let rc = |q: &[u8]| {
        q.iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => unreachable!(),
            })
            .collect::<Vec<_>>()
    };
    let mut near = rc(&text);
    near[10..15].fill(b'A');
    let mut long_gap = text.clone();
    long_gap.drain(n / 4..n / 2);
    let reads = [
        rc(&text),
        text.clone(),
        near,
        long_gap,
        vec![b'C'; n],
        vec![b'A'; n],
        vec![b'T'; n * 2],
        text[3..6].to_vec(),
    ];
    // Check the ordinary stream on the same reads, including single-threaded WASI.
    compare(&d, &reads, Scoring::default());
    let requests = reads
        .iter()
        .zip([
            Some(0),
            None,
            Some(12),
            None,
            Some(1),
            None,
            Some(usize::MAX),
            None,
        ])
        .map(|(q, k)| Request::new(q, k))
        .collect::<Vec<_>>();
    let overlap = |query_prefix, query_suffix| {
        Mode::Overlap(FreeEnds {
            query_prefix,
            query_suffix,
            graph_prefix: 3,
            graph_suffix: 1,
        })
    };
    for mode in [
        Mode::Global,
        Mode::Prefix,
        Mode::Infix,
        overlap(1, 2),
        Mode::Local { reward: 2 },
    ] {
        for second_gap in [None, Some(Gap { open: 0, extend: 3 })] {
            let s = Scoring {
                mode,
                second_gap,
                bound: Some(0),
                ..Default::default()
            };
            let flipped = if mode == overlap(1, 2) {
                Scoring {
                    mode: overlap(2, 1),
                    ..s
                }
            } else {
                s
            };
            let mut a = Aligner::new(s).unwrap();
            let mut b = a.strands(StrandPolicy::Both);
            let scores = b.score_batch(&requests, &d);
            let hits = b.align_batch(&requests, &d);
            assert_eq!(
                hits,
                b.alignments_against(&requests, &d).collect::<Vec<_>>()
            );
            for ((slot, num), request) in hits.into_iter().zip(scores).zip(&requests) {
                let f = scalar(s, request.query, &d, request.bound);
                let r = scalar(flipped, &rc(request.query), &d, request.bound);
                let take_r = match (f.0.unwrap(), r.0.unwrap()) {
                    (_, None) => false,
                    (None, _) => true,
                    (Some(x), Some(y)) => {
                        if matches!(mode, Mode::Local { .. }) {
                            x < y
                        } else {
                            x > y
                        }
                    }
                };
                let (strand, expected) = if take_r {
                    (Strand::Reverse, r)
                } else {
                    (Strand::Forward, f)
                };
                assert_eq!(
                    num.unwrap(),
                    expected
                        .0
                        .unwrap()
                        .map(|score| StrandScore { score, strand })
                );
                let hit = slot.unwrap();
                if let Some(ref p) = hit {
                    assert_eq!(p.strand, strand);
                    let x = &p.oriented.alignment.query;
                    let m = request.query.len();
                    assert_eq!(
                        p.query,
                        if take_r {
                            m - x.end..m - x.start
                        } else {
                            x.clone()
                        }
                    );
                }
                assert_eq!(hit.map(|p| p.oriented), expected.1.unwrap());
            }
        }
    }
}
