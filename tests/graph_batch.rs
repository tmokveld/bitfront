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
