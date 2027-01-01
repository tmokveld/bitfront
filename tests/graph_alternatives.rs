//! Different ordered walks, including deletions, on immutable targets.
use bitfront::{
    CigarFormat::Extended,
    affine::Gap,
    graph::{
        Dag, Error, FreeEnds, OverlapError, SINK, SOURCE, Strand, StrandError, StrandOutcome,
        StrandPolicy::{Both, Forward, Reverse},
        StrandScore,
        WalkOutcome::*,
        batch::{Aligner, Mode, Request, Scoring, alternative_window, placement_window},
        io::Target,
    },
    poa::Graph,
};
use std::{cell::Cell, num::NonZeroUsize};

fn parallel() -> Target {
    Target::read_gfa(&include_bytes!("fixtures/graph/parallel.gfa")[..]).unwrap()
}
fn worker(mode: Mode) -> Aligner {
    Aligner::new(Scoring {
        mode,
        ..Default::default()
    })
    .unwrap()
}

#[test]
fn a_real_score_at_the_temporary_sentinel_is_still_exact() {
    let d = Dag::new(&[(17, b'A')], &[(SOURCE, SINK), (SOURCE, 17), (17, SINK)]).unwrap();
    let top = u32::MAX as usize;
    for first in [top - 1, top, top.saturating_add(1)] {
        let mut a = Aligner::new(Scoring {
            gap: Gap {
                open: first - 1,
                extend: 1,
            },
            ..Default::default()
        })
        .unwrap();
        let mut view = a.strands(Both).alternatives();
        for bound in [None, Some(first), Some(usize::MAX)] {
            let row = view.align(Request::new("", bound), &d).unwrap();
            assert!(row.winner().unwrap().oriented.alignment.walk.is_empty());
            let other = row.alternative().unwrap();
            assert_eq!(other.strand, Strand::Forward);
            assert_eq!(other.score(), first);
            assert_eq!(other.oriented.alignment.walk, [17]);
            assert_eq!(other.cigar(Extended).to_string(), "1D");
            assert_eq!(row.walks().margin(), Some(first));
        }
        let row = view.align(Request::new("", Some(first - 1)), &d).unwrap();
        assert_eq!(row.walks().outcome(), Miss);
    }
}

#[test]
fn same_strand_exact_alternative_joins_the_same_cell() {
    let t = parallel();
    let mut a = worker(Mode::Global);
    let mut both = a.strands(Both);
    let primary = both.align("ACT", t.dag()).unwrap();
    let report = both
        .evidence()
        .alternatives()
        .align("ACT", t.dag())
        .unwrap();
    let evidence = report.strands().unwrap();
    assert_eq!(evidence.reverse(), StrandOutcome::Score(2));
    assert_eq!((evidence.tied(), evidence.margin()), (Some(false), Some(2)));
    let w = report.walks();
    assert_eq!((w.tied(), w.margin()), (Some(true), Some(0)));
    assert_eq!(report.winner(), primary.as_ref());
    let alt = report.alternative().unwrap();
    assert_eq!(
        w.outcome(),
        Hit(StrandScore {
            strand: Strand::Forward,
            score: 0
        })
    );
    for (hit, ids) in [(report.winner().unwrap(), [1, 2, 4]), (alt, [1, 3, 4])] {
        assert_eq!(hit.oriented.alignment.walk, ids);
        assert_eq!(hit.strand, Strand::Forward);
        assert_eq!((hit.oriented.start, hit.oriented.end), (0, 4));
        assert_eq!(hit.query, 0..3);
        assert_eq!(hit.cigar(Extended).to_string(), "3=");
        t.replay_stranded(b"ACT", hit).unwrap();
    }
}

#[test]
fn single_global_path_empty_and_positive_local_are_distinct() {
    let mut a = worker(Mode::Global);
    for (text, q) in [
        (b"ACGT".as_slice(), b"ACGT".as_slice()),
        (b"AA", b"A"),
        (b"", b""),
        (b"", b"CCCC"),
    ] {
        let g = Graph::from_read(text).unwrap();
        let report = a
            .strands(Both)
            .evidence()
            .alternatives()
            .align(q, g.dag())
            .unwrap();
        assert_eq!(report.walks().outcome(), Absent);
        assert_eq!(report.walks().tied(), Some(false));
        assert_eq!(report.walks().margin(), None);
        assert!(report.alternative().is_none());
        if text == b"ACGT" {
            assert_eq!(report.strands().unwrap().tied(), Some(true));
        }
        if text == b"AA" {
            assert_eq!(report.winner().unwrap().cigar(Extended).to_string(), "1D1=");
        }
    }
    let chain = Graph::from_read(b"AT").unwrap();
    let mut local = worker(Mode::Local { reward: 7 });
    let mut view = local.strands(Forward).alternatives();
    for (q, k, status) in [
        (
            "A",
            None,
            Hit(StrandScore {
                strand: Strand::Forward,
                score: 1,
            }),
        ),
        ("A", Some(2), Miss),
        ("A", Some(8), NoHit),
        ("G", None, Absent),
        ("G", Some(0), Miss),
        ("", None, Absent),
    ] {
        let result = view.align(Request::new(q, k), chain.dag()).unwrap();
        assert_eq!(result.walks().outcome(), status);
        if let Some(alt) = result.alternative() {
            assert_eq!(result.walks().margin(), Some(6));
            assert_eq!(alt.cigar(Extended).to_string(), "1=1D");
        }
    }
}

#[test]
fn empty_competitor_and_fully_clipped_primary_repeat_one_empty_walk() {
    let t = Target::from(Graph::from_read(b"C").unwrap().snapshot().unwrap());
    let mut a = worker(Mode::Infix);
    let result = a
        .strands(Forward)
        .alternatives()
        .align("C", t.dag())
        .unwrap();
    let other = result.alternative().unwrap();
    assert!(other.oriented.alignment.walk.is_empty());
    assert_eq!((other.oriented.start, other.oriented.end), (SOURCE, SOURCE));
    assert_eq!(other.cigar(Extended).to_string(), "1I");
    assert_eq!(result.walks().margin(), Some(6));
    let mut a = worker(Mode::Overlap(FreeEnds {
        query_prefix: 2,
        query_suffix: 1,
        graph_prefix: 1,
        graph_suffix: 1,
    }));
    let r = a
        .strands(Reverse)
        .alternatives()
        .align("AA", t.dag())
        .unwrap();
    let first = r.winner().unwrap();
    let second = r.alternative().unwrap();
    assert!(first.oriented.alignment.walk.is_empty());
    assert_eq!(first.score(), 0);
    assert_eq!(first.query, 2..2);
    assert_eq!(second.score(), 2);
    for h in [first, second] {
        t.replay_stranded(b"AA", h).unwrap();
    }
}

fn pair(a: u8, b: u8) -> Dag {
    Dag::new(
        &[(8, b'A'), (9, a), (17, b'A'), (18, b)],
        &[(0, 8), (8, 9), (9, SINK), (0, 17), (17, 18), (18, SINK)],
    )
    .unwrap()
}

#[test]
fn unavailable_unrepresentable_and_maximum_word() {
    let max = usize::MAX;
    let mut a = Aligner::new(Scoring {
        mismatch: max,
        gap: Gap {
            open: max,
            extend: 1,
        },
        ..Default::default()
    })
    .unwrap();
    let mut view = a.strands(Forward).alternatives();
    let d = pair(b'A', b'C');
    let qualified = view.align(Request::new("AA", Some(max)), &d).unwrap();
    assert_eq!(qualified.walks().margin(), Some(max));
    assert_eq!(qualified.alternative().unwrap().score(), max);
    assert_eq!(
        view.align(Request::new("AA", Some(max - 1)), &d)
            .unwrap()
            .walks()
            .outcome(),
        Miss
    );
    let d = Dag::new(
        &[(1, b'A'), (2, b'C'), (3, b'C')],
        &[(0, 1), (1, SINK), (0, 2), (2, 3), (3, SINK)],
    )
    .unwrap();
    let overflow = StrandError::Alignment(OverlapError::Alignment(Error::ScoreOverflow));
    assert_eq!(view.align("A", &d), Err(overflow));
    assert_eq!(
        view.align(Request::new("A", Some(max)), &d)
            .unwrap()
            .walks()
            .outcome(),
        Miss
    );
    // Both primaries cost MAX. After excluding AT, only forward has
    // a representable alternate. The other orientation still fails.
    let d = pair(b'T', b'C');
    assert_eq!(
        a.strands(Both).align("AA", &d).unwrap().unwrap().score(),
        max
    );
    assert_eq!(
        a.strands(Both).alternatives().align("AA", &d),
        Err(overflow)
    );
    let bounded = a
        .strands(Both)
        .alternatives()
        .align(Request::new("AA", Some(max)), &d)
        .unwrap();
    assert_eq!(bounded.walks().margin(), Some(0));
}

#[test]
fn a_trial_must_not_mask_an_unbounded_error_on_the_other_strand() {
    // Pad the AT / AC example to a size where a narrow trial could
    // return the forward hit while reporting a cutoff miss in reverse.
    let mut q = b"AT".repeat(32);
    let mut vertices: Vec<_> = q.iter().enumerate().map(|(i, &b)| (i + 1, b)).collect();
    vertices.push((65, b'C'));
    let mut edges: Vec<_> = (0..64).map(|v| (v, v + 1)).collect();
    edges.extend([(63, 65), (64, SINK), (65, SINK)]);
    let d = Dag::new(&vertices, &edges).unwrap();
    q[63] = b'A';
    let mut a = Aligner::new(Scoring {
        mismatch: usize::MAX,
        gap: Gap {
            open: usize::MAX,
            extend: 1,
        },
        ..Default::default()
    })
    .unwrap();
    let mut view = a.strands(Both).alternatives();
    assert_eq!(
        view.align(&q, &d),
        Err(StrandError::Alignment(OverlapError::Alignment(
            Error::ScoreOverflow
        )))
    );
    let row = view.align(Request::new(&q, Some(usize::MAX)), &d).unwrap();
    assert_eq!(row.walks().margin(), Some(0));
    assert_eq!(row.alternative().unwrap().strand, Strand::Forward);
}

#[test]
fn global_trial_miss_retries_until_the_original_bound_is_decided() {
    let g = b"A".repeat(96);
    let vertices: Vec<_> = g.iter().enumerate().map(|(i, &b)| (i + 1, b)).collect();
    let mut edges: Vec<_> = (0..96).map(|v| (v, v + 1)).collect();
    edges.extend([(4, 73), (96, SINK)]);
    let d = Dag::new(&vertices, &edges).unwrap();
    let mut a = worker(Mode::Global);
    let mut view = a.strands(Both).alternatives();
    for k in [
        None,
        Some(0),
        Some(8),
        Some(9),
        Some(72),
        Some(73),
        Some(usize::MAX),
    ] {
        let row = view.align(Request::new(&g, k), &d).unwrap();
        assert_eq!(row.winner().unwrap().score(), 0);
        if k.is_some_and(|k| k < 73) {
            assert_eq!(row.walks().outcome(), Miss);
        } else {
            assert_eq!(row.walks().margin(), Some(73));
            let other = row.alternative().unwrap();
            assert_eq!(other.strand, Strand::Forward);
            assert_eq!(other.oriented.alignment.walk.len(), 28);
        }
    }
}

#[test]
fn batches_streams_errors_consumption_and_worker_reuse() {
    let branch = Target::read_gfa(&include_bytes!("fixtures/graph/branch.gfa")[..]).unwrap();
    let d = branch.dag();
    let requests = [
        Request::new("ACT", Some(1)),
        Request::new("ACT", Some(2)),
        Request::new("AAU", None),
        Request::new("AAAA", Some(0)),
        Request::new("GTCC", None),
    ];
    let check = || {
        let mut a = worker(Mode::Infix);
        let mut f = a.strands(Forward).alternatives();
        let rows = f.align_batch(&requests, d);
        assert_eq!(rows[0].as_ref().unwrap().walks().outcome(), Miss);
        assert_eq!(rows[1].as_ref().unwrap().alternative().unwrap().score(), 2);
        assert!(rows[2].is_ok());
        let want = a
            .strands(Both)
            .evidence()
            .alternatives()
            .align_batch(&requests, d);
        assert!(matches!(
            want[2],
            Err(StrandError::InvalidDna {
                index: 2,
                byte: b'U'
            })
        ));
        assert_eq!(want[3].as_ref().unwrap().walks().outcome(), NoHit);
        assert_eq!(
            want[3].as_ref().unwrap().strands().unwrap().forward(),
            StrandOutcome::Miss
        );
        for row in want.iter().filter_map(|slot| slot.as_ref().ok()) {
            assert_eq!(row.walks().policy(), Both);
        }
        assert_eq!(
            want[0].as_ref().unwrap().alternative().unwrap().strand,
            Strand::Reverse
        );
        assert_eq!(want[0].as_ref().unwrap().walks().tied(), Some(true));
        a.set_batch_limits(NonZeroUsize::new(3).unwrap(), NonZeroUsize::new(5).unwrap());
        let pulls = Cell::new(0);
        let source = requests.iter().inspect(|_| pulls.set(pulls.get() + 1));
        let mut stream = a
            .strands(Both)
            .evidence()
            .alternatives()
            .alignments_against(source, d);
        assert_eq!(pulls.get(), 0);
        assert_eq!(stream.next().as_ref(), Some(&want[0]));
        assert_eq!(pulls.get(), 2);
        drop(stream);
        assert_eq!(pulls.get(), 2);
        let again = a
            .strands(Both)
            .evidence()
            .alternatives()
            .alignments_against(&requests, d)
            .collect::<Vec<_>>();
        assert_eq!(again, want);
        assert_eq!(
            a.strands(Forward)
                .alternatives()
                .alignments_against(&requests, d)
                .collect::<Vec<_>>(),
            rows
        );
        assert!(alternative_window(d) <= placement_window(d) / 2);
    };
    #[cfg(target_family = "wasm")]
    check();
    #[cfg(not(target_family = "wasm"))]
    for threads in [1, 4] {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(check);
    }
}

#[test]
fn exponentially_many_equal_spellings_need_only_two_witnesses() {
    let mut nodes = vec![];
    let mut edges = vec![];
    let mut prev = vec![SOURCE];
    let n = 128;
    for i in 0..n {
        let next = vec![SINK - 2 * i - 2, SINK - 2 * i - 1];
        for &v in &next {
            nodes.push((v, b'A'));
            for &u in &prev {
                edges.push((u, v));
            }
        }
        prev = next;
    }
    for v in prev {
        edges.push((v, SINK));
    }
    let t = Target::from(Dag::new(&nodes, &edges).unwrap());
    let q = vec![b'A'; n];
    let mut a = worker(Mode::Global);
    let r = a.strands(Both).alternatives().align(&q, t.dag()).unwrap();
    let first = r.winner().unwrap();
    let other = r.alternative().unwrap();
    assert_eq!(r.walks().tied(), Some(true));
    assert_eq!(other.oriented.alignment.walk[0], SINK - 1);
    assert_eq!(
        &first.oriented.alignment.walk[1..],
        &other.oriented.alignment.walk[1..]
    );
    for h in [first, other] {
        t.replay_stranded(&q, h).unwrap();
    }
}

#[test]
#[cfg(not(target_family = "wasm"))]
fn a_stalled_consumer_admits_only_one_two_witness_window() {
    use bitfront::graph::batch::Query;
    use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
    struct Read<'a>(&'a AtomicUsize);
    impl Query for Read<'_> {
        fn request(&self, _: Option<usize>) -> (&[u8], Option<usize>) {
            self.0.fetch_add(1, Relaxed);
            (b"", None)
        }
    }
    let n = 8192;
    let g = Graph::from_read(&vec![b'A'; n]).unwrap();
    let d = g.dag();
    for workers in [1, 4] {
        rayon::ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()
            .unwrap()
            .install(|| {
                let w = alternative_window(d);
                assert_eq!(w, workers * (1 << 20) / size_of::<usize>() / n);
                let seen = AtomicUsize::new(0);
                let mut worker = worker(Mode::Prefix);
                let mut stream = worker
                    .strands(Forward)
                    .alternatives()
                    .alignments_against((0..w * 2).map(|_| Read(&seen)), d);
                assert_eq!(seen.load(Relaxed), 0);
                for _ in 0..w {
                    let next = stream.next().unwrap().unwrap();
                    assert_eq!(next.alternative().unwrap().oriented.alignment.walk, [1]);
                    // One read of each size on pull and one solver request
                    // per member of the first window. The next group waits.
                    assert_eq!(seen.load(Relaxed), 3 * w);
                }
                drop(stream);
                assert_eq!(seen.load(Relaxed), 3 * w);
            });
    }
}
