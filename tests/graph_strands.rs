//! Public callers, clipping, errors, reverse replay and ordered delivery.
use bitfront::{
    CigarFormat::Extended,
    Op, Run,
    affine::Gap,
    graph::{
        self, Dag, Error, FreeEnds, OverlapError, SINK, SOURCE, Strand, StrandError,
        StrandPlacement,
        StrandPolicy::{self, Both, Forward, Reverse},
        StrandScore,
        batch::{Aligner, Mode, Request, Scoring},
        io::Target,
    },
    poa::Graph,
};

fn worker(mode: Mode, bound: Option<usize>) -> Aligner {
    Aligner::new(Scoring {
        mode,
        bound,
        ..Scoring::default()
    })
    .unwrap()
}

fn local() -> Aligner {
    Aligner::new(Scoring {
        mode: Mode::Local { reward: 2 },
        mismatch: 1,
        gap: Gap { open: 0, extend: 2 },
        ..Scoring::default()
    })
    .unwrap()
}

fn branch() -> Target {
    Target::read_gfa(&include_bytes!("fixtures/graph/branch.gfa")[..]).unwrap()
}

fn ggac() -> Target {
    Target::read_gfa(&include_bytes!("fixtures/graph/ggac.gfa")[..]).unwrap()
}

fn single(bytes: &[u8]) -> Target {
    Graph::from_read(bytes).unwrap().snapshot().unwrap().into()
}

fn score(strand: Strand, score: usize) -> StrandScore {
    StrandScore { strand, score }
}

fn row(t: &Target, q: &[u8], p: Option<&StrandPlacement>) -> String {
    let mut buf = Vec::new();
    let emitted = t.write_stranded_gaf(&mut buf, "read", q, p).unwrap();
    assert_eq!(emitted, !buf.is_empty());
    String::from_utf8(buf).unwrap()
}

#[test]
fn imported_alternatives_use_the_winning_walk_and_original_name() {
    let t = branch();
    let d = t.dag();
    let mut ordinary = graph::Aligner::new(2, 5, 1).unwrap();
    assert_eq!(ordinary.score_infix_at_most(b"GTCC", d, 0), Ok(None));
    let exact = ordinary.align_infix(b"GGAC", d).unwrap();
    let c = ordinary.align_infix(b"ACT", d).unwrap();
    let g = ordinary.align_infix(b"AGT", d).unwrap();
    assert_ne!(c.alignment.walk, g.alignment.walk);
    let mut a = worker(Mode::Infix, Some(0));
    let mut out = Vec::new();
    let mut lines = include_str!("fixtures/graph/strands.fa").lines();
    while let Some(header) = lines.next() {
        let q = lines.next().unwrap().as_bytes();
        let name = header[1..].split_whitespace().next().unwrap();
        let p = a.strands(Both).align(q, d).unwrap();
        let s = a.strands(Both).score(q, d).unwrap();
        if let Some(hit) = &p {
            let (strand, expected) = match q {
                b"GTCC" => (Strand::Reverse, &exact),
                b"GGAC" => (Strand::Forward, &exact),
                b"ACT" => (Strand::Forward, &c),
                b"AGT" => (Strand::Forward, &g),
                _ => unreachable!(),
            };
            assert_eq!(s, Some(score(strand, 0)));
            assert_eq!(hit.strand, strand);
            assert_eq!(hit.query, 0..q.len());
            assert_eq!(&hit.oriented, expected);
            assert_eq!(t.replay_stranded(q, hit).unwrap().matches, q.len());
        } else {
            assert_eq!(name, "miss");
            assert_eq!(s, None);
        }
        assert_eq!(
            t.write_stranded_gaf(&mut out, name, q, p.as_ref()).unwrap(),
            p.is_some()
        );
    }
    assert_eq!(&out, include_bytes!("fixtures/graph/strands.gaf"));
    let rev = a.strands(Reverse).align(b"ACT", d).unwrap().unwrap();
    assert_eq!(rev.oriented, g);
    assert_eq!(
        row(&t, b"ACT", Some(&rev)),
        "read\t3\t0\t3\t-\t>left>g>right\t7\t2\t5\t3\t3\t255\tcg:Z:3=\tNM:i:0\n"
    );
}

#[test]
fn local_and_overlap_have_original_and_oriented_ranges() {
    let t = ggac();
    let mut a = local();
    let q = b"TTTGTCCA";
    let expected = graph::LocalAligner::new(2, 1, 0, 2)
        .unwrap()
        .align(b"TGGACAAA", t.dag())
        .unwrap();
    for policy in [Reverse, Both] {
        let mut worker = a.strands(policy);
        let hit = worker
            .align(Request::new(q, Some(8)), t.dag())
            .unwrap()
            .unwrap();
        assert_eq!(hit.strand, Strand::Reverse);
        assert_eq!(hit.oriented, expected);
        assert_eq!(hit.oriented.alignment.query, 1..5);
        assert_eq!(hit.query, 3..7);
        assert_eq!(&*hit.oriented_slice(q).unwrap(), b"GGAC");
        assert_eq!(
            row(&t, q, Some(&hit)),
            "read\t8\t3\t7\t-\t>ref\t4\t0\t4\t4\t4\t255\tcg:Z:4=\tNM:i:0\n"
        );
        // Replay only consumes 3..7, but both uncharged flanks must be DNA.
        t.replay_stranded(b"CCCGTCCG", &hit).unwrap();
        for bad in [b"UTTGTCCA", b"TTTGTCC\0"] {
            assert_eq!(&bad[hit.query.clone()], &q[hit.query.clone()]);
            assert!(matches!(
                worker.score(bad, t.dag()),
                Err(StrandError::InvalidDna { .. })
            ));
            assert!(matches!(
                worker.align(bad, t.dag()),
                Err(StrandError::InvalidDna { .. })
            ));
            assert!(hit.oriented_slice(bad).is_err());
            assert!(t.replay_stranded(bad, &hit).is_err());
            let mut out = Vec::new();
            assert!(
                t.write_stranded_gaf(&mut out, "read", bad, Some(&hit))
                    .is_err()
            );
            assert!(out.is_empty());
        }
        let miss = Request::new(q, Some(9));
        assert_eq!(worker.score(miss, t.dag()), Ok(None));
        assert_eq!(worker.align(miss, t.dag()), Ok(None));
    }
    for (t, q, rc, qp, qs, original, oriented) in [
        (t, "GTCCAA", "TTGGAC", 0, 2, 0..4, 2..6),
        (single(b"ACG"), "ACGT", "ACGT", 1, 0, 1..4, 0..3),
    ] {
        let caps = |query_prefix, query_suffix| FreeEnds {
            query_prefix,
            query_suffix,
            ..FreeEnds::default()
        };
        let mut a = worker(Mode::Overlap(caps(qp, qs)), Some(0));
        assert_eq!(a.strands(Forward).score(q, t.dag()), Ok(None));
        let p = graph::Aligner::new(2, 5, 1)
            .unwrap()
            .align_overlap(rc.as_bytes(), t.dag(), caps(qs, qp))
            .unwrap();
        assert_eq!(p.alignment.query, oriented);
        let hit = a.strands(Both).align(q, t.dag()).unwrap().unwrap();
        assert_eq!(hit.strand, Strand::Reverse);
        assert_eq!(hit.query, original);
        assert_eq!(
            hit.cigar(Extended).to_string(),
            format!("{}=", original.len())
        );
        assert_eq!(hit.oriented, p);
        assert!(t.replay_stranded(q.as_bytes(), &hit).is_ok());
    }
}

#[test]
fn reverse_runs_follow_the_walk_including_deletions_and_gap_crossovers() {
    let mut a = worker(Mode::Global, None);
    for (t, q, cigar) in [
        (ggac(), "GATCC", "3=1I1="),
        (
            Target::read_gfa(&b"S\tref\tGGATC\n"[..]).unwrap(),
            "GTCC",
            "3=1D1=",
        ),
    ] {
        let mut both = a.strands(Both);
        let hit = both
            .align(Request::new(q, Some(6)), t.dag())
            .unwrap()
            .unwrap();
        assert_eq!(hit.score(), 6);
        assert_eq!(hit.strand, Strand::Reverse);
        assert_eq!(hit.cigar(Extended).to_string(), cigar);
        let n = hit.oriented.alignment.walk.len();
        let m = q.len();
        assert_eq!(
            row(&t, q.as_bytes(), Some(&hit)),
            format!("read\t{m}\t0\t{m}\t-\t>ref\t{n}\t0\t{n}\t4\t5\t255\tcg:Z:{cigar}\tNM:i:1\n")
        );
        assert_eq!(both.align(Request::new(q, Some(5)), t.dag()), Ok(None));
    }
    let t = ggac();
    let mut a = Aligner::new(Scoring {
        mismatch: 15,
        gap: Gap { open: 0, extend: 3 },
        second_gap: Some(Gap { open: 4, extend: 1 }),
        ..Default::default()
    })
    .unwrap();
    for (q, fee, cigar) in [
        ("GTACC", 3, "2=1I2="),
        ("GTAACC", 6, "2=2I2="),
        ("GTAAAAACC", 9, "2=5I2="),
    ] {
        let hit = a.strands(Both).align(q, t.dag()).unwrap().unwrap();
        assert_eq!(hit.cigar(Extended).to_string(), cigar);
        assert_eq!((hit.strand, hit.score()), (Strand::Reverse, fee));
        assert!(t.replay_stranded(q.as_bytes(), &hit).is_ok());
    }
}

#[test]
fn all_byte_values_preserve_case_or_report_the_first_invalid_original_offset() {
    let alphabet = b"ACGTRYKMBVDHSWNacgtrykmbvdhswn";
    let complements = b"TGCAYRMKVBHDSWNtgcayrmkvbhdswn";
    let mut a = worker(Mode::Global, Some(0));
    assert_eq!(StrandPolicy::default(), Forward);
    for byte in 0..=255 {
        let q = [b'A', byte, b'T'];
        let t = single(&q);
        let f = score(Strand::Forward, 0);
        assert_eq!(a.strands(Forward).score(q, t.dag()), Ok(Some(f)));
        assert_eq!(
            a.strands(Forward)
                .align(q, t.dag())
                .unwrap()
                .unwrap()
                .oriented,
            a.align_batch(&[q], t.dag())
                .pop()
                .unwrap()
                .unwrap()
                .unwrap()
        );
        if let Some(i) = alphabet.iter().position(|&b| b == byte) {
            let d = single(&[b'A', complements[i], b'T']);
            let p = a.strands(Reverse).align(q, d.dag()).unwrap().unwrap();
            assert_eq!(p.strand, Strand::Reverse);
            assert_eq!(
                &*p.oriented_slice(&q).unwrap(),
                &[b'A', complements[i], b'T']
            );
            assert_eq!(a.strands(Both).score(q, t.dag()), Ok(Some(f)));
        } else {
            let err = StrandError::InvalidDna { index: 1, byte };
            for policy in [Reverse, Both] {
                assert_eq!(a.strands(policy).score(q, t.dag()), Err(err));
                assert_eq!(a.strands(policy).align(q, t.dag()), Err(err));
                assert_eq!(a.strands(policy).score([b'A', byte, 0], t.dag()), Err(err));
            }
        }
    }
    for (q, t) in [("N", "A"), ("Y", "G"), ("r", "Y"), ("n", "N"), ("a", "T")] {
        let g = single(t.as_bytes());
        assert_eq!(a.strands(Both).score(q, g.dag()), Ok(None));
    }
    let g = single(b"NnR");
    assert_eq!(
        a.strands(Reverse).score("YnN", g.dag()),
        Ok(Some(score(Strand::Reverse, 0)))
    );
}

#[test]
fn empty_ranges_zero_ties_and_fully_clipped_overlaps() {
    let d = Dag::new(&[(77, b'C')], &[(SOURCE, SINK), (SOURCE, 77), (77, SINK)]).unwrap();
    let t = Target::from(d);
    let mut a = worker(Mode::Global, None);
    for (policy, expected) in [(Both, Strand::Forward), (Reverse, Strand::Reverse)] {
        let hit = a.strands(policy).align("", t.dag()).unwrap().unwrap();
        assert_eq!(
            (hit.strand, hit.score(), hit.query.clone()),
            (expected, 0, 0..0)
        );
        assert!(hit.oriented.alignment.walk.is_empty());
        assert_eq!(row(&t, b"", Some(&hit)), "");
        let h = local()
            .strands(policy)
            .align("AA", t.dag())
            .unwrap()
            .unwrap();
        assert_eq!((h.strand, h.score()), (expected, 0));
        assert_eq!(h.query, if policy == Reverse { 2..2 } else { 0..0 });
        assert_eq!(row(&t, b"AA", Some(&h)), "");
    }
    let t = single(b"GGAC");
    let free = FreeEnds {
        query_suffix: 2,
        graph_suffix: usize::MAX,
        ..Default::default()
    };
    let mut a = worker(Mode::Overlap(free), Some(0));
    let h = a.strands(Reverse).align("AA", t.dag()).unwrap().unwrap();
    assert_eq!(h.oriented.alignment.query, 2..2);
    assert_eq!(h.query, 0..0);
    assert_eq!(row(&t, b"AA", Some(&h)), "");
    assert_eq!(
        a.strands(Both).align("A", t.dag()),
        Err(StrandError::Alignment(OverlapError::InvalidFreeEnds))
    );
    let t = single(b"");
    let p = worker(Mode::Global, None)
        .strands(Reverse)
        .align("AAC", t.dag())
        .unwrap()
        .unwrap();
    assert_eq!(p.cigar(Extended).to_string(), "3I");
    assert_eq!(row(&t, b"AAC", Some(&p)), "");
}

#[test]
fn exact_hits_do_not_hide_errors_and_a_maximum_bound_is_still_a_bound() {
    let max = usize::MAX;
    let t = single(b"AA");
    let d = t.dag();
    let mut a = Aligner::new(Scoring {
        mismatch: max,
        gap: Gap {
            open: max,
            extend: 1,
        },
        ..Default::default()
    })
    .unwrap();
    let overflow = StrandError::Alignment(OverlapError::Alignment(Error::ScoreOverflow));
    for (q, strand) in [("AA", Strand::Forward), ("TT", Strand::Reverse)] {
        let mut b = a.strands(Both);
        assert_eq!(b.score(q, d), Err(overflow));
        assert_eq!(b.align(q, d), Err(overflow));
        for limit in [0, max] {
            let request = Request::new(q, Some(limit));
            assert_eq!(b.score(request, d), Ok(Some(score(strand, 0))));
            assert_eq!(b.align(request, d).unwrap().unwrap().strand, strand);
        }
    }
    let t = single(b"A");
    assert_eq!(
        a.strands(Both).score("C", t.dag()),
        Ok(Some(score(Strand::Forward, max)))
    );
    let mut a = worker(Mode::Local { reward: max }, Some(max));
    for q in ["AA", "TT"] {
        assert_eq!(a.strands(Both).score(q, d), Err(overflow));
        assert_eq!(a.strands(Both).align(q, d), Err(overflow));
    }
    assert_eq!(
        a.strands(Both).score("T", d),
        Ok(Some(score(Strand::Reverse, max)))
    );
}

#[test]
fn forged_hits_fail_before_any_output_including_omitted_hits() {
    let t = branch();
    let q = b"GTCC";
    let fresh = || {
        worker(Mode::Infix, None)
            .strands(Reverse)
            .align(q, t.dag())
            .unwrap()
            .unwrap()
    };
    let reject = |p: StrandPlacement, query: &[u8]| {
        let mut out = Vec::new();
        assert!(t.replay_stranded(query, &p).is_err());
        assert!(
            t.write_stranded_gaf(&mut out, "q", query, Some(&p))
                .is_err()
        );
        assert!(out.is_empty());
    };
    for bad in [&b"GACC"[..], b"GUCC", b"GTCCX"] {
        reject(fresh(), bad);
    }
    for mutate in [
        (|p: &mut StrandPlacement| p.query.end = usize::MAX) as fn(&mut StrandPlacement),
        |p| p.query.start = 5,
        |p| p.oriented.alignment.query.end = usize::MAX,
        |p| p.oriented.alignment.query.start = 1,
        |p| p.strand = Strand::Forward,
        |p| p.oriented.start = 1,
        |p| p.oriented.end = 7,
        |p| p.oriented.alignment.walk[2] = SINK,
        |p| p.oriented.alignment.walk[1] = 3,
        |p| p.oriented.alignment.walk[2] = 4,
        |p| p.oriented.alignment.walk.clear(),
        |p| p.oriented.alignment.runs[0].op = Op::Mismatch,
        |p| p.oriented.alignment.runs[0].op = Op::Delete,
        |p| p.oriented.alignment.runs[0].len = 0,
        |p| p.oriented.alignment.runs[0].len = usize::MAX,
        |p| {
            p.oriented.alignment.runs.push(Run {
                op: Op::Insert,
                len: usize::MAX,
            })
        },
    ] {
        let mut p = fresh();
        mutate(&mut p);
        reject(p, q);
    }
    let mut empty = local()
        .strands(Reverse)
        .align("", t.dag())
        .unwrap()
        .unwrap();
    empty.oriented.start = SINK;
    empty.oriented.end = SINK;
    reject(empty, b"");
}

#[cfg(not(target_family = "wasm"))]
#[test]
fn ordered_streams_reuse_graph_workers_and_drop_without_more_pulls() {
    use std::{cell::Cell, num::NonZeroUsize, rc::Rc};
    let g = branch();
    let other = ggac();
    let bad = Err(StrandError::InvalidDna {
        index: 1,
        byte: b'U',
    });
    let requests = [
        Request::new("GTCC", Some(0)),
        Request::new("GGAC", None),
        Request::new("AAAA", Some(0)),
        Request::new("AU", Some(usize::MAX)),
        Request::new("ACT", Some(0)),
        Request::new("AGT", Some(0)),
        Request::new("", None),
    ];
    let f = Ok(Some(score(Strand::Forward, 0)));
    let r = Ok(Some(score(Strand::Reverse, 0)));
    let expected = [r, f, Ok(None), bad, f, f, f];
    let mut a = worker(Mode::Infix, Some(1));
    a.set_batch_limits(NonZeroUsize::new(3).unwrap(), NonZeroUsize::new(7).unwrap());
    for n in [1, 4, 2, 1] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap();
        pool.install(|| {
            let d = g.dag();
            assert_eq!(a.strands(Both).score_batch(&requests, d), expected);
            assert_eq!(
                a.strands(Both)
                    .scores_against(&requests, d)
                    .collect::<Vec<_>>(),
                expected
            );
            let batch = a.strands(Both).align_batch(&requests, d);
            assert_eq!(
                a.strands(Both)
                    .alignments_against(requests, d)
                    .collect::<Vec<_>>(),
                batch
            );
            for (i, slot) in batch.into_iter().enumerate() {
                let value = slot.map(|hit| {
                    hit.map(|hit| {
                        g.replay_stranded(requests[i].query.as_bytes(), &hit)
                            .unwrap();
                        score(hit.strand, hit.score())
                    })
                });
                assert_eq!(value, expected[i]);
            }
            // Input stays on the caller. Pausing does not trigger another chunk.
            let pulls = Cell::new(0);
            let owner = Rc::new(());
            let reads = std::iter::repeat_with({
                let owner = Rc::clone(&owner);
                let pulls = &pulls;
                move || {
                    let _ = &owner;
                    pulls.set(pulls.get() + 1);
                    "GTCC"
                }
            });
            let mut stream = a.strands(Both).alignments_against(reads, d);
            assert_eq!(pulls.get(), 0);
            let first = stream.next().unwrap().unwrap().unwrap();
            assert_eq!(pulls.get(), 2);
            std::thread::sleep(std::time::Duration::from_millis(2));
            assert_eq!(pulls.get(), 2);
            drop(stream);
            assert_eq!(Rc::strong_count(&owner), 1);
            assert_eq!(pulls.get(), 2);
            assert_eq!(a.strands(Reverse).score("GTCC", other.dag()), r);
            assert_eq!(a.strands(Forward).score("GGAC", other.dag()), f);
            assert_eq!(first.oriented.alignment.walk, [3, 4, 5, 1]);
            assert_eq!(a.score_batch(&["GTCC"], d), [Ok(None)]);
        });
    }
}
