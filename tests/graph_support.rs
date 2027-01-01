//! One vote per independent read. The reference below counts pairs of
//! consecutive walk IDs separately from expanded CIGAR columns.
use bitfront::{
    CigarFormat::Extended,
    Op, Run,
    affine::Gap,
    graph::{
        Dag, FreeEnds, SINK, SOURCE, Strand, StrandError, StrandPlacement,
        StrandPolicy::{self, Both, Forward, Reverse},
        batch::{Aligner, Mode, Request, Scoring},
        io::Target,
        support::{
            Edge, Error,
            Filter::{self, Canonical, ExcludeStrandTies},
            Support, Totals, Vertex,
        },
    },
    poa::Graph,
};
use std::{cell::Cell, collections::BTreeMap, num::NonZeroUsize};

fn branch() -> Target {
    Target::read_gfa(&include_bytes!("fixtures/graph/branch.gfa")[..]).unwrap()
}
fn reads() -> impl DoubleEndedIterator<Item = &'static str> {
    include_str!("fixtures/graph/evidence.fa")
        .lines()
        .filter(|s| !s.starts_with('>'))
}
fn worker() -> Aligner {
    Aligner::new(Scoring {
        mode: Mode::Infix,
        bound: Some(0),
        ..Default::default()
    })
    .unwrap()
}

type Counts = (Totals, Vec<Vertex>, Vec<Edge>);
fn dump(s: &Support<&Dag>) -> Counts {
    (s.totals(), s.vertices().collect(), s.edges().collect())
}

#[test]
fn branch_totals_checked_and_integrated_in_any_order() {
    let t = branch();
    let d = t.dag();
    let mut a = worker();
    for (filter, accepted, excluded, visits, traversals, ties) in [
        (Canonical, 3, 0, 11, 8, None),
        (ExcludeStrandTies, 2, 1, 8, 6, Some(1)),
    ] {
        let mut s = Support::new(d, Both, filter).unwrap();
        for q in reads() {
            let details = a.strands(Both).evidence().align(q, d).unwrap();
            s.observe(q.as_bytes(), details.winner(), Some(details.evidence()))
                .unwrap();
        }
        let baseline = dump(&s);
        assert_eq!(
            baseline.0,
            Totals {
                reads: 4,
                accepted,
                misses: 1,
                excluded,
                visits,
                traversals,
                strand_ties: ties,
                ..Default::default()
            }
        );
        assert_eq!(
            s.vertices().map(|v| v.matches).collect::<Vec<_>>(),
            [accepted, 0, 2, 2, accepted, accepted - 2, 0, 0]
        );
        assert!(s.vertices().all(|v| v.mismatches == 0 && v.deletions == 0));
        assert_eq!(
            s.edges()
                .map(|e| (e.from, e.to, e.traversals))
                .collect::<Vec<_>>(),
            [
                (1, 6, accepted - 2),
                (2, 6, 0),
                (3, 4, 2),
                (4, 5, 2),
                (5, 1, accepted),
                (5, 2, 0),
                (6, 7, 0),
                (7, 8, 0)
            ]
        );
        for chunk in [1, 2, 9] {
            s.clear();
            a.set_batch_limits(
                NonZeroUsize::new(chunk).unwrap(),
                NonZeroUsize::new(8).unwrap(),
            );
            s.align_stream(&mut a, reads().rev()).unwrap();
            assert_eq!(dump(&s), baseline);
            s.clear();
            s.align_batch(&mut a, &reads().collect::<Vec<_>>()).unwrap();
            assert_eq!(dump(&s), baseline);
        }
        let mut two = Support::new(d, Both, filter).unwrap();
        s.clear();
        for (i, q) in reads().enumerate() {
            if i % 2 == 0 {
                s.align(&mut a, q).unwrap();
            } else {
                two.align(&mut a, q).unwrap();
            }
        }
        s.merge(&two).unwrap();
        assert_eq!(dump(&s), baseline);
        // A deliberately duplicated vote or a flipped tie cannot pass.
        s.align(&mut a, "GTCC").unwrap();
        assert_ne!(dump(&s), baseline);
        let mut mistaken = Reference::default();
        if filter == ExcludeStrandTies {
            mistaken.counts.strand_ties = Some(0);
        }
        for q in reads() {
            let h = a.strands(Both).align(q, d).unwrap();
            // Misclassifying ACT in either direction changes the base counts.
            let omit = filter == Canonical && q == "ACT";
            mistaken.read(if omit { None } else { h.as_ref() }, false);
        }
        assert_ne!(mistaken.vertices[&1][0], baseline.1[0].matches);
    }
}

#[test]
#[cfg(not(target_family = "wasm"))]
fn workers_and_batch_sizes_do_not_change_counts() {
    let target = branch();
    let d = target.dag();
    let mut baseline = None;
    for n in [1, 2, 4] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap();
        for chunk in [3, 17, 1024] {
            let result = pool.install(|| {
                let mut a = worker();
                a.set_batch_limits(
                    NonZeroUsize::new(chunk).unwrap(),
                    NonZeroUsize::new(1 << 20).unwrap(),
                );
                let mut s = Support::new(d, Both, ExcludeStrandTies).unwrap();
                s.align_stream(&mut a, (0..256).flat_map(|_| reads()))
                    .unwrap();
                assert_eq!(s.totals().accepted, 512);
                dump(&s)
            });
            assert_eq!(&result, baseline.get_or_insert_with(|| result.clone()));
        }
    }
}

#[test]
fn observations_across_reverse_gaps_and_sparse_ids() {
    for (text, query, cigar, deleted) in [
        (&b"GGAC"[..], "GATCC", "3=1I1=", None),
        (b"GGATC", "GTCC", "3=1D1=", Some(3)),
    ] {
        let ids = &[SINK - 3, 8, 4, 7, 2][..text.len()];
        let nodes: Vec<_> = ids.iter().copied().zip(text.iter().copied()).collect();
        let arcs: Vec<_> = std::iter::once(SOURCE)
            .chain(ids.iter().copied())
            .zip(ids.iter().copied().chain([SINK]))
            .collect();
        let d = Dag::new(&nodes, &arcs).unwrap();
        let mut s = Support::new(&d, Both, Canonical).unwrap();
        let mut a = Aligner::new(Default::default()).unwrap();
        let h = a.strands(Both).align(query, &d).unwrap().unwrap();
        assert_eq!(h.strand, Strand::Reverse);
        assert_eq!(h.cigar(Extended).to_string(), cigar);
        s.observe(query.as_bytes(), Some(&h), None).unwrap();
        for (i, &id) in ids.iter().enumerate() {
            let v = s.vertices().find(|v| v.id == id).unwrap();
            let del = u64::from(Some(i) == deleted);
            assert_eq!(
                v,
                Vertex {
                    id,
                    matches: 1 - del,
                    mismatches: 0,
                    deletions: del
                }
            );
        }
        assert_eq!(s.edges().len(), ids.len() - 1);
        assert!(
            s.edges()
                .all(|e| e.traversals == 1 && ids.windows(2).any(|pair| pair == [e.from, e.to]))
        );
    }
}

#[test]
fn unpaired_before_filter_and_prefix_on_error() {
    let g = Graph::from_read(b"GG").unwrap();
    let mut a = Aligner::new(Default::default()).unwrap();
    let mut s = Support::new(g.dag(), Both, ExcludeStrandTies).unwrap();
    s.align(&mut a, "").unwrap(); // two deletion-only paths
    let mut local = Aligner::new(Scoring {
        mode: Mode::Local { reward: 2 },
        ..Default::default()
    })
    .unwrap();
    s.align(&mut local, "AA").unwrap(); // local zero
    assert_eq!(
        s.totals(),
        Totals {
            reads: 2,
            unpaired: 2,
            strand_ties: Some(2),
            ..Default::default()
        }
    );
    let counter = Cell::new(0);
    a.set_batch_limits(
        NonZeroUsize::new(2).unwrap(),
        NonZeroUsize::new(20).unwrap(),
    );
    let mut next = ["GG", "CC", "UT", "GG", "GG"]
        .into_iter()
        .inspect(|_| counter.set(counter.get() + 1));
    let err = s.align_stream(&mut a, &mut next).unwrap_err();
    assert_eq!(counter.get(), 4);
    assert_eq!(err.index, 2);
    assert!(matches!(
        err.error,
        Error::Alignment(StrandError::InvalidDna { index: 0, .. })
    ));
    assert_eq!(s.totals().reads, 4);
    assert_eq!(s.totals().accepted, 2);
    s.align_stream(&mut a, next).unwrap();
    assert_eq!(s.totals().accepted, 3);
    assert!(s.vertices().all(|v| v.matches == 3 && v.deletions == 0));
}

#[test]
fn forged_observations_missing_comparisons_and_failed_merges_are_atomic() {
    let t = branch();
    let d = t.dag();
    let mut a = worker();
    let mut s = Support::new(d, Both, ExcludeStrandTies).unwrap();
    s.align(&mut a, "GGAC").unwrap();
    let before = dump(&s);
    let q = b"GTCC";
    assert!(matches!(
        Support::new(d, Forward, ExcludeStrandTies),
        Err(Error::MissingEvidence)
    ));
    let selected = a.strands(Both).evidence().align(q, d).unwrap();
    let wrong = a.strands(Reverse).evidence().align(q, d).unwrap();
    let h = selected.winner();
    assert!(matches!(s.observe(q, h, None), Err(Error::MissingEvidence)));
    assert!(matches!(
        s.observe(q, h, Some(wrong.evidence())),
        Err(Error::Incompatible)
    ));
    assert!(s.observe(q, None, Some(selected.evidence())).is_err());
    assert!(s.observe(b"GGAC", h, Some(selected.evidence())).is_err());
    for edit in 0..12 {
        let (p, e) = a.strands(Both).evidence().align(q, d).unwrap().into_parts();
        let mut p = p.unwrap();
        let z = &mut p.oriented.alignment;
        match edit {
            0 => p.query.end += 1,
            1 => z.query.start += 1,
            2 => z.walk[0] = SOURCE,
            3 => z.walk[1] = SINK,
            4 => z.walk[1] = 7,
            5 => p.oriented.start = 4,
            6 => p.oriented.end = 2,
            7 => z.runs[0].op = Op::Mismatch,
            8 => z.runs[0].len = 0,
            9 => z.runs.push(Run {
                len: usize::MAX,
                op: Op::Insert,
            }),
            10 => z.score += 1,
            _ => p.strand = Strand::Forward,
        }
        assert!(s.observe(q, Some(&p), Some(e)).is_err(), "{edit}");
        assert_eq!(dump(&s), before);
    }
    let other = branch();
    let incompatible = Support::new(other.dag(), Both, ExcludeStrandTies).unwrap();
    assert!(matches!(s.merge(&incompatible), Err(Error::Incompatible)));
    let other = Support::new(d, Both, Canonical).unwrap();
    assert!(s.merge(&other).is_err());
    assert_eq!(dump(&s), before);
    // Even an excluded hit must replay before any diagnostics change.
    let (hit, e) = a
        .strands(Both)
        .evidence()
        .align("ACT", d)
        .unwrap()
        .into_parts();
    let mut hit = hit.unwrap();
    hit.oriented.start = SOURCE;
    assert!(s.observe(b"ACT", Some(&hit), Some(e)).is_err());
    assert_eq!(dump(&s), before);
    s.observe(q, h, Some(selected.evidence())).unwrap();
    assert_eq!(s.totals().accepted, 2);
}

#[derive(Default)]
struct Reference {
    counts: Totals,
    vertices: BTreeMap<usize, [u64; 3]>,
    edges: BTreeMap<(usize, usize), u64>,
}

impl Reference {
    fn read(&mut self, p: Option<&StrandPlacement>, tie: bool) {
        self.counts.reads += 1;
        let Some(p) = p else {
            self.counts.misses += 1;
            return;
        };
        if tie {
            *self.counts.strand_ties.as_mut().unwrap() += 1;
        }
        let h = &p.oriented.alignment;
        let columns = h
            .runs
            .iter()
            .flat_map(|r| std::iter::repeat_n(r.op, r.len))
            .filter(|&op| op != Op::Insert)
            .collect::<Vec<_>>();
        assert_eq!(columns.len(), h.walk.len());
        if columns.iter().all(|&op| op == Op::Delete) {
            self.counts.unpaired += 1;
        } else if tie {
            self.counts.excluded += 1;
        } else {
            self.counts.accepted += 1;
            for (&id, op) in h.walk.iter().zip(columns) {
                let c = match op {
                    Op::Match => 0,
                    Op::Mismatch => 1,
                    Op::Delete => 2,
                    Op::Insert => unreachable!(),
                };
                self.vertices.entry(id).or_default()[c] += 1;
                self.counts.visits += 1;
            }
            for ids in h.walk.windows(2) {
                *self.edges.entry((ids[0], ids[1])).or_default() += 1;
                self.counts.traversals += 1;
            }
        }
    }
}

fn compare(
    d: &Dag,
    requests: &[Request<Vec<u8>>],
    scoring: Scoring,
    policy: StrandPolicy,
    filter: Filter,
) {
    let mut a = Aligner::new(scoring).unwrap();
    let mut s = Support::new(d, policy, filter).unwrap();
    s.align_batch(&mut a, requests).unwrap();
    let mut expected = Reference::default();
    if filter == ExcludeStrandTies {
        expected.counts.strand_ties = Some(0);
    }
    let mut checked = Support::new(d, policy, filter).unwrap();
    for r in requests {
        let h = a.strands(policy).align(r, d).unwrap();
        let tie = filter == ExcludeStrandTies
            && h.is_some()
            && a.strands(Forward).score(r, d).unwrap().map(|s| s.score)
                == a.strands(Reverse).score(r, d).unwrap().map(|s| s.score);
        expected.read(h.as_ref(), tie);
        if policy == Forward {
            checked
                .observe_forward(&r.query, h.as_ref().map(|h| &h.oriented))
                .unwrap();
        } else {
            let e = a.strands(policy).evidence().score(r, d).unwrap().evidence();
            checked.observe(&r.query, h.as_ref(), Some(e)).unwrap();
        }
    }
    assert_eq!(dump(&s), dump(&checked));
    assert_eq!(s.totals(), expected.counts);
    for v in s.vertices() {
        assert_eq!(
            [v.matches, v.mismatches, v.deletions],
            expected.vertices.remove(&v.id).unwrap_or_default()
        );
    }
    for e in s.edges() {
        assert_eq!(
            e.traversals,
            expected.edges.remove(&(e.from, e.to)).unwrap_or_default()
        );
    }
    assert!(expected.vertices.is_empty() && expected.edges.is_empty());
}

#[test]
fn script_interpreter_on_branching_reads_and_mixed_bounds() {
    let t = branch();
    let mut state = 3191u64;
    let mut requests: Vec<_> = (0..40)
        .map(|i| {
            let q = (0..i)
                .map(|_| {
                    state = state * 16807 % 2147483647;
                    b"ACGTNa"[state as usize % 6]
                })
                .collect();
            Request::new(q, [None, Some(usize::MAX), Some(0), Some(3)][i % 4])
        })
        .collect();
    requests.extend([
        Request::new(b"AGT".to_vec(), None),
        Request::new(b"AA".repeat(65), None),
    ]);
    for mode in [
        Mode::Global,
        Mode::Infix,
        Mode::Prefix,
        Mode::Local { reward: 3 },
        Mode::Overlap(FreeEnds {
            graph_prefix: 2,
            graph_suffix: 3,
            ..Default::default()
        }),
    ] {
        for (policy, filter) in [
            (Forward, Canonical),
            (Reverse, Canonical),
            (Both, Canonical),
            (Both, ExcludeStrandTies),
        ] {
            compare(
                t.dag(),
                &requests,
                Scoring {
                    mode,
                    mismatch: 3,
                    gap: Gap { open: 0, extend: 2 },
                    second_gap: Some(Gap { open: 5, extend: 1 }),
                    ..Default::default()
                },
                policy,
                filter,
            );
        }
    }
}
