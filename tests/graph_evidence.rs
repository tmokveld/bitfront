//! Public fixed-DAG reports, including outcomes with no winning placement.
use bitfront::{
    affine::Gap,
    graph::{
        Error, FreeEnds, OverlapError, Strand, StrandError,
        StrandOutcome::{Miss, NotRequested, Score},
        StrandPolicy::{Both, Forward, Reverse},
        batch::{Aligner, Mode, Request, Scoring},
        io::Target,
    },
    poa::Graph,
};
use std::{cell::Cell, num::NonZeroUsize};

fn branch() -> Target {
    Target::read_gfa(&include_bytes!("fixtures/graph/branch.gfa")[..]).unwrap()
}

fn reads() -> impl Iterator<Item = &'static str> {
    include_str!("fixtures/graph/evidence.fa")
        .lines()
        .skip(1)
        .step_by(2)
}

fn worker(mode: Mode, bound: Option<usize>) -> Aligner {
    Aligner::new(Scoring {
        mode,
        bound,
        ..Default::default()
    })
    .unwrap()
}

#[test]
fn compare_exact_scores_and_cutoff_outcomes() {
    let t = branch();
    let d = t.dag();
    let mut a = worker(Mode::Infix, Some(0));
    let queries: Vec<_> = reads().collect();
    let inputs: Vec<_> = queries.iter().map(|q| Request::new(q, None)).collect();
    let mut e = a.strands(Both).evidence();
    let scores = e.score_batch(&inputs, d);
    let paths = e.align_batch(&inputs, d);
    for (i, (strand, f, r)) in [
        (Strand::Forward, 0usize, 4usize),
        (Strand::Reverse, 4, 0),
        (Strand::Forward, 0, 0),
        (Strand::Forward, 4, 6),
    ]
    .into_iter()
    .enumerate()
    {
        let score = scores[i].unwrap();
        let hit = paths[i].as_ref().unwrap();
        let evidence = score.evidence();
        assert_eq!(hit.evidence(), evidence);
        assert_eq!(score.winner().unwrap().strand, strand);
        assert_eq!(score.winner().unwrap().score, f.min(r));
        assert_eq!(hit.winner().unwrap().strand, strand);
        assert_eq!(
            (evidence.forward(), evidence.reverse()),
            (Score(f), Score(r))
        );
        assert_eq!(evidence.tied(), Some(f == r));
        assert_eq!(evidence.margin(), Some(f.abs_diff(r)));
        t.replay_stranded(queries[i].as_bytes(), hit.winner().unwrap())
            .unwrap();
    }
    let paths = e.alignments_against(reads(), d).collect::<Vec<_>>();
    let scores = a
        .strands(Both)
        .evidence()
        .scores_against(reads(), d)
        .collect::<Vec<_>>();
    for (i, expected) in [
        (Score(0), Miss, Some(false), None),
        (Miss, Score(0), Some(false), None),
        (Score(0), Score(0), Some(true), Some(0)),
        (Miss, Miss, None, None),
    ]
    .into_iter()
    .enumerate()
    {
        let (p, evidence) = paths[i]
            .as_ref()
            .map(|s| (s.winner(), s.evidence()))
            .unwrap();
        let s = scores[i].unwrap();
        assert_eq!(evidence, s.evidence());
        assert_eq!(p.is_some(), i != 3);
        assert_eq!(s.winner().is_some(), i != 3);
        assert_eq!(
            (
                evidence.forward(),
                evidence.reverse(),
                evidence.tied(),
                evidence.margin()
            ),
            expected
        );
        assert_eq!(p, a.strands(Both).align(queries[i], d).unwrap().as_ref());
    }
}

#[test]
fn literal_bytes_palindromes_and_reversed_overlap_allowances() {
    let d = Graph::from_read(b"ACG").unwrap();
    let mut a = worker(
        Mode::Overlap(FreeEnds {
            query_prefix: 1,
            ..Default::default()
        }),
        Some(0),
    );
    for (policy, f, r, tie) in [
        (Forward, Miss, NotRequested, None),
        (Reverse, NotRequested, Score(0), None),
        (Both, Miss, Score(0), Some(false)),
    ] {
        let s = a.strands(policy).evidence().align("ACGT", d.dag()).unwrap();
        let e = s.evidence();
        assert_eq!(
            (e.forward(), e.reverse(), e.tied(), e.margin()),
            (f, r, tie, None)
        );
        if policy != Forward {
            let hit = s.winner().unwrap();
            assert_eq!((hit.strand, hit.query.clone()), (Strand::Reverse, 1..4));
        }
    }
    let bad = StrandError::InvalidDna {
        index: 0,
        byte: b'U',
    };
    for policy in [Both, Reverse] {
        let mut e = a.strands(policy).evidence();
        assert_eq!(e.score("UACG", d.dag()), Err(bad));
        assert_eq!(e.align("UACG", d.dag()), Err(bad));
        assert_eq!(
            e.score("", d.dag()),
            Err(StrandError::Alignment(OverlapError::InvalidFreeEnds))
        );
    }
    let mut a = worker(Mode::Global, None);
    let g = Graph::from_read(b"\0U\xff").unwrap();
    let s = a
        .strands(Forward)
        .evidence()
        .score(b"\0U\xff", g.dag())
        .unwrap();
    assert_eq!(s.evidence().forward(), Score(0));
    assert_eq!(s.evidence().reverse(), NotRequested);
    let g = Graph::from_read(b"ACGT").unwrap();
    let s = a.strands(Both).evidence().score("ACGT", g.dag()).unwrap();
    assert_eq!(s.evidence().tied(), Some(true));
    assert_eq!(s.evidence().margin(), Some(0));
    let s = a
        .strands(Reverse)
        .evidence()
        .score("ACGT", g.dag())
        .unwrap();
    assert_eq!(s.winner().unwrap().strand, Strand::Reverse);
    assert_eq!(s.evidence().tied(), None);
}

#[test]
fn indexed_overflow_and_mixed_overrides_do_not_hide_later_rows() {
    let g = Graph::from_read(b"AA").unwrap();
    let d = g.dag();
    let max = usize::MAX;
    let mut a = Aligner::new(Scoring {
        mismatch: max,
        gap: Gap {
            open: max,
            extend: 1,
        },
        bound: Some(0),
        ..Default::default()
    })
    .unwrap();
    let requests = [
        Request::new("AA", None),
        Request::new("AA", Some(max)),
        Request::new("AU", Some(1)),
        Request::new("TT", Some(0)),
        Request::new("CC", Some(max)),
        Request::new("AC", None),
    ];
    let scores = a.strands(Both).evidence().score_batch(&requests, d);
    let paths = a.strands(Both).evidence().align_batch(&requests, d);
    let overflow = StrandError::Alignment(OverlapError::Alignment(Error::ScoreOverflow));
    assert_eq!(scores[0], Err(overflow));
    assert_eq!(paths[0], Err(overflow));
    assert_eq!(scores[1].unwrap().evidence().reverse(), Miss);
    assert_eq!(
        scores[2],
        Err(StrandError::InvalidDna {
            index: 1,
            byte: b'U'
        })
    );
    assert_eq!(scores[3].unwrap().evidence().reverse(), Score(0));
    assert_eq!(scores[4].unwrap().winner(), None);
    assert_eq!(scores[5], Err(overflow));
    for (s, p) in scores.into_iter().zip(paths) {
        assert_eq!(s.map(|v| v.evidence()), p.map(|v| v.evidence()));
    }
    let h = Graph::from_read(b"A").unwrap();
    let s = a
        .strands(Both)
        .evidence()
        .score(Request::new("A", None), h.dag())
        .unwrap();
    assert_eq!(s.evidence().margin(), Some(max));
    let mut local = worker(Mode::Local { reward: max }, Some(max));
    assert_eq!(local.strands(Both).evidence().score("TT", d), Err(overflow));
}

#[test]
fn bounded_pulls_and_early_drop() {
    let t = branch();
    let mut a = worker(Mode::Infix, Some(0));
    a.set_batch_limits(NonZeroUsize::new(3).unwrap(), NonZeroUsize::new(7).unwrap());
    let pulls = Cell::new(0);
    let iter = reads().inspect(|_| pulls.set(pulls.get() + 1));
    let mut stream = a.strands(Both).evidence().alignments_against(iter, t.dag());
    assert_eq!(pulls.get(), 0);
    assert_eq!(
        stream.next().unwrap().unwrap().evidence().forward(),
        Score(0)
    );
    assert_eq!(pulls.get(), 2);
    drop(stream);
    assert_eq!(pulls.get(), 2);
    assert_eq!(
        a.strands(Both)
            .evidence()
            .score("ACT", t.dag())
            .unwrap()
            .evidence()
            .tied(),
        Some(true)
    );
}
