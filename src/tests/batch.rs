use super::{local::oracle as local_oracle, oracle as unit};
use crate::{
    AlignmentSteps, CigarFormat, Op, Run,
    affine::{self, Gap, Mode, tests::oracle as affine_oracle},
    batch::{Aligner, Alignment, Error, Scoring},
    local,
};
use std::{cell::Cell, num::NonZeroUsize, rc::Rc};

mod oracle;
use oracle::{Score, paths, score};

type Pair<'a> = (&'a [u8], &'a [u8]);
const FREE: Mode = Mode::EndsFree {
    query_prefix: 2,
    query_suffix: 1,
    target_prefix: 1,
    target_suffix: 2,
};
const SHORT: Gap = Gap { open: 0, extend: 2 };
const LONG: Gap = Gap { open: 3, extend: 1 };

fn models(mut check: impl FnMut(Scoring)) {
    for mode in [Mode::Global, Mode::Prefix, Mode::Suffix, Mode::Infix, FREE] {
        if mode != FREE {
            for max_distance in [None, Some(0), Some(1)] {
                check(Scoring::Levenshtein { mode, max_distance });
            }
        }
        for second_gap in [None, Some(LONG)] {
            for max_score in [None, Some(4)] {
                check(Scoring::Affine {
                    mode,
                    mismatch: 7,
                    gap: SHORT,
                    second_gap,
                    max_score,
                });
            }
        }
    }
    for min_score in [0, 4] {
        check(Scoring::Local { min_score });
        for second_gap in [None, Some(LONG)] {
            check(Scoring::LocalAffine {
                reward: 4,
                mismatch: 7,
                gap: SHORT,
                second_gap,
                min_score,
            });
        }
    }
}

fn check(scoring: Scoring, pairs: &[Pair<'_>], expected: &[Score]) {
    let mut a = Aligner::new(scoring).unwrap();
    assert!(a.score_batch(&[]).is_empty());
    assert!(a.align_batch(&[]).is_empty());
    assert!(a.scores(pairs[..0].iter().copied()).next().is_none());
    assert!(a.alignments(pairs[..0].iter().copied()).next().is_none());

    // One workspace, changing shapes and alternating score and path calls.
    for (&(q, t), &best) in pairs.iter().zip(expected) {
        assert_eq!(a.score(q, t), best);
        oracle::location(scoring, q, t, best, a.locate(q, t));
        paths(scoring, &[(q, t)], &[best], std::iter::once(a.align(q, t)));
    }
    a.set_batch_limits(
        NonZeroUsize::new(3).unwrap(),
        NonZeroUsize::new(10).unwrap(),
    );
    for width in [1, 5, pairs.len()] {
        for (chunk, answers) in pairs.chunks(width).zip(expected.chunks(width)) {
            assert_eq!(a.score_batch(chunk), answers);
            paths(scoring, chunk, answers, a.align_batch(chunk).into_iter());
        }
    }
    assert!(a.scores(pairs.iter().copied()).eq(expected.iter().copied()));
    paths(
        scoring,
        pairs,
        expected,
        a.alignments(pairs.iter().copied()),
    );
}

#[test]
fn partitions_and_workers_preserve_hits_misses_and_pair_errors() {
    // Paired gaps beat a mismatch. The two gap pieces tie at three bytes;
    // the longer gap below must use the second piece when available.
    let pairs: &[Pair<'_>] = &[
        (b"AB", b"AB"),
        (b"AAAA", b"TTTT"),
        (b"ABC", b"AXC"),
        (b"", b""),
        (b"", b"\xff"),
        (b"\0", b""),
        (b"\xff\0", b"\0\xff\0"),
        (b"ABA", b"ABABABA"),
        (b"AAAAAA", b"AAAA"),
        (b"AB", b""),
        (b"AB", b"BA"),
        (b"__ACGT", b"ACGT.."),
        (b"aACGTz", b"bACGTy"),
        (b"CC", b"C"),
        (b"ABCDxyzEFGH", b"ABCDEFGH"),
        (b"ABCDEFGH", b"ABCDxyzvwEFGH"),
        (b"ABXCD", b"ABYCD"),
        (b"a", b"aa"),
        (b"ACGT", b"ACGT"),
    ];
    let reference = b"\xff\0ABABABA\0".as_slice();
    let shared = pairs
        .iter()
        .map(|&(q, _)| (q, reference))
        .collect::<Vec<_>>();
    let pools = [1, 3].map(|n| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
    });
    models(|scoring| {
        let answers = |pairs: &[Pair<'_>]| {
            pairs
                .iter()
                .map(|&(q, t)| score(scoring, q, t))
                .collect::<Vec<_>>()
        };
        let expected = answers(pairs);
        let against = answers(&shared);
        for pool in &pools {
            pool.install(|| {
                check(scoring, pairs, &expected);
                let mut a = Aligner::new(scoring).unwrap();
                let queries = || pairs.iter().map(|&(q, _)| q);
                assert!(
                    a.scores_against(queries(), reference)
                        .eq(against.iter().copied())
                );
                paths(
                    scoring,
                    &shared,
                    &against,
                    a.alignments_against(queries(), reference),
                );
            });
        }
    });
}

#[test]
fn unit_traceback_reuses_spill_and_checkpoints_across_hits_and_misses() {
    // Every 255 in the query costs an edit in every span mode. Substitute
    // one target byte per marker except where a marker was omitted entirely.
    let marked = |edits: usize, spacing: usize, gap: usize| {
        let mut query = Vec::new();
        let mut target = Vec::new();
        for i in 0..(edits - 1) * spacing + 1 {
            let byte = (i % 251) as u8;
            let marker = i % spacing == 0;
            query.push(if marker { 255 } else { byte });
            if !marker || i / spacing >= gap {
                target.push(byte);
            }
        }
        (query, target)
    };
    let (wide, short) = marked(193, 17, 1);
    let (strip, narrow) = marked(187, 19, 172);
    let (miss, over) = marked(194, 23, 1);
    let (spill, text) = marked(100, 100, 0);
    let pairs: &[Pair<'_>] = &[
        (&wide, &short),
        (b"X\0Y", b"Z\0Y"),
        (&strip, &narrow),
        (&miss, &over),
        (&spill, &text),
        (b"", b""),
        (&wide, &short),
    ];
    let expected = [
        Some(193),
        Some(1),
        Some(187),
        None,
        Some(100),
        Some(0),
        Some(193),
    ]
    .map(Ok);

    // Each prefix omits just the first marker from the target, ruling out
    // a diagonal certificate. At depth 256 the replay stride changes; the
    // global hit at 513 saves that row only on the forward side.
    let (q, t) = marked(514, 17, 1);
    let distances = [513, 1, 255, 256, 257, 514, 511, 512, 513];
    let checkpoints = distances.map(|d| {
        let n = (d - 1) * 17 + 1;
        (&q[..n], &t[..n - 1])
    });
    let bounded = distances.map(|d| Ok((d <= 513).then_some(d)));

    for (limit, pairs, expected) in [
        (193, pairs, expected.as_slice()),
        (513, checkpoints.as_slice(), bounded.as_slice()),
    ] {
        for mode in [Mode::Global, Mode::Prefix, Mode::Suffix, Mode::Infix] {
            let scoring = Scoring::Levenshtein {
                mode,
                max_distance: Some(limit),
            };
            let mut a = Aligner::new(scoring).unwrap();
            // Force every chunk through the same worker. Keep all earlier paths
            // alive until the final call has overwritten the scratch again.
            a.set_batch_limits(NonZeroUsize::MIN, NonZeroUsize::MAX);
            let hits: Vec<_> = a.alignments(pairs.iter().copied()).collect();
            paths(scoring, pairs, expected, hits.into_iter());
        }
    }
}

#[test]
fn fixed_local_reuses_strips_and_traceback_across_shapes() {
    // Large length gaps force SIMD; a mismatch every third byte defeats
    // containment and leaves a wide reverse band for traceback. Switch
    // from byte promotion to word-only strips (255 in rows), then back.
    let q = b"ACG".repeat(89);
    let t = b"ATG".repeat(257);
    let rows = b"\xff1Z".repeat(77);
    let cols = b"\xff2Z".repeat(45);
    let pairs: [Pair<'_>; 5] = [(&q, &t), (b"xy", b"z"), (&rows, &cols), (&t, &q), (&q, &t)];
    let scores = pairs.map(|(q, t)| local_oracle::smith_waterman(q, t));
    for min_score in [0, scores[2], scores[2] + 1] {
        let expected = scores.map(|s| Ok((s >= min_score).then_some(s)));
        check(Scoring::Local { min_score }, &pairs, &expected);
    }
}

#[test]
fn unique_paths_agree_with_individual_apis() {
    let (q, t) = (b"ABCDXEFGH".as_slice(), b"\xffABCDYEFGH\0".as_slice());
    let compare = |scoring, optimum, individual: &dyn AlignmentSteps| {
        let mut a = Aligner::new(scoring).unwrap();
        assert_eq!(a.score(q, t), Ok(Some(optimum)));
        let path = a.align(q, t).unwrap().unwrap();
        assert_eq!(path.score, optimum);
        assert!(path.steps().eq(individual.steps()));
        assert_eq!(
            path.stats(q.len(), t.len()),
            individual.stats(q.len(), t.len())
        );
        assert_eq!(path.cigar(CigarFormat::Extended).to_string(), "4=1X4=");
        assert_eq!(path.cigar(CigarFormat::Standard).to_string(), "9M");
        oracle::replay(scoring, q, t, path);
    };
    let mode = Mode::Infix;
    compare(
        Scoring::Levenshtein {
            mode,
            max_distance: Some(1),
        },
        crate::infix_distance(q, t).unwrap(),
        &crate::infix_align(q, t).unwrap(),
    );
    let mut a = affine::Aligner::two_piece(2, SHORT, LONG).unwrap();
    compare(
        Scoring::Affine {
            mode,
            mismatch: 2,
            gap: SHORT,
            second_gap: Some(LONG),
            max_score: Some(2),
        },
        a.score(q, t, mode).unwrap(),
        &a.align(q, t, mode).unwrap(),
    );
    compare(
        Scoring::Local { min_score: 15 },
        local::score(q, t).unwrap(),
        &local::align(q, t).unwrap(),
    );
    let mut a = local::Aligner::two_piece(4, 2, SHORT, LONG).unwrap();
    compare(
        Scoring::LocalAffine {
            reward: 4,
            mismatch: 2,
            gap: SHORT,
            second_gap: Some(LONG),
            min_score: 30,
        },
        a.score(q, t).unwrap(),
        &a.align(q, t).unwrap(),
    );
}

#[test]
fn invalid_models_fail_before_any_pairs_are_needed() {
    assert!(matches!(
        Aligner::new(Scoring::Levenshtein {
            mode: FREE,
            max_distance: None
        }),
        Err(Error::InvalidMode)
    ));
    let zero = Gap { open: 1, extend: 0 };
    for (mismatch, gap, second_gap) in [(0, SHORT, None), (1, zero, None), (1, SHORT, Some(zero))] {
        let affine = Scoring::Affine {
            mode: Mode::Global,
            mismatch,
            gap,
            second_gap,
            max_score: None,
        };
        assert!(matches!(
            Aligner::new(affine),
            Err(Error::Affine(affine::Error::InvalidPenalties))
        ));
        let local = Scoring::LocalAffine {
            reward: 2,
            mismatch,
            gap,
            second_gap,
            min_score: 0,
        };
        assert!(matches!(
            Aligner::new(local),
            Err(Error::Local(local::AffineError::InvalidScoring))
        ));
    }
    let local = Scoring::LocalAffine {
        reward: 0,
        mismatch: 1,
        gap: SHORT,
        second_gap: None,
        min_score: 0,
    };
    assert!(matches!(
        Aligner::new(local),
        Err(Error::Local(local::AffineError::InvalidScoring))
    ));
}

#[test]
fn overflow_is_a_slot_error_except_above_an_affine_maximum() {
    let pairs: &[Pair<'_>] = &[(b"a", b"a"), (b"ab", b""), (b"ab", b"ab"), (b"x", b"x")];
    let max = usize::MAX;
    for max_score in [None, Some(max)] {
        let gap = Gap {
            open: 0,
            extend: max,
        };
        let scoring = Scoring::Affine {
            mode: Mode::Global,
            mismatch: 1,
            gap,
            second_gap: None,
            max_score,
        };
        let overflow = if max_score.is_some() {
            Ok(None)
        } else {
            Err(Error::Affine(affine::Error::ScoreOverflow))
        };
        check(
            scoring,
            pairs,
            &[Ok(Some(0)), overflow, Ok(Some(0)), Ok(Some(0))],
        );
    }
    let scoring = Scoring::LocalAffine {
        reward: max,
        mismatch: 1,
        gap: SHORT,
        second_gap: None,
        min_score: max,
    };
    let overflow = Err(Error::Local(local::AffineError::ScoreOverflow));
    check(
        scoring,
        pairs,
        &[Ok(Some(max)), Ok(None), overflow, Ok(Some(max))],
    );
}

#[test]
fn long_first_job_then_small_jobs_across_a_stream_boundary() {
    // Force wide affine offsets without a quadratic reference. Every absent
    // byte must cost at least two, and substituting exactly those attains it.
    let t = vec![0; 32_769];
    let mut q = t.clone();
    for i in (0..q.len()).step_by(512) {
        q[i] = 255;
    }
    let small: &[Pair<'_>] = &[
        (b"", b""),
        (b"A", b"B"),
        (b"ab", b"a"),
        (b"X", b"abc"),
        (b"yz", b"yz"),
    ];
    let mut pairs = vec![(q.as_slice(), t.as_slice())];
    pairs.extend(small.iter().copied().cycle().take(1_031));
    let scoring = Scoring::Affine {
        mode: Mode::Global,
        mismatch: 2,
        gap: Gap { open: 3, extend: 2 },
        second_gap: None,
        max_score: None,
    };
    let mut expected = vec![Ok(Some(2 * q.len().div_ceil(512)))];
    expected.extend(pairs[1..].iter().map(|&(q, t)| score(scoring, q, t)));
    let mut a = Aligner::new(scoring).unwrap();
    for n in [1, 3] {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
            .install(|| {
                assert_eq!(a.score_batch(&pairs), expected);
                paths(
                    scoring,
                    &pairs,
                    &expected,
                    a.align_batch(&pairs).into_iter(),
                );
                assert!(a.scores(pairs.iter().copied()).eq(expected.iter().copied()));
                paths(
                    scoring,
                    &pairs,
                    &expected,
                    a.alignments(pairs.iter().copied()),
                );
            });
    }
}

#[test]
fn lazy_infinite_input_is_bounded_and_released_on_drop() {
    let mut a = Aligner::new(Scoring::Levenshtein {
        mode: Mode::Global,
        max_distance: None,
    })
    .unwrap();
    let count = Rc::new(Cell::new(0));
    let source = {
        let count = count.clone();
        std::iter::repeat_with(move || {
            let n = count.get();
            assert!(n < 1_024, "read beyond the first batch");
            count.set(n + 1);
            (vec![0; n % 4], b"")
        })
    };
    let mut scores = a.scores(source);
    assert_eq!(count.get(), 0);
    for n in 0..7 {
        assert_eq!(scores.next(), Some(Ok(Some(n % 4))));
    }
    drop(scores);
    assert_eq!(Rc::strong_count(&count), 1);
    assert_eq!(a.score(b"abc", b"a"), Ok(Some(2)));
    a.set_batch_limits(NonZeroUsize::MIN, NonZeroUsize::MAX);
    let queries = std::iter::once(b"a").chain(std::iter::from_fn(|| panic!("read ahead")));
    let path = a
        .alignments_against(queries, b"a")
        .next()
        .unwrap()
        .unwrap()
        .unwrap();
    assert_eq!(path.score, 0);
}

#[test]
fn byte_goal_counts_both_sides_but_not_a_shared_reference() {
    const LIMIT: usize = 1 << 20;
    let large = vec![1; LIMIT + 1];
    let pairs: &[Pair<'_>] = &[
        (&large, b""),
        (b"aa", &large[..LIMIT - 3]),
        (b"bb", b"bb"),
        (b"z", b"y"),
    ];
    let count = Cell::new(0);
    let mut a = Aligner::new(Scoring::Levenshtein {
        mode: Mode::Global,
        max_distance: Some(0),
    })
    .unwrap();
    let mut hits = a.alignments(
        pairs
            .iter()
            .copied()
            .inspect(|_| count.set(count.get() + 1)),
    );
    assert_eq!(count.get(), 0);
    assert!(matches!(hits.next(), Some(Ok(None))));
    assert_eq!(count.get(), 1); // the oversized pair alone
    assert!(matches!(hits.next(), Some(Ok(None))));
    assert_eq!(count.get(), 3); // the second and third together cross the goal
    let path = hits.next().unwrap().unwrap().unwrap();
    assert_eq!(
        path.runs,
        [Run {
            op: Op::Match,
            len: 2
        }]
    );
    assert!(matches!(hits.next(), Some(Ok(None))));
    assert!(hits.next().is_none());
    drop(hits);

    count.set(0);
    let queries: &[&[u8]] = &[b"A", b"B", &large, b"x"];
    let mut scores = a.scores_against(
        queries.iter().inspect(|_| count.set(count.get() + 1)),
        &large,
    );
    assert_eq!(count.get(), 0);
    assert_eq!(scores.next(), Some(Ok(None)));
    assert_eq!(count.get(), 3);
    assert!(scores.eq([Ok(None), Ok(Some(0)), Ok(None)]));

    count.set(0);
    a.set_batch_limits(NonZeroUsize::new(3).unwrap(), NonZeroUsize::new(2).unwrap());
    let queries: &[&[u8]] = &[b"a", b"b", b"", b"", b"", b"x"];
    let mut hits =
        a.alignments_against(queries.iter().inspect(|_| count.set(count.get() + 1)), b"x");
    assert!(matches!(hits.next(), Some(Ok(None))));
    assert_eq!(count.get(), 2); // byte limit reached exactly
    assert!(matches!(hits.next(), Some(Ok(None))));
    assert!(matches!(hits.next(), Some(Ok(None))));
    assert_eq!(count.get(), 5); // record limit reached by empty queries
    assert_eq!(hits.last().unwrap().unwrap().unwrap().score, 0);
}

#[test]
fn adjacent_fragments_of_the_same_gap_open_only_once() {
    use Op::*;
    let runs = [
        (Match, 1),
        (Insert, 1),
        (Insert, 2),
        (Delete, 2),
        (Delete, 1),
        (Insert, 1),
        (Match, 1),
        (Mismatch, 1),
    ]
    .into_iter()
    .map(|(op, len)| Run { op, len })
    .collect();
    let path = Alignment {
        score: 8,
        query: 2..9,
        target: 1..7,
        runs,
    };
    oracle::columns(b"__AxyzVBQ-", b"_AabcBR..", &path);
}
