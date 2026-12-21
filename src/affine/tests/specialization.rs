use super::*;

#[test]
fn tight_global_gap_preserves_tied_paths_and_the_second_opening_boundary() {
    // Compare exact and one-below cutoffs to the unbounded path and the
    // independent optimum, including ties on either side of a substitution.
    for costs in [WGS, Costs { mismatch: 4, gaps: &[(4, 1)] }, Costs { mismatch: 2, gaps: &[(71, 3)] }] {
        let mut a = costs.aligner();
        for (short, long) in [
            (b"AAA".as_slice(), b"AXXA".as_slice()),
            (b"abXdefYh", b"abcd012345efgh"),
            (b"abcX", b"0123abcd"),
            (b"Xbcd", b"abcd0123"),
            (b"ABCDEFGH", b"ABXCDEFGYH"),
        ] {
            for (q, t) in [(short, long), (long, short)] {
                check(&mut a, q, t, Mode::Global, costs);
            }
        }
    }
}

#[test]
fn strict_crossover_and_normalization_in_either_order() {
    let q: Vec<_> = (1..=40).collect();
    for costs in [
        DUAL, Costs { mismatch: 4, gaps: &[(24, 1), (6, 2)] },
        Costs { mismatch: 12, gaps: &[(18, 6), (72, 3)] },
        // The pieces tie at one; the lower slope dominates thereafter.
        Costs { mismatch: 6, gaps: &[(0, 5), (3, 2)] },
        Costs { mismatch: 8, gaps: &[(9, 3), (1, 3)] },
        Costs { mismatch: 3, gaps: &[(2, 1), (2, 1)] },
    ] {
        let mut a = costs.aligner();
        for len in [18, 19, 1, 17, 20] {
            let mut t = [&q[..13], &vec![255; len], &q[13..]].concat();
            // Prevent the mandatory-gap shortcut. Infix can spend its
            // full budget on this gap, global has to pay back any drift.
            t[4] = 0;
            check(&mut a, &q, &t, Mode::Global, costs);
            check(&mut a, &t, &q, Mode::Infix, costs);
            t[4] = q[4];
            check(&mut a, &q, &t, Mode::Infix, costs);
        }
    }
}

#[test]
fn overflowing_first_byte_and_crossover_do_not_wrap() {
    let max = usize::MAX;
    for (a, b) in [
        (Gap { open: 0, extend: 2 }, Gap { open: max, extend: 1 }),
        (Gap { open: max - 2, extend: 3 }, Gap { open: max, extend: 1 }),
    ] {
        for (first, second) in [(a, b), (b, a)] {
            let mut x = Aligner::two_piece(6, first, second).unwrap();
            let cost = if a.open == 0 { 4 } else { 6 };
            assert_eq!(x.align_at_most(b"A", b"T", Mode::Global, cost - 1), Ok(None));
            assert_eq!(x.summary(b"A", b"T", Mode::Global).unwrap().score, cost);
            if a.open != 0 {
                assert_eq!(x.score(b"A", b"", Mode::Global), Err(Error::ScoreOverflow));
                assert_eq!(x.locate_at_most(b"", b"A", Mode::Global, max), Ok(None));
            }
        }
    }
    // The cheaper long piece first wins at a representable cost of MAX.
    let mut a = Aligner::two_piece(max, Gap { open: max - 5, extend: 3 }, Gap { open: max - 2, extend: 1 }).unwrap();
    assert_eq!(a.score_at_most(b"AA", b"", Mode::Global, max - 1), Ok(None));
    assert_eq!(a.align(b"AA", b"", Mode::Global).unwrap().score, max);
}

#[test]
fn sparse_scores_cross_the_word_limit_without_losing_tied_ends() {
    let max = usize::MAX;
    let free = Mode::EndsFree { query_prefix: 1, query_suffix: 0, target_prefix: 0, target_suffix: 1 };
    for gaps in [&[(max - 1, 1)][..], &[(max, 1), (max / 2, 1)], &[(0, max / 2), (max - 3, 1)]] {
        let costs = Costs { mismatch: max, gaps };
        let mut a = costs.aligner();
        for mode in [Mode::Global, Mode::Suffix, Mode::Infix, free] {
            for (q, t) in [(b"aa".as_slice(), b"bb".as_slice()), (b"ab", b"ac"), (b"abba", b"aa"), (b"a", b"ba")] {
                check(&mut a, q, t, mode, costs);
            }
        }
    }
}

#[test]
fn replacing_substitutions_by_opposing_gaps_preserves_optimal_placements() {
    // A mismatch at twice the one-byte gap cost can always be replaced
    // by two opposite gaps (coalescing only helps). Raising its cost to
    // MAX rules out dense wavefront rows but still permits the grid.
    // The optimum at every endpoint is unchanged. The runs need not agree.
    let gaps = &[(2, 2), (9, 1)];
    let dense = Costs { mismatch: 8, gaps };
    let sparse = Costs { mismatch: usize::MAX, gaps };
    let (mut a, mut b) = (dense.aligner(), sparse.aligner());
    let mut byte = random_byte(0x3289_ac30);
    let q: Vec<_> = (0..513).map(|_| byte() % 4).collect();
    let free = Mode::EndsFree { query_prefix: 3, query_suffix: 2, target_prefix: 7, target_suffix: 4 };
    for len in [6, 8, 7] {
        let mut t = [&[5; 7][..], &q[..256], &[6; 8][..len], &q[256..], &[7; 4]].concat();
        for i in [13, 173, 393] { t[i] = 8; }
        for mode in [Mode::Global, Mode::Prefix, Mode::Suffix, Mode::Infix, free] {
            let expected = a.locate(&q, &t, mode).unwrap();
            let k = expected.score;
            assert_eq!(b.locate(&q, &t, mode), Ok(expected));
            for (aligner, costs) in [(&mut a, dense), (&mut b, sparse)] {
                assert_eq!(aligner.score_at_most(&q, &t, mode, k - 1), Ok(None));
                assert_eq!(aligner.score(&q, &t, mode), Ok(k));
                let path = aligner.align_at_most(&q, &t, mode, k).unwrap().unwrap();
                assert_eq!(path.score, k);
                assert_eq!(aligner.summary(&q, &t, mode), Ok(replay(&q, &t, mode, costs, &path)));
            }
        }
    }
}

#[test]
fn zero_cost_containment_respects_both_window_edges_and_tie_orders() {
    let mut a = DUAL.aligner();
    // Only the middle two occurrences fit the limits. More starts than
    // ends forces the score-only search to read both inputs backwards.
    let short = b"abc";
    let long = b"abc.abc.abc.abc";
    for (prefix, suffix, first, last) in [(10, 8, Some(4), Some(8)), (8, 10, Some(4), Some(8)), (7, 7, None, None)] {
        let horizontal = Mode::EndsFree {
            query_prefix: 0, query_suffix: 0, target_prefix: prefix, target_suffix: suffix,
        };
        let vertical = Mode::EndsFree {
            query_prefix: prefix, query_suffix: suffix, target_prefix: 0, target_suffix: 0,
        };
        for (q, t, mode, start) in [
            (&short[..], &long[..], horizontal, first),
            (&long[..], &short[..], vertical, last),
        ] {
            check(&mut a, q, t, mode, DUAL);
            let hit = a.align_at_most(q, t, mode, 0).unwrap();
            assert_eq!(hit.as_ref().map(|p| p.query.start + p.target.start), start);
            if let Some(path) = hit {
                assert_eq!(replay(q, t, mode, DUAL, &path).matches, short.len());
            }
        }
    }

    let mut t = [b'A'; 8193];
    t[8192] = b'B';
    let q = [b'A'; 32768];
    let mode = Mode::EndsFree {
        query_prefix: q.len(), query_suffix: q.len(), target_prefix: 0, target_suffix: 0,
    };
    assert_eq!(a.score_at_most(&q, &t, mode, 0), Ok(None));
    assert_eq!(a.locate_at_most(&q, &t, mode, 0), Ok(None));
    assert_eq!(a.summary_at_most(&q, &t, mode, 0), Ok(None));
}

#[test]
fn absent_bytes_can_share_one_gap_or_tie_substitutions() {
    let target = b"ACGT".repeat(23);
    for costs in [WGS, DUAL, UNIT, Costs { mismatch: 4, gaps: &[(7, 3), (10, 1)] }] {
        let mut a = costs.aligner();
        for positions in [vec![7, 23, 39], vec![7, 8, 10, 11, 12], (6..30).collect(), vec![47]] {
            let mut q = target[2..50].to_vec();
            for i in positions { q[i] = if i % 2 == 0 { 255 } else { 0 }; }
            check(&mut a, &q, &target, Mode::Infix, costs);
            // A previously absent byte appears only off the candidate
            // diagonal. The later exact placement must still win.
            let t = [&target[..], &q].concat();
            check(&mut a, &q, &t, Mode::Infix, costs);
        }
    }
}

#[test]
fn absent_prefix_can_disprove_a_cutoff_before_the_script_is_verified() {
    let mut a = Aligner::new(1, 0, 2).unwrap();
    let q: Vec<_> = [0; 4].into_iter().chain(1..=255).collect();
    let t = vec![0; 1_000_000];
    assert_eq!(a.score_at_most(&q, &t, Mode::Infix, 1), Ok(None));
    assert_eq!(a.locate_at_most(&q, &t, Mode::Infix, 1), Ok(None));
    assert_eq!(a.summary_at_most(&q, &t, Mode::Infix, 1), Ok(None));
    assert_eq!(a.align_at_most(&q, &t, Mode::Infix, 1), Ok(None));
    // The rest of this diagonal is wrong, but a later placement can
    // still attain the lower bound. Equality must not terminate the proof.
    let mut q = [0; 32];
    q[4] = 1;
    q[5..].fill(2);
    let t = [&[0; 32][..], &q[..4], &[0], &q[5..]].concat();
    let path = a.align_at_most(&q, &t, Mode::Infix, 1).unwrap().unwrap();
    assert_eq!((path.score, path.target), (1, 32..64));
}

#[test]
fn mixed_seed_hits_follow_the_same_dp_after_widening() {
    let mut byte = random_byte(0x6cc4_d871);
    for costs in [WGS, DUAL, CROSS, Costs { mismatch: 6, gaps: &[(9, 1), (0, 4)] }] {
        let mut a = costs.aligner();
        for round in 0..6 {
            if round == 3 {
                let mut t = vec![0; 32_767];
                t[200] = 1;
                let k = costs.mismatch.min(2 * costs.gap(1));
                assert_eq!(a.score(&vec![0; t.len()], &t, Mode::Global), Ok(k));
            }
            let q: Vec<_> = (0..40).map(|_| byte()).collect();
            let mut t: Vec<_> = (0..312).map(|_| byte()).collect();
            for j in [3, 132, 268] {
                t[j..j + 40].copy_from_slice(&q);
                for _ in 0..=byte() % 3 { t[j + byte() as usize % 40] ^= 255; }
            }
            if round % 2 == 0 { t.drain(147..149); }
            check(&mut a, &q, &t, Mode::Infix, costs);
        }
    }
}

#[test]
fn narrow_meetings_and_last_byte_cross_the_coordinate_limit() {
    // After the two unequal islands, opposite reaches can sum to almost
    // twice the target length. The meeting test must not wrap that sum.
    for costs in [WGS, DUAL] {
        let mut reused = costs.aligner();
        for n in [32_766, 32_767, 32_768, 32_766] {
            let q = vec![b'A'; n];
            let mut t = q.clone();
            t[..32].fill(0);
            t[n-32..].fill(255);
            // Two target-only runs and one contiguous opposing gap
            // compete with substituting both islands.
            let k = (64 * costs.mismatch).min(2 * costs.gap(32) + costs.gap(64));
            let mut fresh = costs.aligner();
            let path = fresh.align(&q, &t, Mode::Global).unwrap();
            assert_eq!(path.score, k);
            let summary = replay(&q, &t, Mode::Global, costs, &path);
            assert_eq!(reused.score(&q, &t, Mode::Global), Ok(k));
            assert_eq!(reused.score_at_most(&q, &t, Mode::Global, k - 1), Ok(None));
            assert_eq!(reused.summary_at_most(&q, &t, Mode::Global, k), Ok(Some(summary)));
            assert_eq!(reused.align_at_most(&q, &t, Mode::Global, k + 1), Ok(Some(path)));
            t[..n-1].fill(b'A');
            let hit = fresh.locate_at_most(&q, &t, Mode::Suffix, costs.mismatch).unwrap().unwrap();
            assert_eq!((hit.score, hit.target), (costs.mismatch, 0..n));
        }
    }
}

#[test]
fn a_clipped_location_trial_may_miss_or_choose_a_later_tied_end() {
    // Substituting the tail fits the trial band. Leaving the target tail
    // free instead reaches an earlier end, tied for unit costs and cheaper
    // for two-piece gaps. All-incompatible inputs exhaust the trial budget.
    let q = [&[b'A'; 196][..], &[0; 16]].concat();
    let t = [&[b'A'; 196][..], &[1; 16]].concat();
    for costs in [UNIT, DUAL] {
        let mut a = costs.aligner();
        check(&mut a, &q, &t, Mode::Infix, costs);
        check(&mut a, &q, &[2; 212], Mode::Infix, costs);
    }
}

#[test]
fn a_pinned_replay_and_a_tight_direct_trace_keep_the_same_predecessors() {
    // High lags make the unbounded free-end history exceed the split
    // budget. A tight search fits directly. Exercise either sign of the
    // winning diagonal, including a gap spanning several score holes.
    let q: Vec<u8> = (1..=150).collect();
    let mut t = [&[255; 12][..], &q[..70], &[0; 7], &q[70..], &[255; 11]].concat();
    t[12] = 254;
    let swapped = Mode::EndsFree {
        query_prefix: t.len(), query_suffix: t.len(), target_prefix: 0, target_suffix: 0,
    };
    for costs in [
        Costs { mismatch: 64, gaps: &[(1, 62)] },
        Costs { mismatch: 64, gaps: &[(1, 62), (6, 57)] },
    ] {
        let mut a = costs.aligner();
        check(&mut a, &q, &t, Mode::Infix, costs);
        check(&mut a, &t, &q, swapped, costs);
    }
}

#[test]
fn score_limit_is_independent_of_coordinate_width() {
    for mismatch in [10, 11] {
        let mut a = Aligner::new(mismatch, 0, 61).unwrap();
        let t = [255; 538];
        let k = 537 * 61 + mismatch;
        assert_eq!(a.score_at_most(&[0], &t, Mode::Global, k - 1), Ok(None));
        assert_eq!(a.locate(&[0], &t, Mode::Global).unwrap().score, k);
        let path = a.align(&[0], &t, Mode::Global).unwrap();
        assert_eq!(path.score, k);
        assert_eq!(path.runs.iter().filter(|r| r.op == Op::Delete).map(|r| r.len).sum::<usize>(), 537);
        assert_eq!(a.align_at_most(&[0], &t, Mode::Global, k), Ok(Some(path)));
    }
}
