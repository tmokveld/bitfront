use super::oracle::{replay_two_piece, two_piece_score};
use crate::{AlignmentSteps, CigarFormat, MappedPosition, affine::Gap};
use crate::local::{AffineAlignment, AffineError, AffineLocation, Aligner};
use std::ops::Range;

pub(crate) type Costs = [usize; 6];
const DUAL: Costs = [2, 6, 4, 2, 24, 1];

fn aligner([reward, mismatch, o1, e1, o2, e2]: Costs) -> Result<Aligner, AffineError> {
    Aligner::two_piece(reward, mismatch, Gap { open: o1, extend: e1 }, Gap { open: o2, extend: e2 })
}

fn check(a: &mut Aligner, q: &[u8], t: &[u8], costs: Costs, cutoffs: bool) -> AffineAlignment {
    let expected = usize::try_from(two_piece_score::<false>(q, t, costs)).unwrap();
    // Tied optima can select different spans for every operation and minimum.
    let spans = |score: usize, query: &Range<usize>, target: &Range<usize>| {
        assert_eq!(score, expected, "{costs:?} {query:?} vs {target:?}");
        if score == 0 { assert_eq!((query, target), (&(0..0), &(0..0))); }
        (&q[query.clone()], &t[target.clone()])
    };
    let locate = |h: AffineLocation| {
        let (x, y) = spans(h.score, &h.query, &h.target);
        assert_eq!(two_piece_score::<true>(x, y, costs), expected as i128, "{costs:?} {h:?}");
    };
    let replay = |h: &AffineAlignment| {
        let (x, y) = spans(h.score, &h.query, &h.target);
        replay_two_piece(x, y, costs, expected, h.runs.iter().map(|r| (r.op, r.len)));
    };
    assert_eq!(a.score(q, t), Ok(expected), "{costs:?}, {} x {}", q.len(), t.len());
    locate(a.locate(q, t).unwrap());
    let path = a.align(q, t).unwrap();
    replay(&path);
    if cutoffs {
        for k in expected.saturating_sub(1)..=expected.saturating_add(1) {
            assert_eq!(a.score_at_least(q, t, k), Ok((k <= expected).then_some(expected)));
            let location = a.locate_at_least(q, t, k).unwrap();
            let hit = a.align_at_least(q, t, k).unwrap();
            if k <= expected {
                locate(location.unwrap());
                replay(&hit.unwrap());
            } else {
                assert_eq!(location, None);
                assert_eq!(hit, None);
            }
        }
    }
    path
}

pub(crate) fn both(a: &mut Aligner, q: &[u8], t: &[u8], costs: Costs) {
    check(a, q, t, costs, true);
    check(a, t, q, costs, true);
}

#[test]
fn exhaustive_binary_pairs() {
    let words: Vec<Vec<_>> = (1u32..64).map(|bits| {
        (0..bits.ilog2()).map(|i| if bits & (1 << i) == 0 { 0 } else { 255 }).collect()
    }).collect();
    // A gap of length three can already require the long piece between two matches.
    for costs in [[9, 17, 0, 3, 4, 1], [9, 17, 4, 1, 0, 3], [3, 1, 1, 4, 6, 1]] {
        let mut a = aligner(costs).unwrap();
        for q in &words {
            for t in &words { check(&mut a, q, t, costs, q.len() <= 3 && t.len() <= 3); }
        }
    }
}

#[test]
fn random_scoring_bytes_and_related_or_unrelated_dna() {
    let mut seed = 9173u64;
    let mut draw = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed as usize
    };
    for n in 0..128 {
        let costs = [1 + draw() % 12, 1 + draw() % 40, draw() % 8, 2 + draw() % 7, draw() % 24, 1 + draw() % 4];
        let byte = |x: usize| if n % 4 < 2 { x as u8 } else { b"ACGT"[x % 4] };
        let q: Vec<_> = (0..draw() % 121).map(|_| byte(draw())).collect();
        let mut t = if n % 2 == 0 { q.clone() } else {
            (0..draw() % 113).map(|_| byte(draw())).collect()
        };
        for _ in 0..1 + draw() % 8 {
            let i = draw() % (t.len() + 1);
            match draw() % 3 {
                0 if i < t.len() => { t.drain(i..(i + 1 + draw() % 9).min(t.len())); }
                1 if i < t.len() => t[i] = byte(draw()),
                _ => { t.splice(i..i, (0..1 + draw() % 12).map(|_| byte(draw()))); }
            }
        }
        both(&mut aligner(costs).unwrap(), &q, &t, costs);
    }
}

#[test]
fn complete_gaps_choose_independently_and_cross_at_twenty() {
    let q = [&[b'A'; 64][..], &[b'C'; 64], &[b'G'; 64]].concat();
    let t = [&q[..64], b"T", &q[64..128], &[b'T'; 32], &q[128..]].concat();
    for costs in [DUAL, [2, 6, 24, 1, 4, 2]] {
        let mut a = aligner(costs).unwrap();
        for (x, y) in [(&q, &t), (&t, &q)] {
            assert_eq!(check(&mut a, x, y, costs, true).score, 322);
        }
        for (k, penalty) in [(19, 42), (20, 44), (21, 45)] {
            let t = [&q[..64], &[b'T'; 21][..k], &q[64..]].concat();
            for (x, y) in [(&q, &t), (&t, &q)] {
                assert_eq!(check(&mut a, x, y, costs, true).score, 384 - penalty);
            }
        }
    }
}

#[test]
fn adjacent_opposing_gaps_can_beat_mismatches() {
    let costs = [2, 99, 4, 2, 24, 1];
    let mut a = aligner(costs).unwrap();
    for (m, n, penalty) in [(1, 1, 12), (3, 37, 71), (39, 37, 124)] {
        let q = [&[b'A'; 64][..], &[b'X'; 39][..m], &[b'G'; 64]].concat();
        let t = [&[b'A'; 64][..], &[b'Y'; 37][..n], &[b'G'; 64]].concat();
        for (x, y) in [(&q, &t), (&t, &q)] {
            assert_eq!(check(&mut a, x, y, costs, true).score, 256 - penalty);
        }
    }
}

#[test]
fn equivalent_pieces_zero_opens_and_common_factors() {
    let q = b"_ABCDEF!GHIJKLMNOPQR_";
    let t = b"AB#DEFGHIJKL??????MNOPQR";
    for costs in [
        [4, 3, 1, 2, 1, 2], [4, 3, 5, 2, 1, 2], [4, 3, 1, 1, 2, 4],
        [4, 3, 0, 3, 0, 1], [4, 3, 0, 3, 7, 1], [4, 3, 2, 1, 0, 4],
        [12, 9, 3, 9, 21, 3], [12, 9, 3, 9, 22, 3],
    ] {
        both(&mut aligner(costs).unwrap(), q, t, costs);
    }
}

#[test]
fn clipped_mixed_path_cigar_and_original_coordinates() {
    let costs = [4, 3, 1, 3, 7, 1];
    let q = b"xxABCDEF!GHIJKLMNOPQRzz";
    let t = b"yAB#DEFGHIJKL??????MNOPQRww";
    let mut a = aligner(costs).unwrap();
    let hit = a.align_at_least(q, t, 48).unwrap().unwrap();
    assert_eq!((hit.score, &hit.query, &hit.target), (48, &(2..21), &(1..25)));
    replay_two_piece(&q[2..21], &t[1..25], costs, 48, hit.runs.iter().map(|r| (r.op, r.len)));
    assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "2=1X3=1I6=6D6=");
    assert_eq!(hit.cigar(CigarFormat::Standard).to_string(), "6M1I6M6D6M");
    assert_eq!(hit.query_to_target(1), None);
    assert_eq!(hit.query_to_target(4), Some(MappedPosition::Byte(3)));
    assert_eq!(hit.query_to_target(8), Some(MappedPosition::Gap(7)));
    assert_eq!(hit.target_to_query(18), Some(MappedPosition::Gap(15)));
    assert_eq!(hit.target_to_query(19), Some(MappedPosition::Byte(15)));
    assert_eq!(hit.target_to_query(25), None);
    assert_eq!(hit.project_query_range(14..16), Some(12..20));
    assert_eq!(hit.project_target_range(6..8), Some(7..10));
    assert_eq!(hit.project_target_range(13..19), Some(15..15));
    both(&mut a, q, t, costs);
}

#[test]
fn reuse_across_heavy_clipping_drift_imbalance_ties_and_empty_hits() {
    let core: Vec<_> = (0..336).map(|i| (i * 37 % 241) as u8).collect();
    let q = [&[250; 193][..], &core[..103], &[251; 72], &core[103..], &[252; 5]].concat();
    let mut t = [&[253; 9][..], &core[..239], &[254; 72], &core[239..], &[255; 187]].concat();
    let mut a = aligner(DUAL).unwrap();
    both(&mut a, &q, &t, DUAL);
    for i in (162..239).step_by(9) { t[i] = 249; }
    let mut long = vec![255; 32_768];
    long[32_751..32_760].copy_from_slice(b"ABCD!EFGH");
    for (x, y) in [
        (b"ABCDEFGH".as_slice(), long.as_slice()), (b"", b""), (b"", b"abc"), (b"X", b"yyyy"),
        (b"xxACGTyy", b"ACGT!ACGT"), (&b"CAG".repeat(60), &b"AGC".repeat(43)), (&q, &t),
    ] {
        both(&mut a, x, y, DUAL);
    }
}

#[test]
fn widening_does_not_pin_the_first_hit_or_clip_a_long_gap() {
    // The byte pass finds an earlier, weaker hit. A later match spans
    // a long insertion. Both contenders must survive a width change.
    let q = [vec![b'A'; 94], vec![b'C'; 106]].concat();
    let mut t = vec![b'A'; 1];
    t.extend([b'G'; 1600]);
    // Lead the trial to a weak seed so its bound doesn't bypass the byte pass.
    t[100..112].copy_from_slice(&q[100..112]);
    t.extend(&q[..130]);
    t.extend([b'T'; 800]);
    t.extend(&q[..94]);
    t.extend([b'G'; 41]);
    t.extend(&q[94..]);
    let mut a = aligner(DUAL).unwrap();
    both(&mut a, &q, &t, DUAL);
    assert_eq!(a.score(&q, &t), Ok(335));
    // The highest possible score of an alignment with this drift.
    t.drain(1601..2531);
    both(&mut a, &q, &t, DUAL);
    assert_eq!(a.score(&q, &t), Ok(335));
}

#[test]
fn byte_trace_with_odd_strip_pitch_and_literal_padding() {
    // 85 matches can score exactly 255. Cross both strip halves with a
    // short and a long gap, then reuse the workspace with wider scores
    // or symbols that would collide with either byte sentinel.
    let costs = [3, 5, 4, 2, 24, 1];
    let mut a = aligner(costs).unwrap();
    for n in [84, 85, 86, 85] {
        let mut q: Vec<u8> = (1..=n).collect();
        let exact = [&[n; 33][..], &q, &[1]].concat();
        both(&mut a, &q, &exact, costs);
        for (x, y) in [(251, 252), (254, 252), (251, 255)] {
            q[16] = x;
            let t = [&[n; 33][..], &q[..31], &[y; 2], &q[31..57], &[y; 22], &q[57..], &[1]].concat();
            both(&mut a, &q, &t, costs);
        }
    }
}

#[test]
fn an_open_gap_can_cross_the_byte_to_wide_boundary() {
    // The first strip that can score 192 ends five bytes into the
    // insertion. The cheaper plane at that point need not win at the end.
    let q: Vec<u8> = (0..190).collect();
    let mut a = aligner(DUAL).unwrap();
    for gap in [13, 36] {
        let mut t = vec![240; 407];
        t[0] = 189;
        // The central word also occurs in a weak diagonal decoy.
        t[95..107].copy_from_slice(&q[95..107]);
        t.extend(&q[..100]);
        t.extend(std::iter::repeat_n(241, gap));
        t.extend(&q[100..]);
        t.extend([240; 311]);
        t.push(0);
        both(&mut a, &q, &t, DUAL);
        assert_eq!(a.score(&q, &t), Ok(380 - (4 + 2 * gap).min(24 + gap)));
    }
}

#[test]
fn strip_pruning_and_reverse_widening_across_penalty_scales() {
    // Perturb several strips, preserving unrelated equal-length ends.
    // Thresholds move the first feasible column; the two opposing gaps
    // cause substantial drift even though the net length change is small.
    let mut seed = 9137u32;
    let mut draw = || {
        seed ^= seed << 13;
        seed ^= seed >> 17;
        seed ^= seed << 5;
        b"ACGT"[seed as usize % 4]
    };
    for costs in [DUAL, [3, 8, 0, 4, 7, 1], [277, 251, 31, 65, 720, 7]] {
        let mut a = aligner(costs).unwrap();
        for gap in [5, 18, 31, 47, 68] {
            let q: Vec<_> = (0..391).map(|_| draw()).collect();
            let mut t = q.clone();
            for i in (5..377).step_by(29) { t[i] = draw(); }
            t[13..37].fill_with(&mut draw);
            t.splice(277..277, (0..gap + 3).map(|_| draw()));
            t.drain(112..112 + gap);
            both(&mut a, &q, &t, costs);
        }
    }
}

#[test]
fn score_width_changes_in_both_directions() {
    let q = b"ABCDEFGHIJKLMNOPQR";
    let t = b"ABCDEFGH!!!!!!!!IJKLMNOPQR";
    // 17 divides each unsigned maximum. One more pair crosses the limit
    // even after paying for the eight-byte gap, without a long input.
    for max in [u8::MAX as usize, u16::MAX as usize, i32::MAX as usize, u32::MAX as usize] {
        if max == usize::MAX { continue; }
        let costs = [max / 17, 7, 0, 3, 6, 1];
        let mut a = aligner(costs).unwrap();
        for n in [17, 18, 16] { both(&mut a, &q[..n], &t[..n + 8], costs); }
    }
}

#[test]
fn wide_reuse_across_piece_counts_pitches_and_misses() {
    // Even eight columns exceed i32. A tight minimum on the shorter
    // hit rules out the long piece, but the longer hit needs both.
    let costs = [300_000_000, 7, 0, 3, 8, 1];
    let mut a = aligner(costs).unwrap();
    let q = b"ABCDEFGHIJKL";
    let t = b"ABC!DEFG?????HIJKL";
    both(&mut a, q, t, costs);
    both(&mut a, b"XXXXXXXXX", b"YYYYYYYYYY", costs);
    both(&mut a, b"ABCDEFGH", b"ABCDEF!GH", costs);
    both(&mut a, t, q, costs);
}

#[test]
fn very_large_penalties_and_representable_optima() {
    let max = usize::MAX;
    for costs in [
        [max / 10, max, 0, max / 14, max / 6, 1], [max / 10, max, max, 1, 4, 1],
        [3, max, 1, 1, 2, max], [1, max, max, max, max, max],
        // Reachable crossover, but the long piece cannot pay its opening.
        [1, 1, 0, max / 8, max / 2 + 1, 1],
    ] {
        both(&mut aligner(costs).unwrap(), b"ABCDEFGHI", b"ABCxDEF!!!!!GHI", costs);
    }
    // The reward sum exceeds usize, but subtracting the gap yields exactly MAX.
    let costs = [max / 2 + 1, max, 0, 1, max, max];
    both(&mut aligner(costs).unwrap(), b"AB", b"AxB", costs);
    let costs = [max / 2, max, 0, 3, 4, 1];
    both(&mut aligner(costs).unwrap(), b"AB", b"AB", costs);
}

#[test]
fn overflow_depends_only_on_the_optimum_even_after_normalization() {
    let max = usize::MAX;
    let unit = max / 4 + 1;
    for costs in [[max, 1, 0, 3, 4, 1], [unit, unit, 0, 2 * unit, 3 * unit, unit]] {
        let mut a = aligner(costs).unwrap();
        check(&mut a, b"AAAA", b"BBBB", costs, true);
        let (q, t) = (b"_ACGT", b"ACGT!");
        assert!(two_piece_score::<false>(q, t, costs) > max as i128);
        assert_eq!(a.score(q, t), Err(AffineError::ScoreOverflow));
        assert_eq!(a.locate(q, t), Err(AffineError::ScoreOverflow));
        assert_eq!(a.align(q, t), Err(AffineError::ScoreOverflow));
        assert_eq!(a.score_at_least(q, t, max), Err(AffineError::ScoreOverflow));
        assert_eq!(a.locate_at_least(q, t, max), Err(AffineError::ScoreOverflow));
        assert_eq!(a.align_at_least(q, t, max), Err(AffineError::ScoreOverflow));
        check(&mut a, b"ABCD", b"AXYZ", costs, true);
    }
}

#[test]
fn validate_both_extensions_before_discarding_pieces() {
    for costs in [
        [0, 1, 0, 3, 4, 1], [1, 0, 0, 3, 4, 1],
        [1, 1, usize::MAX, 0, 0, 1], [1, 1, 0, 1, usize::MAX, 0],
    ] {
        assert_eq!(aligner(costs).unwrap_err(), AffineError::InvalidScoring);
    }
}

#[test]
fn local_seed_windows_preserve_origins_and_floors() {
    let costs = [5, 7, 2, 2, 19, 1];
    let mut a = aligner(costs).unwrap();
    for m in [23, 24, 35, 36, 83] {
        let q: Vec<_> = (0..m).map(|i| (i * 37) as u8).collect();
        let mut near = q.clone();
        near[m / 2] ^= 255;
        let mut t = vec![q[0]; m * 4 + 3];
        for offset in [0, m + 1, 3 * m + 3] {
            t.fill(q[0]);
            t[offset..offset + m].copy_from_slice(&near);
            both(&mut a, &q, &t, costs);
            super::check(&q, &t, true);
            super::check(&t, &q, true);
        }
        // A stronger second placement far outside the first window must
        // still compete. Too many hits have the same fallback obligation.
        t[1..1 + m].copy_from_slice(&near);
        t[3 * m + 3..].copy_from_slice(&q);
        t[3 * m + 3 + m / 2] ^= 255;
        t[m / 3 + 1] ^= 255;
        both(&mut a, &q, &t, costs);
    }
    let mut q = [0; 84];
    q[35] = 255;
    let t = [0; 412];
    both(&mut a, &q, &t, costs);
    super::check(&q, &t, true);
}

#[test]
fn local_window_miss_below_trial_floor_restarts_full_search() {
    let costs = [5, 7, 2, 2, 19, 1];
    let mut a = aligner(costs).unwrap();
    let q: Vec<_> = (0..72).map(|i| i * 3).collect();
    let mut t = vec![0; 360];
    t[13..37].copy_from_slice(&q[..24]);
    for i in 0..q.len() { t[195 + i] = q[i] ^ u8::from(i % 11 == 0); }
    both(&mut a, &q, &t, costs);
    super::check(&q, &t, true);
    // Stale rows from the miss cannot affect the next affordable crop.
    t[195..267].copy_from_slice(&q);
    t.insert(229, 255);
    both(&mut a, &q, &t, costs);
    super::check(&t, &q, true);
}

#[test]
fn anchored_local_insertions_on_both_sides_of_the_crossover() {
    let costs = [3, 5, 4, 3, 18, 1];
    let mut a = aligner(costs).unwrap();
    let q: Vec<_> = (0..144).map(|i| (i * 37) as u8).collect();
    for n in [6, 7, 8] {
        let mut t = q.clone();
        t.splice(72..72, std::iter::repeat_n(255, n));
        both(&mut a, &q, &t, costs);
        // A matching decoy near the proposed break need not be the
        // anchor of a full-length optimum.
        t.copy_within(64..64 + n, 72);
        both(&mut a, &q, &t, costs);
        t.rotate_left(1);
        both(&mut a, &q, &t, costs);
    }
    let mut t = [0; 150];
    t[72..78].fill(255);
    both(&mut a, &[0; 144], &t, costs);
}

#[test]
fn isolated_local_substitutions_and_literal_shifts() {
    let q: Vec<_> = (0..180).map(|i| (i * 37) as u8).collect();
    let mut t = q.clone();
    for i in [0, 53, 124, 179] { t[i] ^= 255; }
    for x in [1, 4, 7, 8, 9] {
        let costs = [5, x, 2, 2, 19, 1];
        let mut a = aligner(costs).unwrap();
        both(&mut a, &q, &t, costs);
        let mut one = q.clone();
        one[93] ^= 255;
        both(&mut a, &q, &one, costs);
        one.copy_from_slice(&q);
        one.rotate_left(1);
        both(&mut a, &q, &one, costs);
        both(&mut a, b"aaaaabbbb", b"aaaabbbbb", costs);
    }
}

#[test]
fn nearly_literal_paths_check_the_unscaled_optimum() {
    let q = [1; 47];
    let mut t = q;
    t[20] = 255;
    for r in [usize::MAX / 46, usize::MAX / 46 + 1] {
        let costs = [r, 1, 10, 5, 5, 10];
        let mut a = aligner(costs).unwrap();
        if r == usize::MAX / 46 {
            both(&mut a, &q, &t, costs);
        } else {
            assert_eq!(a.score_at_least(&q, &t, usize::MAX), Err(AffineError::ScoreOverflow));
            assert_eq!(a.locate(&q, &t), Err(AffineError::ScoreOverflow));
            assert_eq!(a.align(&q, &t), Err(AffineError::ScoreOverflow));
        }
    }
}
