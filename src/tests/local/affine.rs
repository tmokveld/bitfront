use super::oracle::{affine_score, replay_two_piece, single_piece};
use crate::{AlignmentSteps, CigarFormat, MappedPosition, local::{AffineError, Aligner}};

fn aligner([reward, mismatch, open, extend]: [usize; 4]) -> Aligner {
    Aligner::new(reward, mismatch, open, extend).unwrap()
}

fn check(a: &mut Aligner, q: &[u8], t: &[u8], costs: [usize; 4], cutoffs: bool) {
    let expected = usize::try_from(affine_score::<false>(q, t, costs)).unwrap();
    assert_eq!(a.score(q, t), Ok(expected), "{costs:?} {q:?} vs {t:?}");
    let location = a.locate(q, t).unwrap();
    assert_eq!(location.score, expected);
    let selected = affine_score::<true>(&q[location.query.clone()], &t[location.target.clone()], costs);
    assert_eq!(selected, expected as i128, "{costs:?} {location:?}");
    let path = a.align(q, t).unwrap();
    assert_eq!(path.score, expected);
    if expected == 0 {
        assert_eq!((location.query, location.target), (0..0, 0..0));
        assert_eq!((&path.query, &path.target), (&(0..0), &(0..0)));
    }
    replay_two_piece(&q[path.query], &t[path.target], single_piece(costs), expected, path.runs.iter().map(|r| (r.op, r.len)));
    if cutoffs {
        for k in [expected.saturating_sub(1), expected, expected.saturating_add(1), usize::MAX] {
            let want = (expected >= k).then_some(expected);
            assert_eq!(a.score_at_least(q, t, k), Ok(want));
            let loc = a.locate_at_least(q, t, k).unwrap();
            assert_eq!(loc.as_ref().map(|h| h.score), want);
            if let Some(h) = loc {
                assert_eq!(affine_score::<true>(&q[h.query], &t[h.target], costs), expected as i128);
            }
            let hit = a.align_at_least(q, t, k).unwrap();
            assert_eq!(hit.as_ref().map(|h| h.score), want);
            if let Some(h) = hit {
                replay_two_piece(&q[h.query], &t[h.target], single_piece(costs), expected, h.runs.iter().map(|r| (r.op, r.len)));
            }
        }
    }
}

#[test]
fn exhaustive_binary_sequences_and_variable_rewards() {
    let words: Vec<Vec<_>> = (1u32..64).map(|bits| {
        (0..bits.ilog2()).map(|i| if bits & (1 << i) == 0 { 0 } else { 255 }).collect()
    }).collect();
    for costs in [[2, 6, 5, 3], [1, 2, 1, 1], [3, 1, 2, 1], [4, 9, 0, 1], [2, 1, 0, 2]] {
        let mut a = aligner(costs);
        for q in &words {
            for t in &words { check(&mut a, q, t, costs, q.len() <= 3 && t.len() <= 3); }
        }
    }
}

#[test]
fn random_affine_pairs_reuse_and_transposition() {
    let mut seed = 1940u64;
    let mut draw = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed as usize
    };
    for costs in [[2, 6, 5, 3], [2, 3, 5, 1], [5, 2, 0, 1], [1, 35, 4, 2], [6, 9, 3, 3], [13, 47, 1, 1]] {
        let mut a = aligner(costs);
        for n in 0..90 {
            let size = 1 + draw() % 103;
            let q: Vec<_> = (0..size).map(|_| (draw() % 4) as u8).collect();
            let mut t = if n % 3 == 0 {
                (0..draw() % 107).map(|_| (draw() % 4) as u8).collect()
            } else { q.clone() };
            for _ in 0..1 + draw() % 9 {
                let i = draw() % (t.len() + 1);
                match draw() % 3 {
                    0 if i < t.len() => { t.remove(i); }
                    1 if i < t.len() => t[i] = 254,
                    _ => t.insert(i, 255),
                }
            }
            check(&mut a, &q, &t, costs, n % 10 == 0);
            check(&mut a, &t, &q, costs, false);
        }
    }
}

#[test]
fn gap_opening_extension_clipping_and_mapping() {
    let costs = [2, 6, 5, 3];
    let mut a = aligner(costs);
    let q = b"xxABCDEFGHIJKLy";
    let t = b"zABCDEF!GHIJKLww";
    let hit = a.align_at_least(q, t, 16).unwrap().unwrap();
    assert_eq!((hit.score, &hit.query, &hit.target), (16, &(2..14), &(1..14)));
    assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "6=1D6=");
    assert_eq!(hit.target_to_query(7), Some(MappedPosition::Gap(8)));
    assert_eq!(hit.query_to_target(1), None);
    assert_eq!(hit.project_query_range(7..9), Some(6..9));
    assert_eq!(a.align_at_least(q, t, 17), Ok(None));
    let core: Vec<_> = (0..398).map(|i| (i * 37 % 241) as u8).collect();
    let q = [&[251; 8][..], &core, &[252; 17]].concat();
    let t = [&[249; 21][..], &core[..153], &[255; 69], &core[153..], &[253; 3]].concat();
    for costs in [costs, [3, 1, 3, 1], [500, 401, 512, 101]] {
        let mut a = aligner(costs);
        check(&mut a, &q, &t, costs, true);
        check(&mut a, &t, &q, costs, true);
    }
}

#[test]
fn sparse_edits_clipped_origins_and_late_divergence() {
    let core: Vec<_> = (0..512).map(|i| (i * 37 % 241) as u8).collect();
    let q = [&[250; 2][..], &core, &[251]].concat();
    let mut edited = core.clone();
    edited[184] = 252;
    edited.insert(367, 253);
    let t = [&[254; 3][..], &edited, &[255; 2]].concat();
    // Similar early progress, but the second pair needs many more edits.
    // A restart must not pin the result to the best prefix seen so far.
    for i in (241..507).step_by(9) { edited[i] = 249; }
    for costs in [[2, 6, 5, 3], [3, 1, 2, 1]] {
        let mut a = aligner(costs);
        check(&mut a, &q, &t, costs, true);
        check(&mut a, &q, &edited, costs, true);
        check(&mut a, &t, &q, costs, true);
    }
}

#[test]
fn clipped_middle_match_is_only_a_lower_bound() {
    let core: Vec<_> = (0..512).map(|i| (i % 241) as u8).collect();
    let q = [&[250; 14][..], &core, &[251; 14]].concat();
    for costs in [[2, 6, 5, 3], [3, 1, 2, 1]] {
        let mut a = aligner(costs);
        let mut t = [&[252; 14][..], &core, &[253; 14]].concat();
        // The matching run supplies the score but we still need its ranges.
        check(&mut a, &q, &t, costs, true);
        // A short decoy precedes the core. Aligning across the mismatch
        // inside the core beats both the decoy and the exact interior.
        t[0] = q[0];
        t[14 + 6] = 254;
        check(&mut a, &q, &t, costs, true);
    }
}

#[test]
fn off_diagonal_gap_crosses_stripes_and_the_byte_ceiling() {
    let costs = [2, 2, 6, 1];
    let mut a = aligner(costs);
    // Shared endpoints prevent trimming. Only the two separated blocks
    // away from the diagonal can produce the optimum, 254, 255 or 256.
    for gap in [36, 35, 34] {
        let mut q = [b'X'; 513];
        let mut t = [b'Y'; 521];
        q[0] = b'C';
        t[0] = b'C';
        q[512] = b'C';
        t[520] = b'C';
        q[31..105].fill(b'A');
        q[105 + gap..179 + gap].fill(b'G');
        t[260..334].fill(b'A');
        t[334..408].fill(b'G');
        let expected = 2 * 148 - 6 - gap;
        assert_eq!(affine_score::<false>(&q, &t, costs), expected as i128);
        assert_eq!(a.score(&q, &t), Ok(expected));
        assert_eq!(a.score_at_least(&t, &q, expected), Ok(Some(expected)));
        assert_eq!(a.score_at_least(&q, &t, expected + 1), Ok(None));
        assert_eq!(a.align(&q, &t).unwrap().score, expected);
    }
}

#[test]
fn dense_score_at_length_and_profile_limits() {
    let costs = [2, 6, 5, 3];
    let mut a = aligner(costs);
    // The planted run is outside the diagonal trial. Cross the striped
    // dispatch length, its eight-symbol profile limit and a partial lane.
    for (n, alphabet) in [(255, 8), (256, 8), (257, 9), (257, 4)] {
        let mut q: Vec<_> = (0..n).map(|i| (1 + i % (alphabet - 1)) as u8).collect();
        q[52..92].fill(0);
        let mut t = vec![42; n + 7];
        t[0] = q[0];
        t[n + 6] = q[n - 1];
        t[190..230].copy_from_slice(&q[52..92]);
        check(&mut a, &q, &t, costs, true);
        check(&mut a, &t, &q, costs, true);
    }
}

#[test]
fn dense_score_distinguishes_literal_padding_and_opposing_gaps() {
    // A partial last lane must not extend a run of literal 0xff bytes.
    let mut q = [b'X'; 289];
    let mut t = [b'Y'; 331];
    q[0] = 0;
    t[0] = 0;
    q[262..].fill(255);
    t[271..].fill(255);
    let costs = [2, 6, 5, 3];
    check(&mut aligner(costs), &q, &t, costs, true);

    // Deleting and inserting the middle is cheaper than mismatching.
    q[230..250].fill(b'A');
    t[239..259].fill(b'A');
    let costs = [2, 7, 0, 1];
    check(&mut aligner(costs), &q, &t, costs, true);
}

#[test]
fn reverse_trace_at_the_byte_score_ceiling() {
    // Too many cells for a direct forward trace. The optimum starts
    // after the long mismatch run and spans the second mismatch.
    let costs = [1, 1, 1, 1];
    let mut a = aligner(costs);
    for n in [254, 255, 256, 255] {
        let q: Vec<_> = (0..n).map(|i| (i % 251) as u8).collect();
        let mut t = q.clone();
        t[1..95].fill(252);
        t[197] = 251;
        check(&mut a, &q, &t, costs, true);
        check(&mut a, &t, &q, costs, true);
    }
}

#[test]
fn clipped_trace_across_score_widths_and_partial_strips() {
    let core: Vec<_> = (0..91).collect();
    let mut q = [&[250; 3][..], &core, &[251; 3]].concat();
    let mut t = [&[252; 4][..], &core[..32], &[253; 10], &core[32..], &[254; 3]].concat();
    t[78] = 255;
    // The extra clipped byte changes the score ceiling from 65,475 to
    // 66,150 without changing the optimum. Reuse storage in both orders.
    for costs in [[675, 289, 11, 13], [675, 1, 0, 91]] {
        let mut a = aligner(costs);
        check(&mut a, &q, &t, costs, true);
        q.push(251);
        check(&mut a, &t, &q, costs, true);
        q.pop();
        check(&mut a, &t, &q, costs, false);
    }
}

#[test]
fn reverse_recovery_handles_opposing_gaps_and_reused_strips() {
    // The longest path drifts far from the diagonal, then returns.
    // Reuse the aligner on a dense path with little drift between calls.
    let core: Vec<_> = (0..512).map(|i| (i * 37 % 241) as u8).collect();
    let q = [&core[..142], &[251; 83], &core[142..]].concat();
    let t = [&core[..362], &[252; 83], &core[362..]].concat();
    let mut noisy = core.clone();
    for i in (3..512).step_by(7) { noisy[i] = 255; }
    // Moderate drift across several strips, despite equal span lengths.
    // Both gap directions must survive a retry with a different row pitch.
    let x = [&core[..119], &[253; 27], &core[119..]].concat();
    let y = [&noisy[..373], &[254; 27], &noisy[373..]].concat();
    for costs in [[3, 11, 3, 1], [501, 301, 19, 112]] {
        let mut a = aligner(costs);
        check(&mut a, &q, &t, costs, true);
        check(&mut a, &x, &y, costs, true);
        check(&mut a, &core, &noisy, costs, false);
        check(&mut a, &y, &x, costs, false);
        check(&mut a, &t, &q, costs, true);
    }
}

#[test]
fn invalid_scoring_and_only_the_optimum_can_overflow() {
    for (r, b, e) in [(0, 1, 1), (1, 0, 1), (1, 1, 0)] {
        assert_eq!(Aligner::new(r, b, 0, e).unwrap_err(), AffineError::InvalidScoring);
    }
    let max = usize::MAX;
    let mut a = Aligner::new(max, 1, 1, 1).unwrap();
    assert_eq!(a.score(b"AB", b"XY"), Ok(0));
    assert_eq!(a.score(b"AB", b"AC"), Ok(max));
    assert_eq!(a.locate(b"AB", b"XAB"), Err(AffineError::ScoreOverflow));
    assert_eq!(a.align_at_least(b"xAB", b"ABx", max), Err(AffineError::ScoreOverflow));
    for costs in [[1, max, max, 1], [max / 12, max, 2, 1], [max / 12, 3, 5, max], [max / 8; 4]] {
        let mut a = aligner(costs);
        check(&mut a, b"_ABCDEFG!", b"ABCxDEFG", costs, true);
        check(&mut a, b"ABCxDEFG", b"_ABCDEFG!", costs, true);
    }
}
