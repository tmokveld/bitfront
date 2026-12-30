use super::oracle::scalar;
use crate::{AlignmentSteps, CigarFormat, MappedPosition, Op, local};

mod affine;
pub(crate) mod oracle;
pub(crate) mod two_piece;
use oracle::smith_waterman;

pub(crate) fn check_spans(q: &[u8], t: &[u8], a: &std::ops::Range<usize>, b: &std::ops::Range<usize>, edits: usize, score: usize) {
    if score == 0 {
        assert_eq!((a, b), (&(0..0), &(0..0)));
    }
    let (x, y) = (&q[a.clone()], &t[b.clone()]);
    assert_eq!(scalar(x, y), edits);
    assert_eq!(x.len() + y.len(), score + 3 * edits);
}

fn replay(q: &[u8], t: &[u8], path: &local::Alignment, expected: usize) {
    assert_eq!(path.score, expected);
    check_spans(q, t, &path.query, &path.target, path.edits, expected);
    let (mut i, mut j) = (path.query.start, path.target.start);
    let (mut score, mut edits) = (0isize, 0);
    let mut previous = None;
    for run in &path.runs {
        assert_ne!(previous, Some(run.op));
        assert!(run.len > 0);
        previous = Some(run.op);
        let n = run.len as isize;
        match run.op {
            Op::Match | Op::Mismatch => {
                for k in 0..run.len {
                    assert_eq!(q[i + k] == t[j + k], run.op == Op::Match);
                }
                score += if run.op == Op::Match { 2 * n } else { -n };
            }
            Op::Insert | Op::Delete => score -= 2 * n,
        }
        if run.op != Op::Match { edits += run.len; }
        if run.op != Op::Delete { i += run.len; }
        if run.op != Op::Insert { j += run.len; }
    }
    assert_eq!((i, j), (path.query.end, path.target.end));
    assert_eq!((score, edits), (expected as isize, path.edits));
}

fn check(q: &[u8], t: &[u8], thresholds: bool) {
    let expected = smith_waterman(q, t);
    assert_eq!(local::score(q, t), Ok(expected), "{q:?} vs {t:?}");
    let hit = local::locate(q, t).unwrap();
    assert_eq!(hit.score, expected, "{q:?} vs {t:?}: {hit:?}");
    check_spans(q, t, &hit.query, &hit.target, hit.edits, expected);
    replay(q, t, &local::align(q, t).unwrap(), expected);
    if thresholds {
        for k in [0, expected.saturating_sub(1), expected, expected + 1, usize::MAX] {
            let qualifies = expected >= k;
            assert_eq!(local::score_at_least(q, t, k), Ok(qualifies.then_some(expected)));
            let hit = local::locate_at_least(q, t, k).unwrap();
            assert_eq!(hit.as_ref().map(|h| h.score), qualifies.then_some(expected));
            if let Some(h) = hit { check_spans(q, t, &h.query, &h.target, h.edits, expected); }
            let path = local::align_at_least(q, t, k).unwrap();
            assert_eq!(path.is_some(), qualifies);
            if let Some(path) = path { replay(q, t, &path, expected); }
        }
    }
}

#[test]
fn binary_through_seven() {
    let words: Vec<Vec<u8>> = (1u32..256).map(|x| {
        (0..x.ilog2()).map(|i| if x & (1 << i) == 0 { 0 } else { 255 }).collect()
    }).collect();
    for q in &words {
        for t in &words { check(q, t, q.len() <= 4 && t.len() <= 4); }
    }
}

#[test]
fn random_bytes_and_related_sequences() {
    let mut seed = 1729u64;
    let mut draw = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed as usize
    };
    for k in 0..10_000 {
        let mask = if k % 3 == 0 { 255 } else { 3 };
        let q: Vec<_> = (0..draw() % 70).map(|_| (draw() & mask) as u8).collect();
        let mut t = if k % 2 == 0 { q.clone() } else {
            (0..draw() % 70).map(|_| (draw() & mask) as u8).collect()
        };
        for _ in 0..draw() % 14 {
            let i = draw() % (t.len() + 1);
            match draw() % 3 {
                0 if i < t.len() => { t.remove(i); }
                1 if i < t.len() => t[i] = (draw() & mask) as u8,
                _ => t.insert(i, (draw() & mask) as u8),
            }
        }
        check(&q, &t, k % 17 == 0);
    }
}

#[test]
fn free_ends_ties_and_word_boundaries() {
    for (a, b) in [
        (b"".as_slice(), b"abc".as_slice()), (b"", b""), (b"A", b"TTTTT"),
        (b"ACGT", b"ACGTGGGG"), (b"xACGTy", b"zATGTw"), (b"XABCD", b"XzzzzABCD"),
        (b"a", b"A"), (b"AC", b"AT"), (b"AABB", b"BBAA"), (b"ACGTTGAC", b"ACGTGAC"),
        (&[0, 255, 0], &[255, 0, 255, 0, 0]), (&b"CAG".repeat(60), &b"AGC".repeat(43)),
        (&b"AC".repeat(32), &[b"T".repeat(100), b"AC".repeat(32), b"G".repeat(101)].concat()),
    ] {
        check(a, b, true);
        check(b, a, true);
        let reverse = |s: &[u8]| s.iter().rev().copied().collect::<Vec<_>>();
        check(&reverse(a), &reverse(b), true);
    }
}

#[test]
fn fixed_worker_reuses_wide_rows_across_clips_misses_and_global_recovery() {
    // Every internal C costs an edit. Clipping through one costs more
    // than the three penalty units saved, even at the two outermost Cs.
    let q = vec![b'A'; 10_000];
    let mut t = q.clone();
    for c in t[50..].iter_mut().step_by(100) { *c = b'C'; }
    let mut worker = local::FixedAligner::reusable();
    for (x, y) in [(&q, &t), (&t, &q), (&q, &t)] {
        let best = 2 * x.len() - 300;
        assert_eq!(worker.score_at_least(x, y, best), Ok(Some(best)));
        let hit = worker.locate_at_least(x, y, best).unwrap().unwrap();
        assert_eq!((hit.score, hit.edits), (best, 100));
        assert_eq!((hit.query, hit.target), (0..x.len(), 0..y.len()));
        let path = worker.align_at_least(x, y, best).unwrap().unwrap();
        assert_eq!((path.score, path.edits), (best, 100));
        assert_eq!(worker.align_at_least(x, y, best + 1), Ok(None));
        assert_eq!(worker.score_at_least(b"AC", b"GT", 1), Ok(None));
        let small = worker.align_at_least(b"xACGTy", b"zATGTw", 5).unwrap().unwrap();
        replay(b"xACGTy", b"zATGTw", &small, 5);
        // Results must outlive the reused rows and traceback history.
        let mut offset = 0;
        for step in path.steps() {
            assert_eq!(step.query.start, offset);
            assert_eq!(step.query, step.target);
            for i in step.query {
                assert_eq!(step.op, if x[i] == y[i] { Op::Match } else { Op::Mismatch });
                offset += 1;
            }
        }
        assert_eq!(offset, x.len());
    }
}

#[test]
fn clipping_can_beat_a_single_internal_edit() {
    // Two runs with a displaced boundary differ in one byte, but
    // clipping opposite ends beats the full-length substitution.
    let q = [[b'A'; 64], [b'B'; 64]].concat();
    let mut t = q.clone();
    t[64] = b'A';
    for (a, b) in [(&q, &t), (&t, &q)] {
        check(a, b, true);
        assert_eq!(local::locate(a, b).unwrap().edits, 0);
    }
    // An apparent insertion inside a repeated prefix is a free flank.
    t.push(b'B');
    check(&q, &t, true);
    check(&t, &q, true);
    assert_eq!(local::score(&q, &t), Ok(256));
}

#[test]
fn original_coordinates_exclude_both_pairs_of_clips() {
    let (q, t) = (b"xxABCDEFy", b"zABC!DEFww");
    let path = local::align_at_least(q, t, 10).unwrap().unwrap();
    assert_eq!((&path.query, &path.target, path.edits), (&(2..8), &(1..8), 1));
    assert_eq!(path.cigar(CigarFormat::Extended).to_string(), "3=1D3=");
    assert_eq!(path.cigar(CigarFormat::Standard).to_string(), "3M1D3M");
    assert_eq!(path.query_to_target(1), None);
    assert_eq!(path.query_to_target(2), Some(MappedPosition::Byte(1)));
    assert_eq!(path.target_to_query(4), Some(MappedPosition::Gap(5)));
    assert_eq!(path.target_to_query(8), None);
    assert_eq!(path.project_query_range(4..6), Some(3..6));
    assert_eq!(path.project_target_range(4..5), Some(5..5));
    assert_eq!(local::align_at_least(q, t, 11), Ok(None));
    let path = local::align(b"xACGTy", b"zATGTw").unwrap();
    assert_eq!((path.score, path.edits), (5, 1));
    assert_eq!(path.cigar(CigarFormat::Extended).to_string(), "1=1X2=");
    assert_eq!(path.cigar(CigarFormat::Standard).to_string(), "4M");
}

#[test]
fn unequal_lengths_and_late_inexact_hit_in_either_order() {
    let mut long = vec![255; 100_000];
    for (q, t) in [(b"A".as_slice(), long.as_slice()), (&long, b"A")] {
        assert_eq!(local::score(q, t), Ok(0));
        assert_eq!(local::locate_at_least(q, t, 1), Ok(None));
    }
    long[99_989..99_997].copy_from_slice(b"ABCD!FGH");
    for (q, t) in [(b"ABCDEFGH".as_slice(), long.as_slice()), (&long, b"ABCDEFGH")] {
        let hit = local::locate_at_least(q, t, 13).unwrap().unwrap();
        assert_eq!((hit.score, hit.edits), (13, 1));
        assert_eq!(hit.query.start + hit.target.start, 99_989);
        assert_eq!(local::score_at_least(q, t, 14), Ok(None));
    }
}

#[test]
fn a_distant_copy_with_fewer_seeds_can_win() {
    let q: Vec<_> = (0..150).map(|i| (i * 37 % 251) as u8).collect();
    // Four bytes between two seeds lose 8, two mismatches only 6.
    let mut whole = q.clone();
    whole.splice(24..24, [253; 4]);
    let mut broken = q.clone();
    for i in [30, 54] { broken[i] = 254; }
    for [first, second] in [[&whole, &broken], [&broken, &whole]] {
        let mut t = vec![255; 1800];
        t[150..150 + first.len()].copy_from_slice(first);
        t[1500..1500 + second.len()].copy_from_slice(second);
        assert_eq!(local::score(&q, &t), Ok(294));
        check(&q, &t, true);
        check(&t, &q, true);
    }
}

#[test]
fn exact_and_almost_exact_offset_trials() {
    // Cover a cropped seed window and a trial spanning the full input.
    // All flank symbols occur in the core, so trimming cannot expose it.
    for (n, pad) in [(160, 48), (288, 30)] {
        let q: Vec<_> = (0..n).map(|i| (i % 241) as u8).collect();
        let mut t = [&q[7..7 + pad], &q, &q[23..23 + pad]].concat();
        for (a, b) in [(&q, &t), (&t, &q)] { check(a, b, true); }
        t[pad + n / 3] = 255;
        for (a, b) in [(&q, &t), (&t, &q)] { check(a, b, true); }
    }
}

#[test]
fn a_better_alignment_can_lie_outside_the_first_band() {
    // A strong diagonal decoy and a longer, off-diagonal match. Both
    // ends of the optimum are internal and one edit crosses a strip.
    let core: Vec<_> = (0..180).map(|i| (i * 37 % 181) as u8).collect();
    let q = [&[249; 102][..], &core, &[250; 29]].concat();
    let mut t = [&[251; 5][..], &core, &[252; 126]].concat();
    t[63] = 255;
    t[217..295].copy_from_slice(&q[217..295]);
    for (a, b) in [(&q, &t), (&t, &q)] {
        check(a, b, true);
        let hit = local::locate(a, b).unwrap();
        assert_eq!((hit.score, hit.edits), (357, 1));
    }
}

#[test]
fn a_later_hit_can_reopen_pruned_columns() {
    // After the first hit, unrelated rows make the rightmost columns
    // uncompetitive. The next hit must reach them with its own scores.
    let q: Vec<u8> = (0..232).collect();
    for omitted in [15, 68] {
        let mut t = q[..178].to_vec();
        t.extend([240; 301]);
        t.extend(&q[..110]);
        t.extend(&q[110 + omitted..]);
        t.extend([241; 375]);
        t.push(0);
        for (a, b) in [(&q, &t), (&t, &q)] { check(a, b, true); }
    }
}

#[test]
fn asymmetric_clips_and_many_interior_edits() {
    let core: Vec<_> = (0..512).map(|i| (i * 37 % 251) as u8).collect();
    let mut edited = core.clone();
    for i in (5..500).step_by(9) { edited[i] = 255; }
    edited.drain(200..210);
    edited.splice(360..360, [254; 14]);
    let q = [&[252; 79][..], &core, &[252; 4]].concat();
    let t = [&[253; 3][..], &edited, &[253; 67]].concat();
    check(&q, &t, true);
    check(&t, &q, true);
}
