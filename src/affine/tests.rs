use super::{Aligner, Alignment, Error, Gap, Location, Mode, Summary};
use crate::{AlignmentSteps, CigarFormat, Op, Step};
use std::{cmp::Reverse, ops::Range};

mod regions;
mod specialization;

fn random_byte(mut state: u32) -> impl FnMut() -> u8 {
    move || {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state as u8
    }
}

#[derive(Clone, Copy, Debug)]
struct Costs {
    mismatch: usize,
    gaps: &'static [(usize, usize)],
}

impl Costs {
    fn aligner(self) -> Aligner {
        match *self.gaps {
            [(open, extend)] => Aligner::new(self.mismatch, open, extend),
            [(o, e), (p, f)] => Aligner::two_piece(
                self.mismatch, Gap { open: o, extend: e }, Gap { open: p, extend: f },
            ),
            _ => unreachable!(),
        }.unwrap()
    }

    fn gap(self, len: usize) -> usize {
        self.gaps.iter().map(|&(open, extend)| open + len * extend).min().unwrap()
    }
}

const WGS: Costs = Costs { mismatch: 2, gaps: &[(5, 1)] };
const UNIT: Costs = Costs { mismatch: 1, gaps: &[(0, 1)] };
const DUAL: Costs = Costs { mismatch: 4, gaps: &[(6, 2), (24, 1)] };
const CROSS: Costs = Costs { mismatch: 8, gaps: &[(0, 3), (3, 1)] };

fn allowances(mode: Mode, m: usize) -> [usize; 4] {
    match mode {
        Mode::Global => [0; 4],
        Mode::Prefix => [0, 0, 0, m],
        Mode::Suffix => [0, 0, m, 0],
        Mode::Infix => [0, 0, m, m],
        Mode::EndsFree { query_prefix, query_suffix, target_prefix, target_suffix } => {
            [query_prefix, query_suffix, target_prefix, target_suffix]
        }
    }
}

// Scalar DP over complete gaps of every possible length, independent of
// wavefronts, gap states, and traceback. Carry the preferred starting pair
// forward in each cell. Rank ends before starts when selecting the winner.
fn optimum(q: &[u8], t: &[u8], mode: Mode, costs: Costs) -> Location {
    let (n, m) = (q.len(), t.len());
    let [qp, qs, tp, ts] = allowances(mode, m);
    let idx = |i: usize, j: usize| i * (m + 1) + j;
    let gaps: Vec<_> = (0..=n.max(m)).map(|len| costs.gap(len)).collect();
    let mut dp = vec![(usize::MAX, Reverse(0), 0); (n + 1) * (m + 1)];
    let mut best = (usize::MAX, 0, Reverse(0), Reverse(0), 0);
    for i in 0..=n {
        for j in 0..=m {
            let from = |i, j, penalty| {
                let (cost, start_t, start_q) = dp[idx(i, j)];
                (cost + penalty, start_t, start_q)
            };
            let mut cell = if (i == 0 && j <= tp) || (j == 0 && i <= qp) {
                (0, Reverse(j), i)
            } else if i != 0 && j != 0 {
                from(i - 1, j - 1, usize::from(q[i - 1] != t[j - 1]) * costs.mismatch)
            } else {
                (usize::MAX, Reverse(0), 0)
            };
            for h in 0..i {
                cell = cell.min(from(h, j, gaps[i - h]));
            }
            for h in 0..j {
                cell = cell.min(from(i, h, gaps[j - h]));
            }
            dp[idx(i, j)] = cell;
            if (i == n && j >= m - ts) || (j == m && i >= n - qs) {
                best = best.min((cell.0, j, Reverse(i), cell.1, cell.2));
            }
        }
    }
    let (score, end_t, Reverse(end_q), Reverse(start_t), start_q) = best;
    Location { score, query: start_q..end_q, target: start_t..end_t }
}

fn legal(n: usize, m: usize, mode: Mode, a: &Range<usize>, b: &Range<usize>) {
    let [qp, qs, tp, ts] = allowances(mode, m);
    assert!(a.start <= a.end && a.end <= n && b.start <= b.end && b.end <= m);
    assert!(a.start == 0 || b.start == 0);
    assert!(a.start <= qp && b.start <= tp);
    assert!(a.end == n || b.end == m);
    assert!(n - a.end <= qs && m - b.end <= ts);
}

fn replay(q: &[u8], t: &[u8], mode: Mode, costs: Costs, path: &Alignment) -> Summary {
    let (a, b) = (&path.query, &path.target);
    legal(q.len(), t.len(), mode, a, b);
    let (mut q, mut t) = (&q[a.clone()], &t[b.clone()]);
    let (mut score, mut matches) = (0, 0);
    let mut previous = None;
    let mut steps = path.steps();
    for run in &path.runs {
        let (i, j) = (a.end - q.len(), b.end - t.len());
        assert!(run.len > 0);
        assert_ne!(previous, Some(run.op));
        previous = Some(run.op);
        match run.op {
            Op::Match => {
                assert_eq!(q[..run.len], t[..run.len]);
                matches += run.len;
            }
            Op::Mismatch => {
                assert!(q[..run.len].iter().zip(&t[..run.len]).all(|(x, y)| x != y));
                score += costs.mismatch * run.len;
            }
            Op::Insert | Op::Delete => score += costs.gap(run.len),
        }
        if run.op != Op::Delete { q = &q[run.len..]; }
        if run.op != Op::Insert { t = &t[run.len..]; }
        assert_eq!(steps.next(), Some(Step {
            op: run.op, query: i..a.end - q.len(), target: j..b.end - t.len(),
        }));
    }
    assert_eq!(steps.next(), None);
    assert_eq!((q.len(), t.len()), (0, 0));
    assert_eq!(score, path.score);
    Summary { score, query: a.clone(), target: b.clone(), matches }
}

fn check(aligner: &mut Aligner, q: &[u8], t: &[u8], mode: Mode, costs: Costs) {
    let expected = optimum(q, t, mode, costs);
    let (k, end_q, end_t) = (expected.score, expected.query.end, expected.target.end);
    assert_eq!(aligner.score(q, t, mode), Ok(k), "{q:?} {t:?} {mode:?} {costs:?}");
    let hit = aligner.locate(q, t, mode).unwrap();
    assert_eq!(hit, expected, "{q:?} {t:?} {mode:?} {costs:?}");
    legal(q.len(), t.len(), mode, &hit.query, &hit.target);
    if mode != Mode::Global {
        let global = optimum(&q[hit.query.clone()], &t[hit.target.clone()], Mode::Global, costs);
        assert_eq!(global.score, hit.score);
    }
    if k > 0 {
        assert_eq!(aligner.locate_at_most(q, t, mode, k - 1), Ok(None));
        assert_eq!(aligner.align_at_most(q, t, mode, k - 1), Ok(None));
        assert_eq!(aligner.summary_at_most(q, t, mode, k - 1), Ok(None));
        assert_eq!(aligner.score_at_most(q, t, mode, k - 1), Ok(None));
    }
    let path = aligner.align(q, t, mode).unwrap();
    assert_eq!((path.score, path.query.end, path.target.end), (k, end_q, end_t), "{q:?} {t:?} {mode:?} {costs:?}");
    let summary = replay(q, t, mode, costs, &path);
    assert_eq!(aligner.summary(q, t, mode).unwrap(), summary);
    assert_eq!(aligner.score_at_most(q, t, mode, k), Ok(Some(k)));
    assert_eq!(aligner.summary_at_most(q, t, mode, k), Ok(Some(summary)));
    assert_eq!(aligner.align_at_most(q, t, mode, k), Ok(Some(path)));
    for cutoff in [k, k + 1] {
        assert_eq!(aligner.locate_at_most(q, t, mode, cutoff).unwrap().as_ref(), Some(&hit));
    }
}

#[test]
fn all_four_allowances_on_small_binary_inputs() {
    let words: &[&[u8]] = &[b"", b"a", b"b", b"aa", b"ab", b"ba", b"bb"];
    for costs in [WGS, UNIT, CROSS, DUAL] {
        let mut a = costs.aligner();
        for &q in words {
            for &t in words {
                for mode in [Mode::Global, Mode::Prefix, Mode::Suffix, Mode::Infix] {
                    check(&mut a, q, t, mode, costs);
                }
                for query_prefix in 0..=q.len() {
                    for query_suffix in 0..=q.len() {
                        for target_prefix in 0..=t.len() {
                            for target_suffix in 0..=t.len() {
                                let mode = Mode::EndsFree { query_prefix, query_suffix, target_prefix, target_suffix };
                                check(&mut a, q, t, mode, costs);
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn reuse_across_misses_different_widths_and_sparse_scores() {
    let mut state = 317u64;
    let mut sample = |n| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize % n
    };
    for costs in [
        WGS, UNIT, DUAL, CROSS,
        Costs { mismatch: 7, gaps: &[(2, 3)] },
        Costs { mismatch: 15, gaps: &[(11, 2), (1, 5)] },
        Costs { mismatch: 9, gaps: &[(0, 2), (0, 2)] },
        Costs { mismatch: 64, gaps: &[(0, 7), (8, 3)] },
        Costs { mismatch: 5, gaps: &[(61, 2), (1, 5)] },
        Costs { mismatch: 65, gaps: &[(2, 4)] },
        Costs { mismatch: 68, gaps: &[(102, 34), (408, 17)] },
    ] {
        let mut a = costs.aligner();
        for i in 0..102 {
            let (n, m) = if i < 96 { (sample(15), sample(18)) } else { (32 + sample(33), 32 + sample(49)) };
            let alphabet = [0, 255, b'!', b'?'];
            let size = 2 + i % 3;
            let q: Vec<_> = (0..n).map(|_| alphabet[sample(size)]).collect();
            let t: Vec<_> = (0..m).map(|_| alphabet[sample(size)]).collect();
            let mode = match i % 6 {
                0 => Mode::Global,
                1 => Mode::Prefix,
                2 => Mode::Suffix,
                3 => Mode::Infix,
                _ => Mode::EndsFree {
                    query_prefix: sample(n + 1), query_suffix: sample(n + 1),
                    target_prefix: sample(m + 1), target_suffix: sample(m + 1),
                },
            };
            check(&mut a, &q, &t, mode, costs);
        }
    }
}

#[test]
fn location_ranks_endpoints_before_starts_and_not_by_traceback_edits() {
    for costs in [UNIT, Costs { mismatch: 97, gaps: &[(0, 97), (100, 96)] }] {
        let mut a = costs.aligner();
        // "xb" (substitution) and "b" (query-only a) end together.
        // Traceback takes the substitution; locate takes the later start.
        for (mode, t) in [(Mode::Suffix, b"xb".as_slice()), (Mode::Infix, b"xb__xb")] {
            let expected = Location { score: costs.mismatch, query: 0..2, target: 1..2 };
            assert_eq!(a.locate(b"ab", t, mode).unwrap(), expected);
            assert_eq!(a.align(b"ab", t, mode).unwrap().target, 0..2);
            check(&mut a, b"ab", t, mode, costs);
        }
        let free = Mode::EndsFree { query_prefix: 1, query_suffix: 0, target_prefix: 0, target_suffix: 0 };
        assert_eq!(a.locate(b"xb", b"ab", free).unwrap().query, 0..2);
        check(&mut a, b"xb", b"ab", free, costs);
    }
}

#[test]
fn global_score_splits_an_open_gap_only_once() {
    // Mismatches at opposite ends prevent the one-gap shortcut. An odd
    // length forces the two halves of the gap to have different costs.
    // Include both short flanks and enough context for the script estimate.
    for (flank, len) in [(31, 97), (31, 98), (63, 97), (63, 98)] {
        let q = vec![b'A'; 2 * flank + 2];
        let side = &q[..flank];
        let t = [b"X".as_slice(), side, &vec![0; len], side, b"Y"].concat();
        for (x, open, extend) in [(2, 5, 1), (4, 7, 3)] {
            let mut a = Aligner::new(x, open, extend).unwrap();
            let k = 2 * x + open + len * extend;
            for (q, t) in [(q.as_slice(), t.as_slice()), (t.as_slice(), q.as_slice())] {
                assert_eq!(a.score(q, t, Mode::Global), Ok(k));
                assert_eq!(a.score_at_most(q, t, Mode::Global, k - 1), Ok(None));
                assert_eq!(a.score_at_most(q, t, Mode::Global, k), Ok(Some(k)));
                assert_eq!(a.locate(q, t, Mode::Global).unwrap(),
                           Location { score: k, query: 0..q.len(), target: 0..t.len() });
                assert_eq!(a.align(q, t, Mode::Global).unwrap().score, k);
            }
        }
    }
}

#[test]
fn two_piece_meetings_price_the_whole_gap_at_the_crossover() {
    // Nine isolated substitutions on each side put the midpoint in the
    // gap and keep even the tight cutoffs above the rolling threshold.
    // At 19..35 bytes neither half alone would use the long-gap penalty.
    let q = [b'A'; 96];
    let mut side = [b'A'; 48];
    for i in 0..9 { side[5 * i] = b'X'; }
    let mut tail = side;
    tail.reverse();
    for costs in [DUAL, Costs { mismatch: 4, gaps: &[(24, 1), (6, 2)] }] {
        let mut a = costs.aligner();
        for len in [17, 18, 19, 35, 34] {
            let t = [side.as_slice(), &vec![0; len], &tail].concat();
            let k = 18 * costs.mismatch + costs.gap(len);
            for (q, t) in [(&q[..], &t[..]), (&t[..], &q[..])] {
                assert_eq!(a.score(q, t, Mode::Global), Ok(k));
                assert_eq!(a.score_at_most(q, t, Mode::Global, k - 1), Ok(None));
                assert_eq!(a.score_at_most(q, t, Mode::Global, k), Ok(Some(k)));
                assert_eq!(a.locate_at_most(q, t, Mode::Global, k), Ok(Some(Location {
                    score: k, query: 0..q.len(), target: 0..t.len(),
                })));
            }
        }
    }
}

#[test]
fn global_meetings_match_complete_gap_dp_across_score_lags() {
    // Include holes between reachable scores, an expensive substitution,
    // and competing opposite gaps. Reuse the same buffers for short paths
    // and long bounded searches, including narrow, off-centre bands.
    let mut state = 37u64;
    let mut bytes = |n| (0..n).map(|_| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        [0, b'A', b'B', 255][(state >> 62) as usize]
    }).collect::<Vec<_>>();
    for costs in [
        WGS, DUAL, CROSS,
        Costs { mismatch: 4, gaps: &[(6, 2)] },
        Costs { mismatch: 8, gaps: &[(14, 2), (0, 6)] },
        Costs { mismatch: 11, gaps: &[(2, 3)] },
        Costs { mismatch: 5, gaps: &[(0, 3)] },
        Costs { mismatch: 3, gaps: &[(12, 5)] },
        // Substitutions more expensive than two short opposing gaps.
        Costs { mismatch: 61, gaps: &[(7, 19)] },
    ] {
        let mut a = costs.aligner();
        for (n, m) in [(57, 61), (8, 5), (73, 19), (63, 63), (13, 80), (51, 58)] {
            let (q, t) = (bytes(n), bytes(m));
            check(&mut a, &q, &t, Mode::Global, costs);
            check(&mut a, &t, &q, Mode::Global, costs);
        }
    }
}

#[test]
fn traceback_splices_one_gap_even_when_the_fronts_overlap_inside_a_repeat() {
    // The two incompatible end bytes rule out the one-gap shortcut. In
    // the repeat the fronts can pass each other by the whole matching run.
    let costs = Costs { mismatch: 9, gaps: &[(10, 6)] };
    let mut a = costs.aligner();
    let short = [b"X".as_slice(), &[b'A'; 64], b"Y"].concat();
    for len in [1201, 1202] {
        for fill in [0, b'A'] {
            let long = [b"B".as_slice(), &[b'A'; 32], &vec![fill; len], &[b'A'; 32], b"C"].concat();
            let k = 2 * costs.mismatch + costs.gap(len);
            for (q, t, gap) in [(&short, &long, Op::Delete), (&long, &short, Op::Insert)] {
                let path = a.align(q, t, Mode::Global).unwrap();
                assert_eq!(path.score, k);
                let summary = replay(q, t, Mode::Global, costs, &path);
                assert_eq!(summary.matches, 64);
                assert!(path.runs.iter().any(|r| r.op == gap && r.len == len));
                assert_eq!(a.align_at_most(q, t, Mode::Global, k - 1), Ok(None));
                assert_eq!(a.summary_at_most(q, t, Mode::Global, k), Ok(Some(summary)));
                assert_eq!(a.align_at_most(q, t, Mode::Global, k + 1), Ok(Some(path)));
            }
        }
    }
}

#[test]
fn equal_lengths_can_still_require_a_split_inside_a_gap() {
    // Two query-only flanks balance the long target-only middle. The A
    // and C runs force its two boundaries, even without any net drift.
    let costs = Costs { mismatch: 61, gaps: &[(5, 20)] };
    let mut a = costs.aligner();
    let q = [[0; 128].as_slice(), &[b'A'; 32], &[b'C'; 32], &[1; 128]].concat();
    let t = [[b'A'; 32].as_slice(), &[2; 256], &[b'C'; 32]].concat();
    let k = 2 * costs.gap(128) + costs.gap(256);
    for (q, t, gap) in [(&q, &t, Op::Delete), (&t, &q, Op::Insert)] {
        let path = a.align(q, t, Mode::Global).unwrap();
        assert_eq!(path.score, k);
        assert!(path.runs.iter().any(|r| r.op == gap && r.len == 256));
        let summary = replay(q, t, Mode::Global, costs, &path);
        assert_eq!(summary.matches, 64);
        assert_eq!(a.summary_at_most(q, t, Mode::Global, k), Ok(Some(summary)));
        assert_eq!(a.align_at_most(q, t, Mode::Global, k - 1), Ok(None));
        assert_eq!(a.align_at_most(q, t, Mode::Global, k), Ok(Some(path)));
    }
}

#[test]
fn two_piece_traceback_keeps_the_whole_gap_across_a_split() {
    // The long piece comes first and wins above nine bytes. At ten and
    // eleven, pricing the two halves independently would pick the other
    // piece. Long flanks force a split even after accounting for the
    // mandatory length change. The last pair has no net length change.
    let costs = Costs { mismatch: 61, gaps: &[(40, 16), (4, 20)] };
    let mut a = costs.aligner();
    for (flank, len) in [(768, 8), (768, 9), (768, 10), (768, 11), (128, 256)] {
        let q = [&vec![0; flank][..], &[b'A'; 32], &[b'C'; 32], &vec![1; flank]].concat();
        let t = [[b'A'; 32].as_slice(), &vec![2; len], &[b'C'; 32]].concat();
        let k = 2 * costs.gap(flank) + costs.gap(len);
        for (q, t, gap) in [(&q, &t, Op::Delete), (&t, &q, Op::Insert)] {
            let path = a.align(q, t, Mode::Global).unwrap();
            assert_eq!(path.score, k);
            assert!(a.workspace.history_len() < k, "retained the entire traceback history");
            let summary = replay(q, t, Mode::Global, costs, &path);
            assert_eq!(summary.matches, 64);
            assert!(path.runs.iter().any(|r| r.op == gap && r.len == len));
            assert_eq!(a.summary(q, t, Mode::Global), Ok(summary.clone()));
            assert_eq!(a.align_at_most(q, t, Mode::Global, k - 1), Ok(None));
            assert_eq!(a.summary_at_most(q, t, Mode::Global, k), Ok(Some(summary)));
            assert_eq!(a.align_at_most(q, t, Mode::Global, k), Ok(Some(path)));
        }
    }
}

#[test]
fn two_piece_traceback_recovers_when_a_piece_leaves_the_diagonal_band() {
    // Both halves cost 2800. The substitutions stay on the diagonal, but
    // the other half must leave it by 344 bytes to recover the A run.
    // Substituting through that run instead would cost 408 * 7 = 2856.
    let costs = Costs { mismatch: 7, gaps: &[(6, 8), (24, 4)] };
    let mut a = costs.aligner();
    let left = [&[0; 344][..], &[b'A'; 64], &[b'B'; 64], &[2; 400]].concat();
    let right = [&[b'A'; 64][..], &[1; 344], &[b'B'; 64], &[3; 400]].concat();
    let k = 2 * costs.gap(344) + 400 * costs.mismatch;
    for (q, t) in [(&left, &right), (&right, &left)] {
        let path = a.align(q, t, Mode::Global).unwrap();
        assert_eq!(path.score, k);
        let summary = replay(q, t, Mode::Global, costs, &path);
        assert_eq!(summary.matches, 128);
        assert_eq!(a.align_at_most(q, t, Mode::Global, k - 1), Ok(None));
        assert_eq!(a.summary_at_most(q, t, Mode::Global, k), Ok(Some(summary)));
        assert_eq!(a.align_at_most(q, t, Mode::Global, k + 1), Ok(Some(path)));
    }
}

#[test]
fn two_piece_traceback_reuses_history_across_nested_splits_and_ties() {
    let costs = Costs { mismatch: 64, gaps: &[(0, 32), (31, 24)] };
    let mut a = costs.aligner();
    // Opposing gaps tie in either order. The optimum moves across the
    // history budget while the unbounded estimate stays above it.
    let q = [0; 200];
    for n in [198, 197] {
        let mut t = q;
        t[..n].fill(1);
        check(&mut a, &q, &t, Mode::Global, costs);
    }
    // Both sides of the matching island need to split again.
    let q = [q.as_slice(), &[2; 32], &q].concat();
    let t = [[1; 200].as_slice(), &[2; 32], &[1; 200]].concat();
    let k = 4 * costs.gap(200);
    let path = a.align(&q, &t, Mode::Global).unwrap();
    assert_eq!(path.score, k);
    let summary = replay(&q, &t, Mode::Global, costs, &path);
    assert_eq!(summary.matches, 32);
    assert_eq!(a.summary_at_most(&q, &t, Mode::Global, k), Ok(Some(summary)));
    assert_eq!(a.align_at_most(&q, &t, Mode::Global, k + 1), Ok(Some(path)));
}

#[test]
fn traceback_ties_are_independent_of_cutoff_and_workspace_reuse() {
    // Each mismatch ties two opposing gaps. The script charges for the
    // last partial word, putting its bound over budget even when the
    // exact cost still fits. Alternate both sides of that boundary.
    // The dominated piece keeps the score unit at one without changing ties.
    let costs = Costs { mismatch: 64, gaps: &[(0, 32), (1, 32)] };
    let mut a = costs.aligner();
    for n in [167, 165, 166, 168] {
        let q = [0; 168];
        let mut t = q;
        t[..n].fill(1);
        check(&mut a, &q, &t, Mode::Global, costs);
    }
    // Both children also need to split. Every byte must be paid for.
    let (q, t) = ([0; 340], [1; 340]);
    let k = q.len() * costs.mismatch;
    let path = a.align(&q, &t, Mode::Global).unwrap();
    assert_eq!(path.score, k);
    let summary = replay(&q, &t, Mode::Global, costs, &path);
    assert_eq!(a.summary_at_most(&q, &t, Mode::Global, k), Ok(Some(summary)));
    assert_eq!(a.align_at_most(&q, &t, Mode::Global, k), Ok(Some(path)));
}

#[test]
fn long_gaps_cross_pieces_in_both_orientations() {
    let mut a = DUAL.aligner();
    for gap in [17, 18, 19, 67] {
        // Unequal leading bases keep the single-gap shortcut out of the search.
        let short = b"Xabcdefghijklm";
        let long = [b"Yabc".as_slice(), &vec![0; gap], b"defghijklm"].concat();
        check(&mut a, short, &long, Mode::Global, DUAL);
        check(&mut a, &long, short, Mode::Global, DUAL);
        assert_eq!(a.score(short, &long, Mode::Global), Ok(4 + (6 + 2 * gap).min(24 + gap)));
    }
}

#[test]
fn global_scores_stay_exact_when_lookahead_supports_the_wrong_gaps() {
    // Skipping A, then C, restores at least five matches each time. Two
    // substitutions are cheaper. Alternate with an unrelated target on the
    // same aligner, including cutoffs between multiples of the cost unit.
    let q = [b"ABBBBBDEFGHIJK".as_slice(), &b"X1234567".repeat(16)].concat();
    let t = [b"BBBBBCDEFGHIJK".as_slice(), &b"Y1234567".repeat(16)].concat();
    for costs in [
        Costs { mismatch: 4, gaps: &[(10, 2)] },
        Costs { mismatch: 4, gaps: &[(8, 4), (12, 2)] },
    ] {
        let mut a = costs.aligner();
        check(&mut a, &q, &t, Mode::Global, costs);
        check(&mut a, &q, &vec![255; q.len()], Mode::Global, costs);
        check(&mut a, &t, &q, Mode::Global, costs);
    }
}

#[test]
fn global_script_estimate_never_fixes_the_path_or_the_cutoff() {
    // The tempting short shift in the first word is wrong. Include a long
    // gap with nearby substitutions, and exercise both gap orientations.
    let left = b"XACGTACGTACGTCGTAC";
    let block = b"ACGTAGCAAGTTCGGA".repeat(9);
    let q = [left.as_slice(), &block, b"TAGCTA"].concat();
    let t = [b"ACGTAACGTACGTCGTAC".as_slice(), &block[..46], &[b'C'; 39],
             &block[46..], b"TAACTA"].concat();
    for costs in [WGS, DUAL] {
        let mut a = costs.aligner();
        for (q, t) in [(&q, &t), (&t, &q)] {
            check(&mut a, q, t, Mode::Global, costs);
        }
    }
}

#[test]
fn free_end_scores_charge_a_gap_across_the_meeting_once() {
    // Every zero has to be paid for. The padding prevents the mandatory
    // length difference alone from certifying the optimum.
    let long = [&[b'A'; 64][..], &[0; 139], &[b'C'; 64]].concat();
    let short = [&[b'A'; 64][..], &[b'C'; 64]].concat();
    let free = Mode::EndsFree { query_prefix: 1, query_suffix: 3, target_prefix: 7, target_suffix: 5 };
    for costs in [WGS, DUAL, Costs { mismatch: 4, gaps: &[(10, 2)] }] {
        let mut a = costs.aligner();
        let k = costs.gap(139);
        for (mode, left, right) in [(Mode::Prefix, 0, 3), (Mode::Suffix, 3, 0), (Mode::Infix, 4, 6), (free, 7, 5)] {
            let t = [&[255; 7][..left], &short, &[255; 6][..right]].concat();
            let hit = Location { score: k, query: 0..long.len(), target: left..left + short.len() };
            assert_eq!(a.score(&long, &t, mode), Ok(k));
            assert_eq!(a.score_at_most(&long, &t, mode, k - 1), Ok(None));
            assert_eq!(a.score_at_most(&long, &t, mode, k), Ok(Some(k)));
            assert_eq!(a.score_at_most(&long, &t, mode, k + 1), Ok(Some(k)));
            assert_eq!(a.locate(&long, &t, mode), Ok(hit));
        }
        let swapped = Mode::EndsFree { query_prefix: 7, query_suffix: 5, target_prefix: 1, target_suffix: 3 };
        let q = [&[255; 7][..], &short, &[255; 5]].concat();
        assert_eq!(a.score_at_most(&q, &long, swapped, k - 1), Ok(None));
        assert_eq!(a.score(&q, &long, swapped), Ok(k));
    }
}

#[test]
fn free_traceback_keeps_only_the_outer_overhangs_across_nested_splits() {
    // Both gaps cost enough to split again. Only the left child can use
    // the free start, even when the allowance extends past the split.
    let core = [&[b'A'; 16][..], &[b'B'; 16], &[b'C'; 16]].concat();
    let twice = [b"___".as_slice(), &core, b"__", &core].concat();
    let prefix = [&core[..], b"___"].concat();
    let overlap = Mode::EndsFree { query_prefix: 3, query_suffix: 50, target_prefix: 2, target_suffix: 1 };
    for (costs, len) in [
        (Costs { mismatch: 63, gaps: &[(16, 32)] }, 360),
        (Costs { mismatch: 63, gaps: &[(16, 32), (32, 16)] }, 768),
    ] {
        let q = [&core[..16], &vec![0; len], &core[16..32], &vec![1; len], &core[32..]].concat();
        let mut a = costs.aligner();
        let k = 2 * costs.gap(len);
        for (q, t, mode, gap, start) in [
            (&q, &twice, Mode::Infix, Op::Insert, 3),
            (&q, &prefix, Mode::Prefix, Op::Insert, 0),
            (&q, &twice, Mode::Suffix, Op::Insert, 53),
            (&twice, &q, overlap, Op::Delete, 3),
        ] {
            let path = a.align(q, t, mode).unwrap();
            assert_eq!(path.score, k);
            assert!(a.workspace.history_len() < k, "retained the entire free-end history");
            let (short, long) = if gap == Op::Insert {
                (&path.target, &path.query)
            } else {
                (&path.query, &path.target)
            };
            assert_eq!(*short, start..start + core.len());
            assert_eq!(*long, 0..q.len().max(t.len()));
            assert_eq!(path.runs.iter().filter(|r| r.op == gap && r.len == len).count(), 2);
            let summary = replay(q, t, mode, costs, &path);
            assert_eq!(summary.matches, core.len());
            assert_eq!(a.align_at_most(q, t, mode, k - 1), Ok(None));
            assert_eq!(a.summary_at_most(q, t, mode, k), Ok(Some(summary)));
            assert_eq!(a.align_at_most(q, t, mode, k + 1), Ok(Some(path)));
        }
    }
}

#[test]
fn large_free_traceback_ranks_tied_ends_before_splitting() {
    // Consuming the last query byte as a substitution ties leaving it
    // free and paying for a target-only byte. Prefer the later query end.
    let costs = Costs { mismatch: 32, gaps: &[(0, 32), (1, 32)] };
    let mut a = costs.aligner();
    let q = [b"A".as_slice(), &[0; 480], b"BX"].concat();
    let t = b"__ABY";
    let mode = Mode::EndsFree { query_prefix: 0, query_suffix: 1, target_prefix: 2, target_suffix: 0 };
    let k = 481 * 32;
    let path = a.align(&q, t, mode).unwrap();
    assert_eq!((path.score, &path.query, &path.target), (k, &(0..q.len()), &(2..5)));
    let summary = replay(&q, t, mode, costs, &path);
    assert_eq!(a.summary_at_most(&q, t, mode, k), Ok(Some(summary)));
    assert_eq!(a.align_at_most(&q, t, mode, k), Ok(Some(path)));

    // Every empty target span ties. Pinning the first one removes every
    // other start and leaves a single paid gap, not an empty alignment.
    let q = [0; 480];
    let t = [1; 496];
    let path = a.align(&q, &t, Mode::Infix).unwrap();
    assert_eq!(path.target, 0..0);
    assert_eq!(path.cigar(CigarFormat::Extended).to_string(), "480I");
    let k = costs.gap(q.len());
    assert_eq!(path.score, k);
    assert_eq!(a.summary_at_most(&q, &t, Mode::Infix, k - 1), Ok(None));
    assert_eq!(a.align_at_most(&q, &t, Mode::Infix, k), Ok(Some(path)));
}

#[test]
fn a_free_end_bound_does_not_choose_the_endpoint_or_reject_a_cutoff() {
    // Inside a narrow band, substitutions can achieve the exact score but
    // miss the earliest tied end. Every zero can instead be a query-only byte.
    let q = [&[b'A'; 2048][..], &[0; 80]].concat();
    let t = [&[b'A'; 2048][..], &[1; 80]].concat();
    for costs in [UNIT, Costs { mismatch: 1, gaps: &[(3, 2), (0, 1)] }] {
        let mut a = costs.aligner();
        let path = a.align(&q, &t, Mode::Infix).unwrap();
        assert_eq!((path.score, &path.target), (80, &(0..2048)));
        let summary = replay(&q, &t, Mode::Infix, costs, &path);
        assert_eq!(a.summary_at_most(&q, &t, Mode::Infix, 80), Ok(Some(summary)));
        assert_eq!(a.align_at_most(&q, &t, Mode::Infix, 81), Ok(Some(path)));
    }

    // With a matching block after the gap, staying near the diagonal is
    // strictly more expensive. Check both orientations of the pinned end.
    let q = [&[b'A'; 1024][..], &[0; 96], &[b'C'; 1024]].concat();
    let core = [&[b'A'; 1024][..], &[b'C'; 1024]].concat();
    let prefix = [&core[..], &[1; 96]].concat();
    let suffix = [&[1; 96][..], &core].concat();
    for costs in [WGS, DUAL] {
        let mut a = costs.aligner();
        let k = costs.gap(96);
        for (mode, t, start) in [(Mode::Prefix, &prefix, 0), (Mode::Suffix, &suffix, 96)] {
            let path = a.align(&q, t, mode).unwrap();
            assert_eq!((path.score, &path.target), (k, &(start..start + core.len())));
            assert_eq!(replay(&q, t, mode, costs, &path).matches, core.len());
            assert_eq!(a.align_at_most(&q, t, mode, k - 1), Ok(None));
            assert_eq!(a.align_at_most(&q, t, mode, k), Ok(Some(path)));
        }
    }
}

#[test]
fn free_scoring_proves_the_trial_cost_or_finds_a_better_placement() {
    // The narrow trial can only substitute through the middle, but paying
    // for a single gap restores both long matches. Reverse the pinned end
    // and vary the budget around the exact cost on the same scratch space.
    let q = [&[b'A'; 128][..], &[0; 320], &[b'C'; 2048]].concat();
    let t = [&[b'A'; 128][..], &[b'C'; 2048], &[1; 320]].concat();
    let reversed = |s: &[u8]| s.iter().rev().copied().collect::<Vec<_>>();
    let (rq, rt) = (reversed(&q), reversed(&t));
    for costs in [WGS, DUAL] {
        let mut a = costs.aligner();
        let k = costs.gap(320);
        for (mode, q, t) in [(Mode::Prefix, &q, &t), (Mode::Suffix, &rq, &rt), (Mode::Infix, &rq, &rt)] {
            assert_eq!(a.score(q, t, mode), Ok(k));
            assert_eq!(a.score_at_most(q, t, mode, k - 1), Ok(None));
            assert_eq!(a.score_at_most(q, t, mode, k), Ok(Some(k)));
            assert_eq!(a.score_at_most(q, t, mode, 2 * k), Ok(Some(k)));
        }
    }
}

#[test]
fn free_traceback_splits_a_narrow_replay_and_retries_a_displaced_one() {
    // Both costs exceed the history budget even in a narrow band. In the
    // second alignment the only matching island is 300 diagonals away.
    let free = Mode::EndsFree { query_prefix: 0, query_suffix: 0, target_prefix: 2, target_suffix: 2 };
    for costs in [
        Costs { mismatch: 64, gaps: &[(15, 32)] },
        Costs { mismatch: 64, gaps: &[(4, 48), (15, 32)] },
    ] {
        let mut a = costs.aligner();
        for (left, right, k) in [(150, 150, 300 * costs.mismatch), (300, 0, 2 * costs.gap(300))] {
            let q = [&[0; 300][..left], &[b'A'; 64], &[0; 300][left..]].concat();
            let t = [b"__".as_slice(), &[1; 300][..right], &[b'A'; 64], &[1; 300][right..], b"__"].concat();
            let path = a.align(&q, &t, free).unwrap();
            assert_eq!((path.score, &path.target), (k, &(2..2 + q.len())));
            let summary = replay(&q, &t, free, costs, &path);
            assert_eq!(summary.matches, 64);
            assert_eq!(a.summary_at_most(&q, &t, free, k), Ok(Some(summary)));
            assert_eq!(a.align_at_most(&q, &t, free, k + 1), Ok(Some(path)));
        }
    }
}

#[test]
fn infix_seeds_keep_ties_and_the_only_intact_word_at_every_phase() {
    let q: Vec<u8> = (1..=64).collect();
    let mut core = q.clone();
    for i in [5, 21, 37] { core[i] = 255; }
    for costs in [WGS, DUAL] {
        let mut a = costs.aligner();
        let k = 3 * costs.mismatch;
        let mut t = [0; 768];
        for start in 256..264 {
            t.fill(0);
            // The last 16-byte seed is the only one left in either copy.
            for j in [start, start + 96] { t[j..j + q.len()].copy_from_slice(&core); }
            let expected = Location { score: k, query: 0..q.len(), target: start..start + q.len() };
            assert_eq!(a.locate_at_most(&q, &t, Mode::Infix, k), Ok(Some(expected)));
            let path = a.align(&q, &t, Mode::Infix).unwrap();
            assert_eq!(path.target, start..start + q.len());
            let summary = replay(&q, &t, Mode::Infix, costs, &path);
            assert_eq!(a.summary_at_most(&q, &t, Mode::Infix, k), Ok(Some(summary)));
            assert_eq!(a.score_at_most(&q, &t, Mode::Infix, k - 1), Ok(None));
            assert_eq!(a.score(&q, &t, Mode::Infix), Ok(k));
        }
    }
}

#[test]
fn infix_seed_budget_charges_whole_gaps_and_allows_drift() {
    let q: Vec<u8> = (1..=64).collect();
    // Four two-byte gaps each straddle two seeds. One long gap can
    // instead touch all eight. Neither leaves an intact eight-byte seed.
    let pairs: Vec<_> = q.chunks_exact(16).flat_map(|s| s[..7].iter().chain(&s[9..])).copied().collect();
    let middle = [&q[..7], &q[63..]].concat();
    for (costs, core, k) in [
        (Costs { mismatch: 10, gaps: &[(2, 1)] }, &pairs[..], 16),
        (Costs { mismatch: 32, gaps: &[(2, 20), (30, 1)] }, &middle, 86),
        // Both outer gaps move the endpoints off the surviving seeds' diagonal.
        (UNIT, &q[3..60], 7),
    ] {
        let mut a = costs.aligner();
        let t = [&[0; 419][..], core, &[255; 113]].concat();
        assert_eq!(a.score(&q, &t, Mode::Infix), Ok(k));
        assert_eq!(a.score_at_most(&q, &t, Mode::Infix, k - 1), Ok(None));
        let path = a.align(&q, &t, Mode::Infix).unwrap();
        assert_eq!((path.score, path.target.end), (k, 419 + core.len()));
        let summary = replay(&q, &t, Mode::Infix, costs, &path);
        assert_eq!(a.summary_at_most(&q, &t, Mode::Infix, k), Ok(Some(summary)));
        assert_eq!(a.align_at_most(&q, &t, Mode::Infix, k + 1), Ok(Some(path)));
    }
}

#[test]
fn infix_probe_miss_is_not_a_cutoff_miss() {
    // No matches: every placement of the gap-only path ties. An exact
    // occurrence at the far edge then reuses the wide search's buffers.
    let q = [0; 224];
    for costs in [WGS, DUAL] {
        let mut a = costs.aligner();
        let mut t = [255; 240];
        let k = costs.gap(q.len());
        assert_eq!(a.score(&q, &t, Mode::Infix), Ok(k));
        assert_eq!(a.score_at_most(&q, &t, Mode::Infix, k - 1), Ok(None));
        assert_eq!(a.score_at_most(&q, &t, Mode::Infix, k), Ok(Some(k)));
        assert_eq!(a.locate(&q, &t, Mode::Infix), Ok(Location {
            score: k, query: 0..q.len(), target: 0..0,
        }));
        t[16..].copy_from_slice(&q);
        assert_eq!(a.score(&q, &t, Mode::Infix), Ok(0));
        assert_eq!(a.locate(&q, &t, Mode::Infix).unwrap().target, 16..240);
    }
}

#[test]
fn asymmetric_free_ends_match_complete_gap_dp_in_both_orders() {
    let q = b"ABCABBCDAABCABCABBBDBBDACBCDCBCADDDDCACABCBBACDAABA";
    let t = b"TTABCDCCDCCBABDCCCCADBBDCAAAABBCDACBDBBDDABBACDCBCAAAABCD";
    let free = Mode::EndsFree { query_prefix: 2, query_suffix: 11, target_prefix: 7, target_suffix: 5 };
    for costs in [
        Costs { mismatch: 8, gaps: &[(12, 4)] },
        Costs { mismatch: 8, gaps: &[(14, 2), (0, 6)] },
        Costs { mismatch: 17, gaps: &[(3, 4), (16, 1)] },
    ] {
        let mut a = costs.aligner();
        for (q, t) in [(q.as_slice(), t.as_slice()), (t.as_slice(), q.as_slice())] {
            check(&mut a, q, t, free, costs);
            check(&mut a, q, t, Mode::Infix, costs);
        }
    }
}

#[test]
fn absent_flank_with_free_ends_just_short_of_meeting_or_overlapping() {
    let flank = &[b'A'; 25];
    let read = &[b'T'; 41];
    for costs in [WGS, DUAL] {
        let mut a = costs.aligner();
        // One paid read byte, exactly one gap-only placement, then a tie.
        // With two pieces the long-gap price wins for this flank.
        for prefix in [16, 17, 18] {
            let horizontal = Mode::EndsFree {
                query_prefix: 0, query_suffix: 0, target_prefix: prefix, target_suffix: 24,
            };
            let vertical = Mode::EndsFree {
                query_prefix: prefix, query_suffix: 24, target_prefix: 0, target_suffix: 0,
            };
            check(&mut a, flank, read, horizontal, costs);
            check(&mut a, read, flank, vertical, costs);
        }
    }
}

#[test]
fn unit_cost_traceback_through_a_long_repeat() {
    const N: usize = 1024;
    let mut q = vec![b'A'; N + 1];
    let mut t = vec![b'A'; 2 * N + 1];
    q[N] = b'C';
    t[2 * N] = b'G';
    let mut a = UNIT.aligner();
    for (q, t, gap) in [(&q, &t, "D"), (&t, &q, "I")] {
        let hit = a.align_at_most(q, t, Mode::Global, N + 1).unwrap().unwrap();
        assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), format!("{N}={N}{gap}1X"));
        let summary = replay(q, t, Mode::Global, UNIT, &hit);
        assert_eq!(a.summary_at_most(q, t, Mode::Global, N + 1), Ok(Some(summary)));
        assert_eq!(a.score_at_most(q, t, Mode::Global, N), Ok(None));
    }
}

#[test]
fn unaffordable_substitutions_do_not_pin_score_history() {
    let mut a = Aligner::new(usize::MAX, 0, 1).unwrap();
    let (q, t) = ([0; 256], [1; 256]);
    assert_eq!(a.score(&q, &t, Mode::Global), Ok(512));
    assert!(a.workspace.history_len() < q.len(), "score-only search kept the full history");
    assert_eq!(a.score_at_most(&q, &t, Mode::Global, 511), Ok(None));
    assert_eq!(a.locate(&q, &t, Mode::Suffix).unwrap().target, t.len()..t.len());
    assert!(a.workspace.history_len() < q.len(), "location kept the full history");
    assert_eq!(a.score(&q, &q, Mode::Global), Ok(0));
}

#[test]
fn zero_cost_infix_uses_the_first_eligible_exact_match() {
    let mut a = WGS.aligner();
    let mut q = vec![b'A'; 8193];
    q[8192] = b'B';
    let mut t = vec![b'A'; 16384];
    assert_eq!(a.score_at_most(&q, &t, Mode::Infix, 0), Ok(None));
    assert_eq!(a.locate_at_most(&q, &t, Mode::Infix, 0), Ok(None));
    t.push(b'B');
    t.extend_from_slice(&q);
    let hit = a.align_at_most(&q, &t, Mode::Infix, 0).unwrap().unwrap();
    assert_eq!(hit.target, 8192..16385);
    assert_eq!(a.locate_at_most(&q, &t, Mode::Infix, 0).unwrap().unwrap().target, hit.target);
    assert_eq!(replay(&q, &t, Mode::Infix, WGS, &hit).matches, q.len());
    let mode = Mode::EndsFree {
        query_prefix: 0, query_suffix: 0, target_prefix: 16385, target_suffix: 1,
    };
    let last = a.summary_at_most(&q, &t, mode, 0).unwrap().unwrap();
    assert_eq!(last.target, 16385..t.len());
    assert_eq!(a.locate_at_most(&q, &t, mode, 0).unwrap().unwrap().target, last.target);
}

#[test]
fn repeated_flanks_and_gaps_inside_equal_suffixes() {
    let mut a = WGS.aligner();
    let hit = a.summary(b"ACGT", b"CCCCACGTGGGGACGTCCCC", Mode::Infix).unwrap();
    assert_eq!(hit, Summary { score: 0, matches: 4, query: 0..4, target: 4..8 });
    let hit = a.summary(b"ACGT", b"_ACCT__ACCT", Mode::Infix).unwrap();
    assert_eq!(hit, Summary { score: 2, matches: 3, query: 0..4, target: 1..5 });
    for (q, t) in [
        (&b"XACACACACACACACAC"[..], &b"YACACACACACACACACAC"[..]),
        (b"XAAAAAAAAB", b"YAAAAAAAAAAAAB"),
        (b"CAAAAAC", b"AAAA"),
    ] {
        check(&mut a, q, t, Mode::Global, WGS);
        check(&mut a, t, q, Mode::Global, WGS);
    }
}

#[test]
fn free_overhangs_exclude_only_unpaid_bytes_from_cigar() {
    let mut a = WGS.aligner();
    let mode = Mode::EndsFree { query_prefix: 0, query_suffix: 1, target_prefix: 2, target_suffix: 0 };
    let path = a.align(b"ACGT_", b"...ACGT", mode).unwrap();
    assert_eq!((path.score, &path.query, &path.target), (6, &(0..4), &(2..7)));
    assert_eq!(path.cigar(CigarFormat::Extended).to_string(), "1D4=");
    let reversed = Mode::EndsFree { query_prefix: 2, query_suffix: 0, target_prefix: 0, target_suffix: 1 };
    let path = a.align(b"...ACGT", b"ACGT_", reversed).unwrap();
    assert_eq!(path.cigar(CigarFormat::Standard).to_string(), "1I4M");
    let path = a.align(b"AAAA", b"TT", Mode::EndsFree {
        query_prefix: 4, query_suffix: 4, target_prefix: 2, target_suffix: 2,
    }).unwrap();
    assert_eq!((path.score, path.query, path.target, path.runs), (0, 4..4, 0..0, vec![]));
}

#[test]
fn invalid_parameters_are_not_cutoff_misses() {
    let valid = Gap { open: 0, extend: 1 };
    let invalid = Gap { open: 5, extend: 0 };
    assert_eq!(Aligner::new(0, 0, 1).unwrap_err(), Error::InvalidPenalties);
    assert_eq!(Aligner::new(1, 0, 0).unwrap_err(), Error::InvalidPenalties);
    assert_eq!(Aligner::two_piece(1, valid, invalid).unwrap_err(), Error::InvalidPenalties);
    assert_eq!(Aligner::two_piece(1, invalid, valid).unwrap_err(), Error::InvalidPenalties);
    let mut a = WGS.aligner();
    for [query_prefix, query_suffix, target_prefix, target_suffix] in [
        [3, 0, 0, 0], [0, 3, 0, 0], [0, 0, 4, 0], [0, 0, 0, usize::MAX],
    ] {
        let mode = Mode::EndsFree { query_prefix, query_suffix, target_prefix, target_suffix };
        assert_eq!(a.score_at_most(b"ab", b"abc", mode, 0), Err(Error::InvalidFreeEnds));
        assert_eq!(a.align_at_most(b"ab", b"abc", mode, 0), Err(Error::InvalidFreeEnds));
        assert_eq!(a.locate(b"ab", b"abc", mode), Err(Error::InvalidFreeEnds));
        assert_eq!(a.locate_at_most(b"ab", b"abc", mode, 0), Err(Error::InvalidFreeEnds));
    }
}

#[test]
fn common_units_preserve_inclusive_cutoffs_and_overflow() {
    // The closest representable multiple is below MAX. One more paid
    // byte must miss even at MAX, not wrap back into the accepted range.
    let unit = usize::MAX / 4;
    for mut a in [
        Aligner::new(2 * unit, 0, unit).unwrap(),
        Aligner::two_piece(2 * unit, Gap { open: 0, extend: 2 * unit }, Gap { open: unit, extend: unit }).unwrap(),
    ] {
        let k = 4 * unit;
        let (q, t) = (b"ABCD", b"AXCY");
        assert_eq!(a.score_at_most(q, t, Mode::Global, k - 1), Ok(None));
        assert_eq!(a.locate_at_most(q, t, Mode::Global, k + 1).unwrap().unwrap().score, k);
        let path = a.align(q, t, Mode::Global).unwrap();
        assert_eq!(path.score, k);
        assert_eq!(a.align_at_most(q, t, Mode::Global, k), Ok(Some(path)));
        assert_eq!(a.summary_at_most(q, t, Mode::Global, k - 1), Ok(None));
        assert_eq!(a.summary(q, t, Mode::Global).unwrap().score, k);
        assert_eq!(a.score(b"ABC", b"XYZ", Mode::Global), Err(Error::ScoreOverflow));
        assert_eq!(a.align_at_most(b"ABC", b"XYZ", Mode::Global, usize::MAX), Ok(None));
        assert_eq!(a.locate(b"ABC", b"XYZ", Mode::Global), Err(Error::ScoreOverflow));
        assert_eq!(a.summary(b"ABC", b"XYZ", Mode::Global), Err(Error::ScoreOverflow));
    }
}

#[test]
fn penalties_and_cutoffs_can_reach_the_integer_limit() {
    let max = usize::MAX;
    let mut a = Aligner::new(max, max - 1, 1).unwrap();
    assert_eq!(a.score(b"a", b"b", Mode::Global), Ok(max));
    assert_eq!(a.align_at_most(b"a", b"b", Mode::Global, max - 1), Ok(None));
    let path = a.align_at_most(b"a", b"b", Mode::Global, max).unwrap().unwrap();
    assert_eq!(path.cigar(CigarFormat::Extended).to_string(), "1X");
    assert_eq!(a.score(b"", b"a", Mode::Global), Ok(max));
    assert_eq!(a.align(b"ab", b"cd", Mode::Global), Err(Error::ScoreOverflow));
    assert_eq!(a.summary_at_most(b"ab", b"cd", Mode::Global, max), Ok(None));
    for mode in [Mode::Global, Mode::Prefix, Mode::Suffix, Mode::Infix] {
        assert_eq!(a.locate(b"a", b"b", mode).unwrap().score, max);
        assert_eq!(a.locate_at_most(b"a", b"b", mode, max - 1), Ok(None));
        assert_eq!(a.locate(b"ab", b"cd", mode), Err(Error::ScoreOverflow));
        assert_eq!(a.locate_at_most(b"ab", b"cd", mode, max), Ok(None));
    }
    let hit = Location { score: max, query: 0..2, target: 0..1 };
    assert_eq!(a.locate_at_most(b"ab", b"ac", Mode::Infix, max), Ok(Some(hit)));
    let mut a = Aligner::two_piece(7, Gap { open: max, extend: 1 }, Gap { open: 1, extend: 1 }).unwrap();
    assert_eq!(a.score(b"a", b"b", Mode::Global), Ok(4));
    assert_eq!(a.align(b"abc", b"", Mode::Global).unwrap().score, 4);
    // Skipping to the final c and paying for "ab" beats two opposing gaps.
    assert_eq!(a.locate(b"abc", b"__axc", Mode::Suffix).unwrap(),
               Location { score: 3, query: 0..3, target: 4..5 });
}
