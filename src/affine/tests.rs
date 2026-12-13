use super::{Aligner, Alignment, Error, Gap, Location, Mode, Summary};
use crate::{AlignmentSteps, CigarFormat, Op, Step};
use std::{cmp::Reverse, ops::Range};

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
        // Uniform scaling leaves optimal-path ties unchanged. The scaled
        // search uses sparse scores and no script-based pruning.
        let scaled = |g: (usize, usize)| Gap { open: g.0 * 97, extend: g.1 * 97 };
        let mut reference = match costs.gaps {
            &[g] => Aligner::new(costs.mismatch * 97, g.0 * 97, g.1 * 97),
            &[g, h] => Aligner::two_piece(costs.mismatch * 97, scaled(g), scaled(h)),
            _ => unreachable!(),
        }.unwrap();
        for (q, t) in [(&q, &t), (&t, &q)] {
            let mut expected = reference.align(q, t, Mode::Global).unwrap();
            expected.score /= 97;
            let k = expected.score;
            assert_eq!(a.score(q, t, Mode::Global), Ok(k));
            assert_eq!(a.align(q, t, Mode::Global).unwrap(), expected);
            assert_eq!(a.align_at_most(q, t, Mode::Global, k - 1), Ok(None));
            assert_eq!(a.align_at_most(q, t, Mode::Global, k), Ok(Some(expected)));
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
    assert!(a.workspace.matches.len() < q.len(), "score-only search kept the full history");
    assert_eq!(a.score_at_most(&q, &t, Mode::Global, 511), Ok(None));
    assert_eq!(a.locate(&q, &t, Mode::Suffix).unwrap().target, t.len()..t.len());
    assert!(a.workspace.matches.len() < q.len(), "location kept the full history");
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
        assert_eq!(a.align_at_most(b"ab", b"abc", mode, 0), Err(Error::InvalidFreeEnds));
        assert_eq!(a.locate(b"ab", b"abc", mode), Err(Error::InvalidFreeEnds));
        assert_eq!(a.locate_at_most(b"ab", b"abc", mode, 0), Err(Error::InvalidFreeEnds));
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
