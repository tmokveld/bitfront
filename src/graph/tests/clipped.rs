//! Check the public workers against whole scripts and full signed tables.

use super::affine_oracle::Costs;
use super::exhaustive::{key, ordered, words};
use super::intervals::{self, Objective, Objective::*};
use super::{Aligner, Dag, Error, Input, S, T, differential, pieces, regions, scripts, whole};
use crate::affine::{Gap, Mode};
use crate::graph::adaptive::{Engine, Force, Worker};
use crate::graph::local::Core;
use crate::graph::{FreeEnds, LocalAligner, OverlapError, Placement, TwoPieceAligner};
use crate::{CigarFormat::Extended, local};

const SIMPLE: Costs<'static> = Costs { mismatch: 1, gaps: &[(0, 2)] };
const EXPENSIVE: Costs<'static> = Costs { mismatch: 15, gaps: &[(0, 3), (4, 1)] };
const CROSS: Costs<'static> = Costs { mismatch: 3, ..EXPENSIVE };

fn ends([query_prefix, query_suffix, graph_prefix, graph_suffix]: [usize; 4]) -> FreeEnds {
    FreeEnds { query_prefix, query_suffix, graph_prefix, graph_suffix }
}

fn gap((open, extend): (usize, usize)) -> Gap { Gap { open, extend } }

fn local(costs: Costs<'_>, reward: usize, reverse: bool) -> LocalAligner {
    let x = costs.mismatch;
    match *costs.gaps {
        [(o, e)] => LocalAligner::new(reward, x, o, e),
        [a, b] if reverse => LocalAligner::two_piece(reward, x, gap(b), gap(a)),
        [a, b] => LocalAligner::two_piece(reward, x, gap(a), gap(b)),
        _ => unreachable!(),
    }.unwrap()
}

enum Cost { One(Aligner), Two(TwoPieceAligner) }

macro_rules! apply {
    ($worker:expr, $op:ident($($arg:expr),*)) => {
        match $worker {
            Cost::One(a) => a.$op($($arg),*),
            Cost::Two(a) => a.$op($($arg),*),
        }
    };
}

impl Cost {
    fn new(costs: Costs<'_>, reverse: bool) -> Self {
        match *costs.gaps {
            [(o, e)] => Self::One(Aligner::new(costs.mismatch, o, e).unwrap()),
            _ => Self::Two(pieces::worker(costs, reverse)),
        }
    }

    fn check(&mut self, q: &[u8], dag: &Dag, free: FreeEnds, want: &Placement) {
        let score = want.alignment.score;
        assert_eq!(apply!(&mut *self, score_overlap(q, dag, free)), Ok(score));
        let got = apply!(&mut *self, align_overlap(q, dag, free));
        assert_eq!(got.as_ref(), Ok(want), "{q:?} {dag:?} {free:?}");
        for k in score.saturating_sub(1)..=score.saturating_add(1) {
            assert_eq!(apply!(&mut *self, score_overlap_at_most(q, dag, free, k)), Ok((score <= k).then_some(score)));
            let hit = apply!(&mut *self, align_overlap_at_most(q, dag, free, k));
            assert_eq!(hit.unwrap().as_ref(), (score <= k).then_some(want));
        }
    }

    fn reductions(&mut self, q: &[u8], dag: &Dag) {
        let all = usize::MAX;
        let alignment = apply!(&mut *self, align(q, dag)).unwrap();
        let global = Placement { start: S, end: alignment.walk.last().copied().unwrap_or(S), alignment };
        let prefix = apply!(&mut *self, align_prefix(q, dag)).unwrap();
        let infix = apply!(&mut *self, align_infix(q, dag)).unwrap();
        for (limits, hit) in [([0; 4], global), ([0, 0, 0, all], prefix), ([0, 0, all, all], infix)] {
            self.check(q, dag, ends(limits), &hit);
        }
    }
}

fn similarity(a: &mut LocalAligner, q: &[u8], dag: &Dag, want: &Placement) {
    let score = want.alignment.score;
    assert_eq!(a.score(q, dag), Ok(score), "{q:?} {dag:?}");
    assert_eq!(a.align(q, dag).as_ref(), Ok(want), "{q:?} {dag:?}");
    for k in score.saturating_sub(1)..=score.saturating_add(1) {
        assert_eq!(a.score_at_least(q, dag, k), Ok((score >= k).then_some(score)));
        assert_eq!(a.align_at_least(q, dag, k).unwrap().as_ref(), (score >= k).then_some(want));
    }
}

// Require a real packed verdict on every nonempty small query.
// Exercise the reverse order of gap lines independently of dispatch.
fn routes<const N: usize, const F: usize>(
    worker: &mut Worker<N, F>, mode: Objective, dag: &Dag, q: &[u8], want: &Placement,
) {
    let score = want.alignment.score;
    for force in [Force::Wide, Force::Strips] {
        worker.control.force = force;
        let packed = force == Force::Strips && !q.is_empty();
        let engine = if packed { Engine::Strips } else { Engine::Wide };
        for trace in [false, true] {
            let a = match mode {
                Local(r) => worker.local(q, dag, r, score, trace).unwrap(),
                Overlap(limits) => worker.overlap(q, dag, ends(limits), score, trace).unwrap(),
                _ => unreachable!(),
            }.unwrap();
            assert_eq!(a.score, score);
            assert_eq!(a.hit.as_ref(), trace.then_some(want), "{mode:?} {q:?} {dag:?}");
            let route = &worker.control.last;
            assert_eq!(route.engine, Some(engine));
            assert_eq!(route.wave, None);
        }
    }
    worker.control.force = Force::Auto;
}

fn forced_local(x: &mut LocalAligner, r: usize, dag: &Dag, q: &[u8], want: &Placement) {
    match &mut x.core {
        Core::One(a) => routes(a, Local(r), dag, q, want),
        Core::Two(a) => routes(a, Local(r), dag, q, want),
    }
}

fn forced_cost(x: &mut Cost, mode: Objective, dag: &Dag, q: &[u8], want: &Placement) {
    match x {
        Cost::One(a) => routes(&mut a.core, mode, dag, q, want),
        Cost::Two(a) => routes(&mut a.core, mode, dag, q, want),
    }
}

fn exhaustive(through: usize) {
    for costs in [SIMPLE, CROSS] {
        let mut a = Cost::new(costs, false);
        let mut b = Cost::new(costs, true);
        let mut x = local(costs, 4, false);
        let mut y = local(costs, 4, true);
        regions::panel(through, costs, Local(4), |dag, q, _, want| {
            similarity(&mut x, q, dag, want);
            forced_local(&mut y, 4, dag, q, want);
        });
        regions::panel(through, costs, Overlap([1, 1, 2, 1]), |dag, q, mode, want| {
            let Overlap(limits) = mode else { unreachable!() };
            let free = ends(limits);
            a.check(q, dag, free, want);
            forced_cost(&mut b, mode, dag, q, want);
        });
    }
}

#[test]
fn clipped_intervals() { exhaustive(if cfg!(debug_assertions) { 2 } else { 3 }); }

#[test]
#[ignore = "all ordered DAGs through four byte nodes, two objectives and two models"]
fn clipped_intervals_through_four_nodes() { exhaustive(4); }

#[test]
fn all_axis_limits_through_two_nodes() {
    let strings = (0..=3).flat_map(words).collect::<Vec<_>>();
    let cache = strings.iter().map(|x| {
        strings.iter().map(|y| scripts::priced(x, y, CROSS)).collect::<Vec<_>>()
    }).collect::<Vec<_>>();
    let mut a = pieces::worker(CROSS, false);
    let mut pair = CROSS.aligner();
    let mut cases = 0;
    for n in 0..=2 {
        ordered(n, |input| {
            if input.paths().is_none() { return; }
            for labels in words(n) {
                let g = Input::new(&labels, &input.edges);
                let paths = g.paths().unwrap();
                let dag = Dag::new(&g.nodes, &g.edges).unwrap();
                for q in &strings {
                    let queries = (0..=q.len()).flat_map(|x| (0..=q.len()).map(move |y| (x, y)));
                    for (qp, qs) in queries {
                        let graphs = (0..=n + 1).flat_map(|x| (0..=n + 1).map(move |y| (x, y)));
                        for (gp, gs) in graphs {
                            let limits = [qp, qs, gp, gs];
                            let mode = Overlap(limits);
                            let want = intervals::select(q, &paths, mode, |x, y| &cache[key(x)][key(y)]).unwrap();
                            let got = a.align_overlap(q, &dag, ends(limits)).unwrap();
                            assert_eq!(got, want, "{q:?} {g:?} {mode:?}");
                            intervals::replay(q, &paths, CROSS, mode, &got);
                            if paths.len() == 1 && gp <= n && gs <= n {
                                let mode = Mode::EndsFree {
                                    query_prefix: qp, query_suffix: qs, target_prefix: gp, target_suffix: gs,
                                };
                                assert_eq!(pair.score(q, &paths[0].text, mode), Ok(got.alignment.score));
                            }
                            cases += 1;
                        }
                    }
                }
            }
        });
    }
    assert_eq!(cases, (1 + 2 * 4 + 4 * 9 + 8 * 16) * (4 + 4 * 9 + 40 * 16));
}

fn worked(g: &Input, q: &[u8], costs: Costs<'_>, mode: Objective, score: usize, cigar: &str) -> Placement {
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let want = whole::Reference::new(g).region(q, mode, costs);
    intervals::replay(q, &g.paths().unwrap(), costs, mode, &want);
    assert_eq!(want.alignment.score, score, "{mode:?} {q:?} {g:?}");
    assert_eq!(want.cigar(Extended).to_string(), cigar);
    for swap in [false, true] {
        match mode {
            Local(r) => similarity(&mut local(costs, r, swap), q, &dag, &want),
            Overlap(limits) => Cost::new(costs, swap).check(q, &dag, ends(limits), &want),
            _ => unreachable!(),
        }
    }
    want
}

#[test]
fn worked_examples_and_anchoring() {
    let hit = worked(&Input::chain(b"zABC!DEFww"), b"xxABCDEFy", SIMPLE, Local(2), 10, "3=1D3=");
    assert_eq!((hit.start, hit.end, hit.alignment.query), (1, 8, 2..8));
    assert_eq!(hit.alignment.walk, [2, 3, 4, 5, 6, 7, 8]);
    let p = Costs { mismatch: 2, gaps: &[(3, 1)] };
    for (q, t, free, score, range, cuts, cigar) in [
        (b"TTACGT".as_slice(), b"ACGTAA".as_slice(), [2, 0, 0, 2], 0, 2..6, (S, 4), "4="),
        (b"ACGTAA", b"TTACGT", [0, 2, 2, 0], 0, 0..4, (2, 6), "4="),
        (b"GATTACA", b"TTAGCAGGG", [2, 0, 0, 3], 4, 2..7, (S, 6), "3=1D2="),
        // An illegal rectangle seed or interior stop would cost zero.
        (b"XA", b"YA", [1, 0, 1, 0], 2, 0..2, (S, 2), "1X1="),
        (b"AX", b"AY", [0, 1, 0, 1], 2, 0..2, (S, 2), "1=1X"),
        // Two mismatches tie X=X and win by the smaller end ID.
        (b"XAY", b"ZAW", [1, 1, 1, 1], 4, 1..3, (S, 2), "2X"),
        (b"XX", b"YY", [2, 0, 0, 2], 0, 2..2, (S, S), ""),
        (b"XX", b"YY", [0, 2, 2, 0], 0, 0..0, (2, 2), ""),
        (b"A", b"AA", [0, 0, 0, 1], 0, 0..1, (S, 1), "1="),
    ] {
        let hit = worked(&Input::chain(t), q, p, Overlap(free), score, cigar);
        assert_eq!((hit.alignment.query, (hit.start, hit.end)), (range, cuts));
    }
}

#[test]
fn local_restarts_ties_and_branch_choice() {
    // A short exact island versus distant weak matches on a long arm.
    let mut g = Input::chain(b"AA--------BB");
    g.nodes.extend([(91, b'W'), (76, b'X'), (43, b'Y'), (29, b'Z')]);
    g.edges.extend([(S, 91), (91, 76), (76, 43), (43, 29), (29, T)]);
    let q = b"AAAAWXYZBBBB";
    let hit = worked(&g, q, SIMPLE, Local(2), 8, "4=");
    assert_eq!(hit.alignment.walk, [91, 76, 43, 29]);
    assert_eq!(hit.alignment.query, 4..8);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let other = Aligner::new(1, 0, 2).unwrap().align_infix(q, &dag).unwrap();
    assert_eq!(other.alignment.score, 8);
    assert_eq!(other.alignment.walk, (1..=12).collect::<Vec<_>>());

    let p = Costs { mismatch: 2, ..SIMPLE };
    for (q, t, score, range, cuts, cigar) in [
        (b"AXBB".as_slice(), b"AYBB".as_slice(), 4, 2..4, (2, 4), "2="),
        (b"AXBB", b"ABB", 4, 2..4, (1, 3), "2="),
        (b"ABB", b"AXBB", 4, 1..3, (2, 4), "2="),
        (b"AC", b"CA", 2, 0..1, (1, 2), "1="),
        (b"A", b"AA", 2, 0..1, (S, 1), "1="),
        (b"C", b"A", 0, 0..0, (S, S), ""),
        (b"", b"A", 0, 0..0, (S, S), ""),
        (b"A", b"", 0, 0..0, (S, S), ""),
    ] {
        let hit = worked(&Input::chain(t), q, p, Local(2), score, cigar);
        assert_eq!((hit.alignment.query, (hit.start, hit.end)), (range, cuts));
    }
}

#[test]
fn paid_deletion_crosses_a_join_and_opposing_gaps_pay_separately() {
    let mut g = Input::chain(b"AAAXYZWQBBB");
    g.nodes.push((T - 1, b'X'));
    g.edges.extend([(3, T - 1), (T - 1, 5)]);
    for (mode, score) in [(Overlap([0; 4]), 9), (Local(6), 27)] {
        // Opening the second line twice, or retaining just the short
        // winner at the first X, loses the unique whole-run price.
        let hit = worked(&g, b"AAABBB", EXPENSIVE, mode, score, "3=5D3=");
        assert_eq!(hit.alignment.walk, (1..=11).collect::<Vec<_>>());
    }
    let g = Input::chain(b"AAACCCBBB");
    worked(&g, b"AAATBBB", EXPENSIVE, Local(6), 26, "3=1I3D3=");
    worked(&g, b"AAATBBB", EXPENSIVE, Overlap([0; 4]), 10, "3=1I3D3=");
}

#[test]
fn flanks_follow_real_branches_and_allow_internal_stops() {
    let mut g = Input {
        nodes: vec![(90, b'A'), (74, b'X'), (1, b'A'), (51, b'Y'), (37, b'Z')],
        edges: vec![(S, 90), (90, 74), (74, T), (S, 1), (1, 51), (51, 37), (37, T)],
    };
    // The smaller stable ID is only eligible with two free suffix bytes.
    for (allowance, id) in [(1, 90), (2, 1), (usize::MAX, 1)] {
        let hit = worked(&g, b"A", CROSS, Overlap([0, 0, 0, allowance]), 0, "1=");
        assert_eq!(hit.end, id);
    }
    g.edges.push((90, T));
    let h = worked(&g, b"AX", CROSS, Overlap([0, 1, 0, 0]), 0, "2=");
    assert_eq!(h.end, 74); // smaller ID beats the earlier query end
    let h = worked(&g, b"AQ", CROSS, Overlap([0, 1, 0, 0]), 0, "1=");
    assert_eq!(h.end, 90);
    let mut join = Input::chain(b"XYZCA");
    join.edges.extend([(S, 4), (4, T)]);
    let h = worked(&join, b"A", CROSS, Overlap([0, 0, 1, 0]), 0, "1=");
    assert_eq!((h.start, h.end), (4, 5));
    let h = worked(&join, b"", CROSS, Overlap([0, 0, 1, 0]), 0, "");
    assert_eq!((h.start, h.end), (4, 4));
    join.edges.push((S, T));
    let h = worked(&join, b"", CROSS, Overlap([0, 0, 1, 0]), 0, "");
    assert_eq!((h.start, h.end), (S, S));
}

#[test]
fn invalid_limits_overflow_and_reuse() {
    let max = usize::MAX;
    let huge = Gap { open: max, extend: max };
    let line = Gap { open: max - 2, extend: 1 };
    let bad = Gap { open: 0, extend: 0 };
    let invalid = |v: Result<LocalAligner, Error>| assert!(matches!(v, Err(Error::InvalidPenalties)));
    invalid(LocalAligner::new(0, 2, 0, 1));
    invalid(LocalAligner::new(2, 0, 1, 1));
    invalid(LocalAligner::new(2, 1, 0, 0));
    invalid(LocalAligner::two_piece(2, 1, bad, line));
    invalid(LocalAligner::two_piece(2, 1, line, bad));
    invalid(LocalAligner::two_piece(0, 1, line, huge));
    let g = Input::chain(b"AB");
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let free = FreeEnds::default();
    for (a, b) in [(huge, line), (line, huge)] {
        let mut high = LocalAligner::two_piece(max, max, a, b).unwrap();
        assert_eq!(high.score(b"AB", &dag), Err(Error::ScoreOverflow));
        assert_eq!(high.align(b"AB", &dag), Err(Error::ScoreOverflow));
        assert_eq!(high.score_at_least(b"AB", &dag, max), Err(Error::ScoreOverflow));
        assert_eq!(high.align_at_least(b"AB", &dag, 0), Err(Error::ScoreOverflow));
        let single = high.align_at_least(b"B", &dag, max).unwrap().unwrap();
        assert_eq!(single.alignment.score, max);
        assert_eq!(high.score_at_least(b"B", &dag, max), Ok(Some(max)));
        assert_eq!(high.align_at_least(b"C", &dag, 1), Ok(None));
        let zero = high.align(b"C", &dag).unwrap();
        assert_eq!((zero.start, zero.end, zero.alignment.query), (S, S, 0..0));
        assert!(zero.alignment.walk.is_empty() && zero.alignment.runs.is_empty());
        let mut price = TwoPieceAligner::new(max, a, b).unwrap();
        for limits in [[3, 0, 1, 2], [0, 3, 0, 0], [max, max, max, max]] {
            let bad = ends(limits);
            assert_eq!(price.score_overlap(b"AB", &dag, bad), Err(OverlapError::InvalidFreeEnds));
            assert_eq!(price.align_overlap_at_most(b"AB", &dag, bad, 0), Err(OverlapError::InvalidFreeEnds));
        }
        assert_eq!(price.score_overlap(b"XX", &dag, free), Err(OverlapError::Alignment(Error::ScoreOverflow)));
        assert_eq!(price.align_overlap(b"XX", &dag, free), Err(OverlapError::Alignment(Error::ScoreOverflow)));
        assert_eq!(price.score_overlap_at_most(b"XX", &dag, free, max), Ok(None));
        assert_eq!(price.align_overlap_at_most(b"XX", &dag, free, max), Ok(None));
        assert_eq!(price.score_overlap_at_most(b"", &dag, free, max), Ok(Some(max)));
        let hit = price.align_overlap(b"", &dag, free).unwrap();
        assert_eq!((hit.start, hit.end, hit.alignment.score), (S, 2, max));
        assert_eq!(hit.cigar(Extended).to_string(), "2D");
        let skip = ends([2, 2, max, max]);
        assert_eq!(price.score_overlap_at_most(b"XX", &dag, skip, 0), Ok(Some(0)));
        assert_eq!(price.align_overlap(b"AB", &dag, free).unwrap().alignment.score, 0);
    }
}

#[test]
fn sparse_permutations_both_orders_and_reductions() {
    let mut trial = 0;
    let models = [SIMPLE, EXPENSIVE, CROSS, Costs { mismatch: 4, gaps: &[(5, 2), (5, 2)] },
        Costs { mismatch: 7, gaps: &[(0, 2), (1, 5)] }];
    let mut workers = models.map(|c| (Cost::new(c, false), local(c, 4, false)));
    differential::tiny_graphs(0xf5f2_820e_621f_cd40, if cfg!(debug_assertions) { 90 } else { 1200 }, |mut g, q| {
        let slot = trial % models.len();
        let costs = models[slot];
        let (a, x) = &mut workers[slot];
        let paths = g.paths().unwrap();
        let limits = [trial % (q.len() + 1), q.len() / 2, trial / 3 % 5, trial / 7 % 6];
        let hit = intervals::tiny(&q, &paths, costs, Overlap(limits)).unwrap();
        let high = intervals::tiny(&q, &paths, costs, Local(4)).unwrap();
        let dag = Dag::new(&g.nodes, &g.edges).unwrap();
        a.reductions(&q, &dag);
        a.check(&q, &dag, ends(limits), &hit);
        similarity(x, &q, &dag, &high);
        g.nodes.reverse();
        g.edges.reverse();
        let mut other = Dag::new(&g.nodes, &g.edges).unwrap();
        other.reverse_incoming();
        Cost::new(costs, true).check(&q, &other, ends(limits), &hit);
        similarity(&mut local(costs, 4, true), &q, &other, &high);
        if slot >= 3 {
            let single = Costs { mismatch: costs.mismatch, gaps: &costs.gaps[..1] };
            Cost::new(single, false).check(&q, &other, ends(limits), &hit);
            similarity(&mut local(single, 4, false), &q, &other, &high);
        }
        trial += 1;
    });
}

#[test]
fn pairwise_scores_on_chains() {
    let mut state = 0x4a5e_5de6_5b29_97dbu64;
    let mut generate = |len, alphabet| (0..len).map(|_| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 32) as u8 % alphabet
    }).collect::<Vec<_>>();
    for costs in [SIMPLE, EXPENSIVE, CROSS, Costs { mismatch: 6, gaps: &[(3, 2), (9, 1)] }] {
        let mut cost = Cost::new(costs, false);
        let mut high = local(costs, 4, false);
        let mut affine = costs.aligner();
        let mut similar = match *costs.gaps {
            [(o, e)] => local::Aligner::new(4, costs.mismatch, o, e),
            [a, b] => local::Aligner::two_piece(4, costs.mismatch, gap(a), gap(b)),
            _ => unreachable!(),
        }.unwrap();
        for (m, n, alphabet) in [(0, 31, 3), (32, 0, 4), (1, 2, 1), (7, 63, 2), (64, 65, 4),
                                 (129, 35, 7), (191, 209, 11), (257, 255, 251)] {
            let q = generate(m, alphabet);
            let t = generate(n, alphabet);
            let g = Input::chain(&t);
            let paths = g.paths().unwrap();
            let dag = Dag::new(&g.nodes, &g.edges).unwrap();
            let hit = high.align(&q, &dag).unwrap();
            assert_eq!(similar.score(&q, &t), Ok(hit.alignment.score));
            intervals::replay(&q, &paths, costs, Local(4), &hit);
            cost.reductions(&q, &dag);
            for limits in [[m / 3, 0, 0, n / 4], [0, m / 2, n / 2, 0], [m / 2, m, n, n / 3]] {
                let free = ends(limits);
                let mode = Mode::EndsFree {
                    query_prefix: free.query_prefix, query_suffix: free.query_suffix,
                    target_prefix: free.graph_prefix, target_suffix: free.graph_suffix,
                };
                let hit = apply!(&mut cost, align_overlap(&q, &dag, free)).unwrap();
                assert_eq!(affine.score(&q, &t, mode), Ok(hit.alignment.score));
                intervals::replay(&q, &paths, costs, Overlap(limits), &hit);
            }
            for (mode, linear) in [(Prefix, Mode::Prefix), (Infix, Mode::Infix)] {
                let hit = if matches!(mode, Prefix) { apply!(&mut cost, align_prefix(&q, &dag)) }
                    else { apply!(&mut cost, align_infix(&q, &dag)) }.unwrap();
                assert_eq!(affine.score(&q, &t, linear), Ok(hit.alignment.score));
                intervals::replay(&q, &paths, costs, mode, &hit);
            }
        }
    }
}

pub(super) fn matrix(
    reference: &whole::Reference, dag: &Dag, q: &[u8], costs: Costs<'_>, seed: usize,
) {
    let reward = 1 + seed % 7;
    let n = dag.width();
    let m = q.len();
    let limits = [seed % (m + 1), (3 * seed + 13) % (m + 1), (5 * seed + 3) % n, (7 * seed + 1) % n];
    let want = reference.region(q, Local(reward), costs);
    similarity(&mut local(costs, reward, seed.is_multiple_of(2)), q, dag, &want);
    forced_local(&mut local(costs, reward, !seed.is_multiple_of(2)), reward, dag, q, &want);
    let expected = reference.region(q, Overlap(limits), costs);
    Cost::new(costs, !seed.is_multiple_of(2)).check(q, dag, ends(limits), &expected);
    forced_cost(&mut Cost::new(costs, seed.is_multiple_of(2)), Overlap(limits), dag, q, &expected);
}

#[test]
fn every_seam_before_inside_and_after_an_island() {
    use crate::graph::{Prices, clipped::{Region, distances}};
    let mut g = Input::chain(b"XXXAAAbbbbbCCCCZZ");
    g.nodes.push((T - 1, b'b'));
    g.edges.extend([(6, T - 1), (T - 1, 8), (15, T)]);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let cuts = distances(&dag).unwrap();
    let reference = whole::Reference::new(&g);
    let mut cache = Vec::new();
    for q in [
        b"X".as_slice(), b"vvvAAACCCC-----------", b"AAAbbbbbCCCC----",
        b"AAAbbbbbqqqqqqqqCCCC---", b"QQQQQQQQQQQ", b"",
    ] {
        let limits = [q.len().min(3), q.len(), 3, 2];
        for [a, b] in [[(0, 3), (4, 1)], [(4, 1), (0, 3)], [(1, 1), (1, 1)]] {
            let costs = Costs { mismatch: 15, gaps: &[a, b] };
            let prices = Prices::new(15, [gap(a), gap(b)]).unwrap();
            let similarity = Region::<2, true> {
                dag: &dag, query: q, prices, limit: 0, reward: 7, free: FreeEnds::default(), cuts: &[],
            };
            let cost = Region::<2, false> {
                dag: &dag, query: q, prices, limit: usize::MAX, reward: 0, free: ends(limits), cuts: &cuts,
            };
            let high = reference.region(q, Local(7), costs);
            let low = reference.region(q, Overlap(limits), costs);
            for stride in 1..=q.len().max(1) {
                let x = similarity.place(&mut cache, stride).unwrap().unwrap();
                let y = cost.place(&mut cache, stride).unwrap().unwrap();
                assert_eq!(x.hit.as_ref(), Some(&high), "local seam {stride}");
                assert_eq!(y.hit.as_ref(), Some(&low), "overlap seam {stride}");
            }
        }
    }
}

#[test]
fn common_price_unit_preserves_placements_and_unrounded_bounds() {
    let target = [vec![b'A'; 58], vec![b'C'; 30], vec![b'Z'; 5]].concat();
    let mut g = Input::chain(&target);
    // Two ways to enter C after the long insertion crosses a strip.
    g.nodes.push((T - 1, b'C'));
    g.edges.extend([(58, T - 1), (T - 1, 60)]);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let table = whole::Reference::new(&g);
    let paths = g.paths().unwrap();
    let limits = [2, 0, 0, 5];
    let u = 100_003;
    for n in [2, 13] {
        let q = [vec![b'T'; 2], vec![b'A'; 58], vec![b'X'; n], vec![b'C'; 30]].concat();
        let lines = [(0, 3 * u), (4 * u, u)];
        for gaps in [&lines[..1], &lines[..]] {
            let costs = Costs { mismatch: 15 * u, gaps };
            let mode = Overlap(limits);
            let hit = table.region(&q, mode, costs);
            intervals::replay(&q, &paths, costs, mode, &hit);
            let mut a = Cost::new(costs, false);
            a.check(&q, &dag, ends(limits), &hit);
            forced_cost(&mut Cost::new(costs, true), mode, &dag, &q, &hit);
            for r in [6 * u, 6 * u + 1] {
                let hit = table.region(&q, Local(r), costs);
                intervals::replay(&q, &paths, costs, Local(r), &hit);
                let mut worker = local(costs, r, false);
                similarity(&mut worker, &q, &dag, &hit);
                // The adjacent reward has no common factor with these fees.
                if r == 6 * u { forced_local(&mut local(costs, r, true), r, &dag, &q, &hit); }
            }
        }
    }
}

#[test]
fn restoring_a_price_can_overflow_after_the_lanes_fit() {
    let top = usize::MAX;
    let g = Input::chain(&[b'A'; 64]);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let free = FreeEnds::default();
    // The first byte charge overflows usize before division.
    let mut cost = Aligner::new(top, top, top).unwrap();
    let mut high = LocalAligner::new(top, top, top, top).unwrap();
    let mut q = [b'A'; 64];
    let mut t = [b'B'; 64];
    for n in [1, 2, 1] {
        q[22..24].fill(b'A');
        t[22..24].fill(b'B');
        q[22..22 + n].fill(b'B');
        t[22..22 + n].fill(b'A');
        if n == 1 {
            assert_eq!(cost.score_overlap(&q, &dag, free), Ok(top));
            assert_eq!(cost.align_overlap(&q, &dag, free).unwrap().alignment.score, top);
            assert_eq!(cost.core.control.last.engine, Some(Engine::Strips));
            assert_eq!(high.score_at_least(&t, &dag, top), Ok(Some(top)));
            let hit = high.align(&t, &dag).unwrap();
            assert_eq!((hit.alignment.score, hit.alignment.query, hit.end), (top, 22..23, 1));
            let Core::One(a) = &high.core else { unreachable!() };
            assert_eq!(a.control.last.engine, Some(Engine::Strips));
        } else {
            assert_eq!(cost.align_overlap_at_most(&q, &dag, free, top), Ok(None));
            assert_eq!(cost.score_overlap(&q, &dag, free), Err(OverlapError::Alignment(Error::ScoreOverflow)));
            assert_eq!(high.score(&t, &dag), Err(Error::ScoreOverflow));
            assert_eq!(high.align_at_least(&t, &dag, top), Err(Error::ScoreOverflow));
            let Core::One(a) = &high.core else { unreachable!() };
            for route in [&cost.core.control.last, &a.control.last] {
                assert!(route.strips);
                assert_eq!(route.engine, Some(Engine::Wide));
            }
        }
    }
}
