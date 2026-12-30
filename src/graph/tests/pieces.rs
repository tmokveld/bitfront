//! Independent two-line prices on complete walks. Exhaust the scripts
//! before choosing a family for any run, even one spanning a branch.

use super::super::{Aligner, Cell, Dag, Error, TwoPieceAligner, scalar, trace};
use super::affine_oracle::Costs;
use super::exhaustive::{key, ordered, words};
use super::oracle::{Path, fixed_price, replay_costs};
use super::{D, I, Input, M, Op, S, T, X, scripts};
use crate::affine::{Gap, Mode};

const ZERO: Costs<'static> = Costs { mismatch: 4, gaps: &[(0, 3), (4, 1)] };
const CROSS: Costs<'static> = Costs { mismatch: 2, gaps: &[(3, 3), (8, 1)] };
const HIGH: Costs<'static> = Costs { mismatch: 15, gaps: &[(1, 3), (4, 1)] };

pub(super) fn worker(costs: Costs<'_>, swap: bool) -> TwoPieceAligner {
    let gap = |(open, extend)| Gap { open, extend };
    let [a, b] = costs.gaps else { unreachable!() };
    let (a, b) = if swap { (b, a) } else { (a, b) };
    TwoPieceAligner::new(costs.mismatch, gap(*a), gap(*b)).unwrap()
}

fn check(
    a: &mut TwoPieceAligner, dag: &Dag, q: &[u8], costs: Costs<'_>, path: &Path, best: &scripts::Script,
) {
    let price = usize::try_from(best.price).ok();
    assert_eq!(a.score(q, dag), price.ok_or(Error::ScoreOverflow));
    assert_eq!(a.core.wide_len(), 2 * dag.width());
    let Some(price) = price else {
        assert_eq!(a.score_at_most(q, dag, usize::MAX), Ok(None));
        assert_eq!(a.align(q, dag), Err(Error::ScoreOverflow));
        assert_eq!(a.align_at_most(q, dag, usize::MAX), Ok(None));
        return;
    };
    let hit = a.align(q, dag).unwrap();
    assert_eq!((hit.score, &hit.query), (price, &(0..q.len())));
    assert_eq!(hit.walk, path.ids, "{costs:?} {q:?} {dag:?}");
    assert_eq!(hit.runs, best.runs(), "{costs:?} {q:?} {dag:?}");
    assert_eq!(replay_costs(q, &path.text, costs, &hit.runs), best.price);
    for k in price.saturating_sub(1)..=price.saturating_add(1) {
        assert_eq!(a.score_at_most(q, dag, k), Ok((k >= price).then_some(price)));
        assert_eq!(a.align_at_most(q, dag, k).unwrap().as_ref(), (k >= price).then_some(&hit));
    }
    if dag.width() <= 5 && q.len() <= 4 && costs.mismatch <= 15
        && costs.gaps.iter().all(|&(o, e)| o <= 8 && e <= 3)
    {
        let end = hit.walk.last().copied().unwrap_or(S);
        super::adaptive::engines(&mut a.core, crate::graph::Ends::Global, dag, q, (S, end), &hit);
    }
    for stride in 1..=q.len().max(1) {
        let other = a.core.prices.align(q, dag, price, a.core.wide(), stride);
        assert_eq!(other.unwrap().as_ref(), Some(&hit), "stride {stride}");
    }
}

fn example(g: &Input, q: &[u8], costs: Costs<'_>, price: u128, walk: &[usize], steps: &[Op]) {
    let paths = g.paths().unwrap();
    let answers = paths.iter().map(|p| scripts::priced(q, &p.text, costs)).collect::<Vec<_>>();
    let (path, best) = scripts::winner(&paths, answers.iter());
    assert_eq!(path.ids, walk);
    assert_eq!(best.steps, steps);
    assert_eq!(best.price, price);
    assert_eq!(replay_costs(q, &g.spell(walk), costs, &best.runs()), price);
    assert_eq!(paths.iter().filter_map(|p| fixed_price(q, &p.text, costs)).min(), price.try_into().ok());
    let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
    check(&mut worker(costs, false), &dag, q, costs, path, best);
    dag.reverse_incoming();
    check(&mut worker(costs, true), &dag, q, costs, path, best);
}

#[test]
fn ties_choose_the_step_and_predecessor_before_the_family() {
    // BA against AAC. The first line opens the final deletion for
    // 4+3. The other line can extend for 8+1, but it lost at C.
    // Reviving it would report I = D D, a script costing nine.
    example(&Input::chain(b"AAC"), b"BA", ZERO, 7, &[1, 2, 3], &[X, M, D]);

    // AC against GCG and ACGTG. At the last G the first line offers
    // 4+3 from 2. The second extends for 6+1 from 6 and must win.
    let mut g = Input::new(b"GCACGTG", &[
        (S, 1), (1, 2), (2, 7), (S, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, T),
    ]);
    example(&g, b"AC", ZERO, 7, &[3, 4, 5, 6, 7], &[M, M, D, D, D]);
    g.edges.reverse();
    g.nodes.reverse();
    example(&g, b"AC", ZERO, 7, &[3, 4, 5, 6, 7], &[M, M, D, D, D]);

    // GCTG and ACTTG end in extensions of different lines. At the
    // final G both cost 11. Only the predecessor ID breaks this tie.
    let mut g = Input::new(b"GCTACTTG", &[
        (S, 1), (1, 2), (2, 3), (3, 8), (S, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, T),
    ]);
    example(&g, b"AC", CROSS, 11, &[1, 2, 3, 8], &[X, M, D, D]);
    let swap = |id| match id { 3 => 7, 7 => 3, _ => id };
    for (u, v) in &mut g.edges { *u = swap(*u); *v = swap(*v); }
    example(&g, b"AC", CROSS, 11, &[4, 5, 6, 3, 8], &[M, M, D, D, D]);
}

#[test]
fn maximal_runs_change_lines_but_opposing_gaps_pay_separately() {
    for (n, price) in [0, 3, 6, 7, 8, 9].into_iter().enumerate() {
        let text = &b"ABCDE"[..n];
        example(&Input::chain(b""), text, ZERO, price, &[], &vec![I; n]);
        example(&Input::chain(text), b"", ZERO, price, &(1..=n).collect::<Vec<_>>(), &vec![D; n]);
    }
    example(&Input::chain(b"T"), b"CCC", HIGH, 11, &[1], &[I, I, I, D]);
    example(&Input::chain(b"TTT"), b"C", HIGH, 11, &[1, 2, 3], &[I, D, D, D]);
    example(&Input::chain(b"AXYZA"), b"CAA", HIGH, 11, &[1, 2, 3, 4, 5], &[I, M, D, D, D, M]);
}

#[test]
fn literal_bytes_and_limits() {
    let max = usize::MAX;
    let mixed = Costs { mismatch: max, gaps: &[(max, max), (max - 2, 1)] };
    for b in 0..=255 {
        let g = Input::chain(&[b]);
        example(&g, &[b], mixed, 0, &[1], &[M]);
        example(&g, &[!b], mixed, max as u128, &[1], &[X]);
    }
    let g = Input::chain(&[]);
    example(&g, b"AA", mixed, max as u128, &[], &[I, I]);
    example(&g, b"AAA", mixed, max as u128 + 1, &[], &[I, I, I]);
    let mut g = Input::chain(b"AC");
    g.edges.push((S, T));
    example(&g, b"AC", mixed, 0, &[1, 2], &[M, M]);
}

fn panel(through: usize) {
    let strings = (0..=4).flat_map(words).collect::<Vec<_>>();
    for costs in [ZERO, CROSS, HIGH] {
        let cache = strings.iter().map(|q| {
            strings.iter().map(|t| scripts::priced(q, t, costs)).collect::<Vec<_>>()
        }).collect::<Vec<_>>();
        assert_eq!(cache.iter().flatten().map(|s| s.examined).sum::<usize>(), 127_241);
        let mut counts = [0usize; 4];
        let mut pair = costs.aligner();
        let mut a = worker(costs, false);
        let mut b = worker(costs, true);
        for n in 0..=through {
            ordered(n, |input| {
                if input.paths().is_none() { return; }
                for labels in words(n) {
                    let g = Input::new(&labels, &input.edges);
                    let paths = g.paths().unwrap();
                    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
                    for (q, row) in strings.iter().zip(&cache) {
                        let candidates = paths.iter().map(|p| {
                            let script = &row[key(&p.text)];
                            counts[3] += script.examined;
                            script
                        });
                        let (path, best) = scripts::winner(&paths, candidates);
                        assert_eq!(g.spell(&path.ids), path.text);
                        assert_eq!(replay_costs(q, &path.text, costs, &best.runs()), best.price);
                        check(&mut a, &dag, q, costs, path, best);
                        let swapped = b.align(q, &dag).unwrap();
                        assert_eq!(swapped.walk, path.ids);
                        assert_eq!(swapped.runs, best.runs());
                        assert_eq!(swapped.score as u128, best.price);
                        if paths.len() == 1 {
                            let linear = pair.align(q, &path.text, Mode::Global).unwrap();
                            assert_eq!(linear.score as u128, best.price);
                            assert_eq!(replay_costs(q, &path.text, costs, &linear.runs), best.price);
                            counts[1] += 1;
                        }
                        counts[0] += 1;
                        counts[2] += paths.len();
                    }
                }
            });
        }
        eprintln!("global {costs:?} through {through} nodes, visits {counts:?}");
        let expected = match through {
            3 => [31_651, 465, 125_085, 3_114_029],
            4 => [1_691_267, 961, 10_561_421, 442_327_325],
            _ => unreachable!(),
        };
        assert_eq!(counts, expected);
    }
}

#[test]
fn pieces_through_three_nodes() { panel(3); }

#[test]
#[ignore = "extended two-piece panel over 5,073,801 priced instances"]
fn pieces_through_four_nodes() { panel(4); }

#[test]
fn unpriced_or_unaddressable_inputs() {
    let bad = Gap { open: usize::MAX, extend: 0 };
    let good = Gap { open: 0, extend: 1 };
    for (x, a, b) in [(0, good, good), (1, bad, good), (1, good, bad)] {
        assert!(matches!(TwoPieceAligner::new(x, a, b), Err(Error::InvalidPenalties)));
    }
    let mut a = worker(CROSS, false);
    let mut spill = Vec::new();
    for (w, h) in [(usize::MAX, 2), (isize::MAX as usize / size_of::<Cell<2>>() + 1, 1)] {
        assert!(matches!(scalar::storage(a.core.wide(), &mut spill, w, h), Err(Error::InputTooLong)));
    }
    assert_eq!((a.core.capacities().0, spill.capacity()), (0, 0));
}

#[test]
fn reductions_and_permutations_on_sparse_ids() {
    let max = usize::MAX;
    let costly = Costs { mismatch: max, gaps: &[(max - 3, 1), (1, max / 2)] };
    let mut workers = [ZERO, CROSS, HIGH, costly].map(|c| (c, worker(c, false)));
    let mut trials = 0;
    super::differential::tiny_graphs(0xae40_72bc_e8b7_0c63, 1_200, |mut g, q| {
        let (costs, a) = &mut workers[trials % 4];
        let paths = g.paths().unwrap();
        let prices = paths.iter().map(|p| scripts::priced(&q, &p.text, *costs)).collect::<Vec<_>>();
        let (path, best) = scripts::winner(&paths, prices.iter());
        let dag = Dag::new(&g.nodes, &g.edges).unwrap();
        check(a, &dag, &q, *costs, path, best);

        g.nodes.reverse();
        g.edges.reverse();
        let mut other = Dag::new(&g.nodes, &g.edges).unwrap();
        other.reverse_incoming();
        check(&mut worker(*costs, true), &other, &q, *costs, path, best);

        // A smaller opening is insufficient to win if even the first
        // byte is dearer and the slope is larger.
        for (x, o, e) in [(2, 5, 1), (1, 0, 1), (15, 2, 3), (max, max - 1, 1)] {
            let mut single = Aligner::new(x, o, e).unwrap();
            let expected = single.align(&q, &dag);
            let prefix = single.align_prefix(&q, &dag);
            let infix = single.align_infix(&q, &dag);
            for second in [(o, e), (max, max), (0, o + e)] {
                let reduced = Costs { mismatch: x, gaps: &[(o, e), second] };
                for swap in [false, true] {
                    let mut a = worker(reduced, swap);
                    assert_eq!(a.align(&q, &other), expected);
                    assert_eq!(a.align_prefix(&q, &other), prefix);
                    assert_eq!(a.align_infix(&q, &other), infix);
                    assert_eq!(a.score(&q, &other), expected.as_ref().map(|h| h.score).map_err(|&e| e));
                }
            }
        }
        trials += 1;
    });
    assert_eq!(trials, 1_200);
}

#[test]
fn losing_open_line_must_cross_joins_and_checkpoints() {
    // AC and C both reach C. At C, C alone is cheaper, but after
    // deleting the following bytes the open long line from AC wins.
    let mut g = Input::chain(b"ACGGG");
    g.edges.push((S, 2));
    example(&g, b"A", CROSS, 12, &[1, 2, 3, 4, 5], &[M, D, D, D, D]);

    let mut a = worker(CROSS, false);
    let mut text = vec![b'A'; 233];
    let mut query = text.clone();
    query.extend([b'T'; 337]);
    text.extend([b'C'; 231]);
    query.extend([b'C'; 231]);
    for (q, t, op) in [(&query, &text, I), (&text, &query, D)] {
        let g = Input::chain(t);
        let dag = Dag::new(&g.nodes, &g.edges).unwrap();
        let stride = trace::spacing::<2>(q.len(), dag.width());
        assert!(stride < q.len());
        let hit = a.align(q, &dag).unwrap();
        assert_eq!(hit.score, 345);
        assert_eq!(hit.walk, (1..=t.len()).collect::<Vec<_>>());
        assert_eq!(hit.runs.iter().map(|r| (r.op, r.len)).collect::<Vec<_>>(),
                   [(M, 233), (op, 337), (M, 231)]);
        assert_eq!(replay_costs(q, &g.spell(&hit.walk), CROSS, &hit.runs), 345);
        for stride in [1, 2, 11, 23, 233, 234, 337, q.len()] {
            let other = a.core.prices.align(q, &dag, 345, a.core.wide(), stride);
            assert_eq!(other.unwrap().as_ref(), Some(&hit));
        }
        assert_eq!(a.align_at_most(q, &dag, 344), Ok(None));
        assert_eq!(a.score(q, &dag), Ok(345));
        let (wide, packed) = a.core.capacities();
        assert!(packed > 0);
        assert!(wide * size_of::<Cell<2>>() + packed * size_of::<[u16; 5]>() <= scalar::KEEP_BYTES);
    }
    let empty = Dag::new(&[], &[(S, T)]).unwrap();
    assert_eq!(a.align(b"", &empty).unwrap().score, 0);
}

#[test]
fn a_wide_join_keeps_the_lowest_stable_id() {
    let mut g = Input::new(&[b'A'; 300], &[]);
    g.nodes.push((T - 1, b'Z'));
    for id in 1..=300 { g.edges.extend([(S, id), (id, T - 1)]); }
    g.edges.push((T - 1, T));
    g.edges.reverse();
    example(&g, b"A", CROSS, 6, &[1, T - 1], &[M, D]);
    example(&g, b"", ZERO, 6, &[1, T - 1], &[D, D]);
}
