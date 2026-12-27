//! Independent two-line prices on complete walks. Exhaust the scripts
//! before choosing a family for any run, even one spanning a branch.

use super::affine_oracle::Costs;
use super::exhaustive::{key, ordered, words};
use super::oracle::{fixed_price, replay_costs};
use super::{D, I, Input, M, Op, S, T, X, scripts};
use crate::affine::Mode;

const ZERO: Costs<'static> = Costs { mismatch: 4, gaps: &[(0, 3), (4, 1)] };
const CROSS: Costs<'static> = Costs { mismatch: 2, gaps: &[(3, 3), (8, 1)] };
const HIGH: Costs<'static> = Costs { mismatch: 15, gaps: &[(1, 3), (4, 1)] };

fn example(g: &Input, q: &[u8], costs: Costs<'_>, price: u128, walk: &[usize], steps: &[Op]) {
    let paths = g.paths().unwrap();
    let answers = paths.iter().map(|p| scripts::priced(q, &p.text, costs)).collect::<Vec<_>>();
    let (path, best) = scripts::winner(&paths, answers.iter());
    assert_eq!(path.ids, walk);
    assert_eq!(best.steps, steps);
    assert_eq!(best.price, price);
    assert_eq!(replay_costs(q, &g.spell(walk), costs, &best.runs()), price);
    assert_eq!(paths.iter().filter_map(|p| fixed_price(q, &p.text, costs)).min(), price.try_into().ok());
}

#[test]
fn ties_choose_the_step_and_predecessor_before_the_family() {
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
        for n in 0..=through {
            ordered(n, |input| {
                if input.paths().is_none() { return; }
                for labels in words(n) {
                    let g = Input::new(&labels, &input.edges);
                    let paths = g.paths().unwrap();
                    for (q, row) in strings.iter().zip(&cache) {
                        let candidates = paths.iter().map(|p| {
                            let script = &row[key(&p.text)];
                            counts[3] += script.examined;
                            script
                        });
                        let (path, best) = scripts::winner(&paths, candidates);
                        assert_eq!(g.spell(&path.ids), path.text);
                        assert_eq!(replay_costs(q, &path.text, costs, &best.runs()), best.price);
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
