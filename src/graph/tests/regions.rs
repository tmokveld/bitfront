//! The graph selector and the production engines share no transition code.

use super::affine_oracle::Costs;
use super::exhaustive::{key, ordered, words};
use super::intervals::{self, Objective, Objective::*};
use super::{Aligner, Dag, Error, Input, S, T, adaptive, pieces, scripts};
use crate::affine::Mode;
use crate::graph::{Ends, Placement, TwoPieceAligner};
use crate::CigarFormat;

const CROSS: Costs<'static> = Costs { mismatch: 4, gaps: &[(0, 3), (4, 1)] };

// All complete paths, legal intervals and scripts. Keep just one
// canonical script per pair of strings, independent of the graph.
pub(super) fn panel(
    through: usize, costs: Costs<'_>, objective: Objective,
    mut check: impl FnMut(&Dag, &[u8], Objective, &Placement),
) {
    let strings = (0..=4).flat_map(words).collect::<Vec<_>>();
    let cache = strings.iter().map(|x| {
        strings.iter().map(|y| scripts::scored(x, y, costs, objective.reward())).collect::<Vec<_>>()
    }).collect::<Vec<_>>();
    assert_eq!(cache.iter().flatten().map(|s| s.examined).sum::<usize>(), 127_241);
    let mut count = 0;
    for n in 0..=through {
        ordered(n, |input| {
            if input.paths().is_none() { return; }
            for labels in words(n) {
                let g = Input::new(&labels, &input.edges);
                let paths = g.paths().unwrap();
                let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
                dag.reverse_incoming();
                for q in &strings {
                    let mode = match objective {
                        Overlap([a, b, c, d]) => Overlap([a.min(q.len()), b.min(q.len()), c, d]),
                        other => other,
                    };
                    let want = intervals::select(q, &paths, mode, |x, y| &cache[key(x)][key(y)]).unwrap();
                    intervals::replay(q, &paths, costs, mode, &want);
                    check(&dag, q, mode, &want);
                    count += 1;
                }
            }
        });
    }
    eprintln!("{objective:?} {costs:?} through {through} nodes, {count} instances");
    assert_eq!(count, [31, 155, 1395, 31_651, 1_691_267][through]);
}

fn placements(a: &mut TwoPieceAligner, dag: &Dag, q: &[u8], mode: Objective, want: Option<&Placement>) {
    let score = want.map(|w| w.alignment.score);
    let (got, hit, ends) = match mode {
        Prefix => (a.score_prefix(q, dag), a.align_prefix(q, dag), Ends::Prefix),
        Infix => (a.score_infix(q, dag), a.align_infix(q, dag), Ends::Infix),
        _ => unreachable!(),
    };
    assert_eq!(got, score.ok_or(Error::ScoreOverflow));
    assert_eq!(hit.as_ref(), want.ok_or(&Error::ScoreOverflow));
    let p = score.unwrap_or(usize::MAX);
    for k in p.saturating_sub(1)..=p.saturating_add(1) {
        let (got, hit) = match mode {
            Prefix => (a.score_prefix_at_most(q, dag, k), a.align_prefix_at_most(q, dag, k)),
            Infix => (a.score_infix_at_most(q, dag, k), a.align_infix_at_most(q, dag, k)),
            _ => unreachable!(),
        };
        assert_eq!(got, Ok(score.filter(|&s| s <= k)));
        assert_eq!(hit.unwrap().as_ref(), want.filter(|w| w.alignment.score <= k));
    }
    if let Some(w) = want && p < 200 && a.core.prices.mismatch <= 15 {
        adaptive::engines(&mut a.core, ends, dag, q, (w.start, w.end), &w.alignment);
    }
}

fn two_lines(through: usize) {
    for mode in [Prefix, Infix] {
        let mut a = pieces::worker(CROSS, false);
        let mut b = pieces::worker(CROSS, true);
        panel(through, CROSS, mode, |dag, q, mode, want| {
            placements(&mut a, dag, q, mode, Some(want));
            let other = if matches!(mode, Prefix) { b.align_prefix(q, dag) } else { b.align_infix(q, dag) };
            assert_eq!(other.as_ref(), Ok(want));
        });
    }
}

#[test]
fn two_piece_intervals() { two_lines(if cfg!(debug_assertions) { 2 } else { 3 }); }

#[test]
#[ignore = "extended prefix and infix panel over 3,382,534 priced instances"]
fn two_piece_intervals_through_four_nodes() { two_lines(4); }

#[test]
fn cheaper_long_run_changes_the_branch() {
    // ABCD versus ABYxYxYCD. With 3k, three mismatches beat
    // inserting five bytes. The second line reverses the preference.
    let mut g = Input::chain(b"ABYxYxYCD");
    g.edges.push((2, 8));
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let q = b"ABxxxxxCD";
    let mut one = Aligner::new(4, 0, 3).unwrap();
    for mode in [Prefix, Infix] {
        let single = if matches!(mode, Prefix) { one.align_prefix(q, &dag) } else { one.align_infix(q, &dag) }.unwrap();
        assert_eq!(single.alignment.score, 12);
        assert_eq!(single.alignment.walk, [1, 2, 3, 4, 5, 6, 7, 8, 9]);
        let hit = super::whole::Reference::new(&g).region(q, mode, CROSS);
        assert_eq!(hit.alignment.score, 9);
        assert_eq!(hit.alignment.walk, [1, 2, 8, 9]);
        placements(&mut pieces::worker(CROSS, false), &dag, q, mode, Some(&hit));
    }
}

#[test]
fn two_line_worked_intervals_and_pairwise_scores() {
    let q = b"ABxxxxxCD";
    let costs = Costs { mismatch: 15, ..CROSS };
    for (text, mode, linear, start) in [
        (&b"ABCDZZ"[..], Prefix, Mode::Prefix, S), (b"ZZABCDZZ", Infix, Mode::Infix, 2),
    ] {
        let g = Input::chain(text);
        let dag = Dag::new(&g.nodes, &g.edges).unwrap();
        let want = super::whole::Reference::new(&g).region(q, mode, costs);
        assert_eq!((want.start, want.end, want.alignment.score), (start, start + 4, 9));
        intervals::replay(q, &g.paths().unwrap(), costs, mode, &want);
        let spelling: Vec<u8> = want.alignment.walk.iter().map(|&id| text[id - 1]).collect();
        assert_eq!(spelling, b"ABCD");
        assert_eq!(want.cigar(CigarFormat::Extended).to_string(), "2=5I2=");
        assert_eq!(costs.aligner().score(q, text, linear), Ok(9));
        for swap in [false, true] {
            placements(&mut pieces::worker(costs, swap), &dag, q, mode, Some(&want));
        }
    }
}

#[test]
fn two_line_limits_empty_walks_and_sparse_ties() {
    let max = usize::MAX;
    let costs = Costs { mismatch: max, gaps: &[(max, max), (max - 2, 1)] };
    for swap in [false, true] {
        let mut a = pieces::worker(costs, swap);
        for g in [Input::chain(b""), Input {
            nodes: vec![(T - 1, b'A'), (6, b'A')], edges: vec![(S, T - 1), (T - 1, 6), (6, T), (S, T)],
        }] {
            let paths = g.paths().unwrap();
            let dag = Dag::new(&g.nodes, &g.edges).unwrap();
            for q in [b"BBB".as_slice(), b"BB", b"A", b"", b"AB"] {
                for mode in [Prefix, Infix] {
                    let want = intervals::tiny(q, &paths, costs, mode);
                    placements(&mut a, &dag, q, mode, want.as_ref());
                }
            }
        }
    }
}
