//! Complete-script reference. No graph solver, affine states or partial
//! optima in the enumeration. Group by charged IDs across all intervals,
//! cuts, completions and requested orientations before selecting a runner-up.
use super::{
    Input, S, T,
    affine_oracle::Costs,
    differential,
    intervals::{self, Objective},
    oracle::Path,
    scripts::{self, Script},
    strands::rc,
};
use crate::{
    Op,
    affine::Gap,
    graph::{
        Alignment, Dag, FreeEnds, Placement, Strand, StrandPlacement,
        StrandPolicy::{self, *},
        batch::{Aligner, Mode, Scoring},
    },
};
use std::{cmp::Ordering, collections::BTreeMap};

struct Candidate {
    placement: StrandPlacement,
    steps: Vec<Op>,
    scripts: usize,
}

impl Candidate {
    fn compare(&self, other: &Self, local: bool) -> Ordering {
        fn order(c: &Candidate, local: bool) -> (usize, bool, usize, usize) {
            let h = &c.placement;
            let p = &h.oriented;
            let j = p.alignment.query.end;
            let minus = h.strand == Strand::Reverse;
            if local {
                (usize::MAX - h.score(), minus, j, p.end)
            } else {
                (h.score(), minus, p.end, j)
            }
        }
        fn key(c: &Candidate) -> (usize, &[usize], &[Op]) {
            let p = &c.placement.oriented;
            (p.start, &p.alignment.walk, &c.steps)
        }
        order(self, local)
            .cmp(&order(other, local))
            .then_with(|| scripts::compare(key(self), key(other)))
    }
}

fn price(steps: &[Op], costs: Costs<'_>, reward: usize) -> Option<usize> {
    let (mut credits, mut charges) = (0_u128, 0_u128);
    for run in steps.chunk_by(|a, b| a == b) {
        let n = run.len() as u128;
        match run[0] {
            Op::Match => credits += n * reward as u128,
            Op::Mismatch => charges += n * costs.mismatch as u128,
            Op::Insert | Op::Delete => {
                charges += costs
                    .gaps
                    .iter()
                    .map(|&(o, e)| o as u128 + n * e as u128)
                    .min()
                    .unwrap()
            }
        }
        // Scores are monotone inside each run. A nonpositive local
        // prefix restarts, and must not bring its walk through the reset.
        if reward != 0 && credits <= charges {
            return None;
        }
    }
    Some(
        usize::try_from(if reward == 0 {
            charges
        } else {
            credits - charges
        })
        .unwrap(),
    )
}

fn objective(mode: Mode, minus: bool) -> Objective {
    match mode {
        Mode::Global => Objective::Overlap([0; 4]),
        Mode::Infix => Objective::Infix,
        Mode::Prefix => Objective::Prefix,
        Mode::Local { reward } => Objective::Local(reward),
        Mode::Overlap(free) => {
            let mut clips = [
                free.query_prefix,
                free.query_suffix,
                free.graph_prefix,
                free.graph_suffix,
            ];
            if minus {
                clips.swap(0, 1);
            }
            Objective::Overlap(clips)
        }
    }
}

fn groups(paths: &[Path], q: &[u8], scoring: Scoring, policy: StrandPolicy) -> Vec<Candidate> {
    let local = matches!(scoring.mode, Mode::Local { .. });
    let lines = [Some(scoring.gap), scoring.second_gap]
        .into_iter()
        .flatten()
        .map(|g| (g.open, g.extend))
        .collect::<Vec<_>>();
    let costs = Costs {
        mismatch: scoring.mismatch,
        gaps: &lines,
    };
    let m = q.len();
    let mut by_walk = BTreeMap::<Vec<usize>, Candidate>::new();
    for minus in [false, true] {
        if (minus && policy == Forward) || (!minus && policy == Reverse) {
            continue;
        }
        let text = if minus { rc(q) } else { q.to_vec() };
        let mode = objective(scoring.mode, minus);
        for path in paths {
            let n = path.ids.len();
            for a in 0..=n {
                let start = path.ids[..a].last().copied().unwrap_or(S);
                for b in a..=n {
                    let ids = &path.ids[a..b];
                    let end = ids.last().copied().unwrap_or(start);
                    for i in 0..=m {
                        for j in i..=m {
                            if !mode.allows(m, n, i, j, a, b) {
                                continue;
                            }
                            scripts::enumerate(
                                &text[i..j],
                                &path.text[a..b],
                                &mut Vec::new(),
                                &mut |steps| {
                                    let Some(score) = price(steps, costs, mode.reward()) else {
                                        return;
                                    };
                                    if scoring
                                        .bound
                                        .is_some_and(|k| if local { score < k } else { score > k })
                                    {
                                        return;
                                    }
                                    let runs = Script {
                                        price: 0,
                                        steps: steps.to_vec(),
                                        examined: 0,
                                    }
                                    .runs();
                                    let hit = StrandPlacement {
                                        strand: if minus {
                                            Strand::Reverse
                                        } else {
                                            Strand::Forward
                                        },
                                        query: if minus { m - j..m - i } else { i..j },
                                        oriented: Placement {
                                            start,
                                            end,
                                            alignment: Alignment {
                                                score,
                                                query: i..j,
                                                walk: ids.to_vec(),
                                                runs,
                                            },
                                        },
                                    };
                                    let mut c = Candidate {
                                        placement: hit,
                                        steps: steps.to_vec(),
                                        scripts: 1,
                                    };
                                    if let Some(prev) = by_walk.get_mut(ids) {
                                        prev.scripts += 1;
                                        if c.compare(prev, local).is_lt() {
                                            c.scripts = prev.scripts;
                                            *prev = c;
                                        }
                                    } else {
                                        by_walk.insert(ids.to_vec(), c);
                                    }
                                },
                            );
                        }
                    }
                }
            }
        }
    }
    let mut ranked = by_walk.into_values().collect::<Vec<_>>();
    ranked.sort_by(|a, b| a.compare(b, local));
    // The zero local reset supplies an ordinary answer only if no
    // positive region exists. It is never a competing alignment.
    if local && ranked.len() > 1 {
        ranked.retain(|c| c.placement.score() > 0);
    }
    for c in &ranked {
        let minus = c.placement.strand == Strand::Reverse;
        let query = if minus { rc(q) } else { q.to_vec() };
        intervals::replay(
            &query,
            paths,
            costs,
            objective(scoring.mode, minus),
            &c.placement.oriented,
        );
    }
    ranked
}

const DEFAULT: Scoring = Scoring {
    mode: Mode::Global,
    mismatch: 2,
    gap: Gap { open: 5, extend: 1 },
    second_gap: None,
    bound: None,
};

fn check(g: &Input, q: &[u8], s: Scoring, p: StrandPolicy) -> Vec<Candidate> {
    let paths = g.paths().unwrap();
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let ranked = groups(&paths, q, s, p);
    let mut a = Aligner::new(s).unwrap();
    let primary = a.strands(p).align(q, &dag).unwrap();
    assert_eq!(
        primary.as_ref(),
        ranked.first().map(|w| &w.placement),
        "{g:?} {q:?} {s:?} {p:?}"
    );
    ranked
}

#[test]
fn complete_histories_are_not_walks() {
    let chain = Input::chain(b"AA");
    let global = check(&chain, b"A", DEFAULT, Forward);
    assert_eq!(global.len(), 1);
    assert!(global[0].scripts > 1);
    assert_eq!(global[0].steps, [Op::Delete, Op::Match]);
    let equal = Scoring {
        mode: Mode::Infix,
        second_gap: Some(DEFAULT.gap),
        bound: Some(0),
        ..DEFAULT
    };
    let infix = check(&chain, b"A", equal, Forward);
    assert_eq!(infix.len(), 2);
    assert_eq!(infix[0].placement.oriented.alignment.walk, [1]);
    assert_eq!(infix[1].placement.oriented.alignment.walk, [2]);
    let merge = Input::new(b"CCC", &[(S, 1), (S, 2), (1, 3), (2, 3), (3, T)]);
    let suffix = check(&merge, b"C", equal, Forward);
    assert_eq!(suffix.len(), 3);
    assert_eq!(suffix[2].placement.oriented.start, 1);
    assert_eq!(suffix[2].scripts, 2);
    let one = check(&Input::chain(b"ACGT"), b"ACGT", DEFAULT, Both);
    assert_eq!(one.len(), 1);
    assert!(one[0].scripts > 2);
}

#[test]
fn remove_the_whole_winning_group_and_rank_both_orientations_again() {
    let mut g = Input::new(b"ACCT", &[(S, 1), (1, 2), (1, 3), (2, 4), (3, 4), (4, T)]);
    for (label, policy, cost) in [(b'C', Both, 0), (b'G', Forward, 2), (b'G', Both, 0)] {
        g.nodes[2].1 = label;
        let result = check(&g, b"ACT", DEFAULT, policy);
        assert_eq!(result.len(), 2);
        assert_eq!(result[0].placement.oriented.alignment.walk, [1, 2, 4]);
        assert_eq!(result[1].placement.oriented.alignment.walk, [1, 3, 4]);
        assert_eq!(result[1].placement.score(), cost);
        assert_eq!(
            result[1].placement.strand == Strand::Reverse,
            label == b'G' && policy == Both
        );
    }
    for k in [1, 2] {
        let result = check(
            &g,
            b"ACT",
            Scoring {
                bound: Some(k),
                ..DEFAULT
            },
            Forward,
        );
        assert_eq!(result.len(), k);
    }
}

#[test]
fn empty_charged_walks_free_axes_and_positive_restarts() {
    let chain = Input::chain(b"AT");
    let overlap = Scoring {
        mode: Mode::Overlap(FreeEnds {
            query_prefix: 1,
            query_suffix: 1,
            graph_prefix: 2,
            graph_suffix: 2,
        }),
        ..DEFAULT
    };
    let clipped = check(&chain, b"G", overlap, Both);
    assert_eq!(clipped[0].placement.score(), 0);
    assert!(clipped[0].placement.oriented.alignment.walk.is_empty());
    assert!(clipped[0].scripts >= 4);
    let row = check(
        &chain,
        b"",
        Scoring {
            mode: Mode::Infix,
            ..DEFAULT
        },
        Forward,
    );
    assert_eq!(row[1].steps, [Op::Delete]);
    assert_eq!(row[1].placement.score(), 6);
    let local = Scoring {
        mode: Mode::Local { reward: 7 },
        ..DEFAULT
    };
    let result = check(&chain, b"A", local, Forward);
    assert_eq!(result.len(), 2);
    assert_eq!(result[1].steps, [Op::Match, Op::Delete]);
    assert_eq!(result[1].placement.score(), 1);
    assert_eq!(check(&chain, b"G", local, Forward).len(), 1);
    let weak = Scoring {
        mode: Mode::Local { reward: 2 },
        ..DEFAULT
    };
    let restart = check(&Input::chain(b"ACA"), b"AGA", weak, Forward);
    assert_eq!(restart.len(), 2);
    assert!(restart.iter().all(|c| c.steps == [Op::Match]));
}

fn panel(g: &Input, q: &[u8]) {
    for mode in [
        Mode::Global,
        Mode::Infix,
        Mode::Prefix,
        Mode::Local { reward: 3 },
        Mode::Overlap(FreeEnds {
            query_prefix: q.len().min(1),
            query_suffix: 0,
            graph_prefix: 2,
            graph_suffix: 1,
        }),
    ] {
        for policy in [Forward, Reverse, Both] {
            for (mismatch, gap, second_gap) in [
                (1, Gap { open: 0, extend: 1 }, None),
                (
                    4,
                    Gap { open: 0, extend: 3 },
                    Some(Gap { open: 4, extend: 1 }),
                ),
            ] {
                check(
                    g,
                    q,
                    Scoring {
                        mode,
                        mismatch,
                        gap,
                        second_gap,
                        bound: None,
                    },
                    policy,
                );
            }
        }
    }
}

#[test]
fn ranked_groups_agree_with_the_existing_primary_on_sparse_inputs() {
    differential::tiny_graphs(
        0x31eab5,
        if cfg!(debug_assertions) { 20 } else { 100 },
        |mut g, mut q| {
            for (_, b) in &mut g.nodes {
                *b = b"ATGc\0"[*b as usize % 5];
            }
            for b in &mut q {
                *b = b"ATGCc"[*b as usize % 5];
            }
            panel(&g, &q);
        },
    );
}
