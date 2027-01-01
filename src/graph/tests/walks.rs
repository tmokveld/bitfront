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

fn forced(
    dag: &Dag,
    q: &[u8],
    s: Scoring,
    p: StrandPolicy,
    winner: &StrandPlacement,
    stride: usize,
    compact: bool,
) -> Option<StrandPlacement> {
    use crate::graph::{Prices, alternative::Exclusion, strand::Reverse as Select};
    let excluded = Exclusion::new(dag, &winner.oriented.alignment.walk, s.mode).unwrap();
    let band = compact.then(|| {
        let k = s.bound.unwrap();
        let b = s.second_gap.unwrap_or(s.gap);
        let prices = Prices::new(s.mismatch, [s.gap, b]).unwrap();
        excluded.band(prices, q.len(), k).unwrap()
    });
    Select::default()
        .select(
            p,
            s.mode,
            q,
            |mode, bytes| {
                Ok(match s.second_gap {
                    Some(b) => excluded.with_stride(
                        Prices::new(s.mismatch, [s.gap, b])?,
                        mode,
                        bytes,
                        s.bound,
                        band,
                        stride,
                    )?,
                    None => excluded.with_stride(
                        Prices::new(s.mismatch, [s.gap])?,
                        mode,
                        bytes,
                        s.bound,
                        band,
                        stride,
                    )?,
                })
            },
            |p| p.alignment.score,
        )
        .unwrap()
        .map(|(strand, hit)| StrandPlacement::new(strand, q.len(), hit))
}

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
    use crate::graph::{StrandScore, WalkOutcome};
    let expected = ranked.get(1).map(|c| &c.placement);
    let ordinary = a.strands(p).alternatives().align(q, &dag).unwrap();
    assert!(ordinary.strands().is_none());
    let paired = a
        .strands(p)
        .evidence()
        .alternatives()
        .align(q, &dag)
        .unwrap();
    assert_eq!(ordinary.walks(), paired.walks());
    assert_eq!(
        paired.strands(),
        Some(a.strands(p).evidence().score(q, &dag).unwrap().evidence())
    );
    for result in [&ordinary, &paired] {
        assert_eq!(result.winner(), primary.as_ref());
        assert_eq!(
            result.alternative(),
            expected,
            "{g:?} {q:?} {s:?} {p:?} primary={primary:?}"
        );
    }
    let comparison = ordinary.walks();
    assert_eq!(comparison.policy(), p);
    assert_eq!(comparison.winner(), paired.strands().unwrap().winner());
    let outcome = match (primary.as_ref(), expected) {
        (None, _) => WalkOutcome::NoHit,
        (_, Some(hit)) => WalkOutcome::Hit(StrandScore {
            strand: hit.strand,
            score: hit.score(),
        }),
        _ if s.bound.is_some() => WalkOutcome::Miss,
        _ => WalkOutcome::Absent,
    };
    assert_eq!(comparison.outcome(), outcome);
    assert_eq!(
        comparison.tied(),
        primary
            .as_ref()
            .map(|h| expected.is_some_and(|other| h.score() == other.score()))
    );
    assert_eq!(
        comparison.margin(),
        expected.map(|h| h.score().abs_diff(primary.as_ref().unwrap().score()))
    );
    if let Some(hit) = primary.as_ref() {
        // Force a seam at every query row, including on inputs eligible
        // for the unique global walk or zero local shortcut.
        assert_eq!(forced(&dag, q, s, p, hit, 1, false).as_ref(), expected);
        if s.mode == Mode::Global {
            let k = expected.unwrap_or(hit).score();
            for limit in hit.score().max(k.saturating_sub(1))..=k {
                let bounded = Scoring {
                    bound: Some(limit),
                    ..s
                };
                assert_eq!(
                    forced(&dag, q, bounded, p, hit, 1, true).as_ref(),
                    expected.filter(|other| other.score() <= limit)
                );
            }
        }
    }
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

fn exhaustive_groups(nodes: usize) -> usize {
    use super::exhaustive;
    let words = |n| {
        exhaustive::words(n).map(|mut q| {
            for b in &mut q {
                if *b == b'C' {
                    *b = b'T';
                }
            }
            q
        })
    };
    let queries = (0..=3).flat_map(words).collect::<Vec<_>>();
    let mut count = 0;
    for n in 0..=nodes {
        exhaustive::ordered(n, |topology| {
            if topology.paths().is_none() {
                return;
            }
            for labels in words(n) {
                let g = Input::new(&labels, &topology.edges);
                for q in &queries {
                    panel(&g, q);
                    count += 1;
                }
            }
        });
    }
    count
}

#[test]
fn all_short_walk_groups() {
    assert_eq!(exhaustive_groups(2), 675);
}

#[test]
#[ignore = "all labelled three-vertex DAGs and short queries, with complete scripts"]
fn extended_walk_groups() {
    assert_eq!(exhaustive_groups(3), 15315);
}

#[test]
fn compact_global_rows_match_full_history_at_both_edges_and_across_seams() {
    let mut seed = 974309_u64;
    let mut next = || {
        seed = seed * 16807 % 2147483647;
        seed as usize
    };
    let ncases = if cfg!(debug_assertions) { 7 } else { 42 };
    for j in 0..ncases {
        let n = [31, 32, 63, 64, 65, 255, 256][j % 7];
        let letters: &[u8] = if j % 3 == 0 { b"AA" } else { b"AGTCCtN" };
        let mut q = (0..n)
            .map(|_| letters[next() % letters.len()])
            .collect::<Vec<_>>();
        let mut g = Input::chain(&q);
        for at in [2, n / 2, n - 1] {
            let id = g.nodes.len() + 1;
            g.nodes.push((id, letters[next() % letters.len()]));
            g.edges.extend([(at - 1, id), (id, at + 1)]);
        }
        // Predecessors on either side of the window, including
        // a legal empty spelling and reconvergence near the sink.
        g.edges.extend([(S, T), (S, n / 2), (1, n), (n / 2, T)]);
        let sparse = |v| if v == S || v == T { v } else { T - 103 * v };
        for (id, _) in &mut g.nodes {
            *id = sparse(*id);
        }
        for (a, b) in &mut g.edges {
            (*a, *b) = (sparse(*a), sparse(*b));
        }
        g.nodes.reverse();
        let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
        dag.reverse_incoming();
        let gap = 1 + next() % 12;
        match j % 6 {
            0 => (),
            1 => q.resize(n + gap, b'G'),
            2 => q
                .splice(0..0, std::iter::repeat_n(b'C', gap))
                .for_each(drop),
            3 => q.truncate(n - gap),
            4 => drop(q.drain(0..gap)),
            _ => drop(q.drain(n / 2..n / 2 + gap)),
        }
        let policy = [Both, Forward, Reverse, Both][j % 4];
        if policy == Reverse || (policy == Both && j % 5 == 0) {
            q = rc(&q);
        }
        let low = Gap { open: 0, extend: 3 };
        let high = Gap { open: 5, extend: 1 };
        let (gap, second_gap) = match (j / 2) % 4 {
            0 => (high, None),
            1 => (low, Some(high)),
            2 => (high, Some(low)),
            _ => (low, Some(low)),
        };
        let s = Scoring {
            gap,
            second_gap,
            ..DEFAULT
        };
        let mut a = Aligner::new(s).unwrap();
        let winner = a.strands(policy).align(&q, &dag).unwrap().unwrap();
        let full = forced(&dag, &q, s, policy, &winner, q.len(), false).unwrap();
        let got = a.strands(policy).alternatives().align(&q, &dag).unwrap();
        assert_eq!(got.winner(), Some(&winner));
        assert_eq!(got.alternative(), Some(&full));
        for k in [winner.score(), full.score(), full.score() + 8] {
            let bounded = Scoring {
                bound: Some(k),
                ..s
            };
            let stride = [1, 3, 16, q.len()][next() % 4];
            assert_eq!(
                forced(&dag, &q, bounded, policy, &winner, stride, true).as_ref(),
                (full.score() <= k).then_some(&full),
                "case {j} limit {k} stride {stride}"
            );
        }
    }
}

// Larger, skewed inputs. Enumerate complete spellings, solve each one
// with the whole-run reference and rank their complete backward keys.
// A fixed spelling has a single predecessor at each charged byte.
#[test]
fn whole_runs_on_long_sparse_branches_and_across_checkpoints() {
    use super::whole::Reference;
    let mut seed = 851729_u64;
    let mut next = || {
        seed = seed * 16807 % 2147483647;
        seed as usize
    };
    for (n, m) in [
        (7, 151),
        (136, 6),
        (31, 32),
        (64, 65),
        (104, 2),
        (34, 87),
        (133, 129),
    ] {
        let alphabet: &[u8] = if m == 65 { b"AA" } else { b"AGCCTtN" };
        let mut g = Input::chain(
            &(0..n)
                .map(|_| alphabet[next() % alphabet.len()])
                .collect::<Vec<_>>(),
        );
        g.edges.extend([(1, n / 2), (2, n - 1), (n / 2, T)]);
        let id = |v| if v == T || v == S { v } else { T - v * 101 };
        for vertex in &mut g.nodes {
            vertex.0 = id(vertex.0);
        }
        for edge in &mut g.edges {
            *edge = (id(edge.0), id(edge.1));
        }
        g.nodes.reverse();
        g.edges.reverse();
        let paths = g.paths().unwrap();
        let mut d = Dag::new(&g.nodes, &g.edges).unwrap();
        d.reverse_incoming();
        let q = (0..m)
            .map(|_| alphabet[next() % alphabet.len()])
            .collect::<Vec<_>>();
        let costs = Costs {
            mismatch: 7,
            gaps: &[(0, 3), (4, 1)],
        };
        let s = Scoring {
            mismatch: 7,
            gap: Gap { open: 0, extend: 3 },
            second_gap: Some(Gap { open: 4, extend: 1 }),
            ..DEFAULT
        };
        let mut a = Aligner::new(s).unwrap();
        let mut options = Vec::new();
        for path in &paths {
            let fixed = Reference::new(&Input::chain(&path.text));
            for strand in [Strand::Reverse, Strand::Forward] {
                let bytes = if strand == Strand::Reverse {
                    rc(&q)
                } else {
                    q.clone()
                };
                let mut oriented = fixed.region(&bytes, Objective::Overlap([0; 4]), costs);
                oriented.alignment.walk.clone_from(&path.ids);
                oriented.end = *path.ids.last().unwrap();
                intervals::replay(&bytes, &paths, costs, Objective::Overlap([0; 4]), &oriented);
                let steps = oriented
                    .alignment
                    .runs
                    .iter()
                    .flat_map(|run| std::iter::repeat_n(run.op, run.len))
                    .collect();
                options.push(Candidate {
                    placement: StrandPlacement {
                        strand,
                        query: 0..m,
                        oriented,
                    },
                    steps,
                    scripts: 1,
                });
            }
        }
        options.sort_by(|a, b| a.compare(b, false));
        let best = &options[0].placement;
        let second = &options
            .iter()
            .find(|x| x.placement.oriented.alignment.walk != best.oriented.alignment.walk)
            .unwrap()
            .placement;
        let answer = a.strands(Both).alternatives().align(&q, &d).unwrap();
        assert_eq!(answer.winner(), Some(best));
        assert_eq!(answer.alternative(), Some(second));
        for stride in [1, 3, 19, m] {
            assert_eq!(
                forced(&d, &q, s, Both, best, stride, false).as_ref(),
                Some(second)
            );
        }
        for mode in [
            Mode::Infix,
            Mode::Prefix,
            Mode::Overlap(FreeEnds {
                query_prefix: m / 2,
                query_suffix: m / 3,
                graph_prefix: 2,
                graph_suffix: n / 4,
            }),
            Mode::Local { reward: 4 },
        ] {
            let s = Scoring { mode, ..s };
            let mut worker = Aligner::new(s).unwrap();
            let hit = worker.strands(Both).alternatives().align(&q, &d).unwrap();
            for stride in [1, 7, m] {
                assert_eq!(
                    forced(&d, &q, s, Both, hit.winner().unwrap(), stride, false).as_ref(),
                    hit.alternative()
                );
            }
            if let Some(alt) = hit.alternative() {
                let reverse = alt.strand == Strand::Reverse;
                let bytes = if reverse { rc(&q) } else { q.clone() };
                intervals::replay(
                    &bytes,
                    &paths,
                    costs,
                    objective(mode, reverse),
                    &alt.oriented,
                );
            }
        }
    }
}
