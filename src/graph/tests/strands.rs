//! Independent strand oracle. Tiny inputs enumerate legal intervals and
//! complete scripts on raw paths. The larger reference tries whole gaps.
use super::{
    Input, S, T,
    affine_oracle::Costs,
    differential, exhaustive,
    intervals::{self, Objective},
    whole::Reference,
};
use crate::{
    affine::Gap,
    graph::{
        Dag, FreeEnds, Placement, Strand,
        StrandOutcome::{Miss, NotRequested, Score},
        StrandPolicy::{Both, Forward, Reverse},
        StrandScore,
        batch::{Aligner, Mode, Request, Scoring},
        io::Target,
    },
};

// Independent table, with no search helpers or production strand mapping.
pub(super) fn rc(q: &[u8]) -> Vec<u8> {
    let codes = b"ACGTRYSWKMBDHVNacgtryswkmbdhvn";
    let other = b"TGCAYRSWMKVHDBNtgcayrswmkvhdbn";
    q.iter()
        .rev()
        .map(|b| other[codes.iter().position(|x| x == b).unwrap()])
        .collect()
}

fn scenario(
    target: &Target,
    q: &[u8],
    prices: Costs<'_>,
    solve: impl Fn(&[u8], Objective) -> Placement,
) {
    let reverse = rc(q);
    let (qp, qs, gp, gs) = (q.len().min(2), q.len() / 3, 1, 3);
    let caps = |query_prefix, query_suffix| {
        Mode::Overlap(FreeEnds {
            query_prefix,
            query_suffix,
            graph_prefix: gp,
            graph_suffix: gs,
        })
    };
    for (mode, forward_mode, reverse_mode) in [
        (
            Mode::Global,
            Objective::Overlap([0; 4]),
            Objective::Overlap([0; 4]),
        ),
        (Mode::Prefix, Objective::Prefix, Objective::Prefix),
        (Mode::Infix, Objective::Infix, Objective::Infix),
        (
            caps(qp, qs),
            Objective::Overlap([qp, qs, gp, gs]),
            Objective::Overlap([qs, qp, gp, gs]),
        ),
        (
            Mode::Local { reward: 3 },
            Objective::Local(3),
            Objective::Local(3),
        ),
    ] {
        let f = solve(q, forward_mode);
        let r = solve(&reverse, reverse_mode);
        let local = forward_mode.reward() != 0;
        let key = |p: &Placement| {
            if local {
                usize::MAX - p.alignment.score
            } else {
                p.alignment.score
            }
        };
        let reverse_wins = key(&r) < key(&f);
        let gap = |(open, extend)| Gap { open, extend };
        let scoring = Scoring {
            mode,
            mismatch: prices.mismatch,
            gap: gap(prices.gaps[0]),
            second_gap: prices.gaps.get(1).copied().map(gap),
            bound: Some(1),
        };
        let mut a = Aligner::new(scoring).unwrap();
        for policy in [Forward, Reverse, Both] {
            let minus = policy == Reverse || (policy == Both && reverse_wins);
            let (expected, strand) = if minus {
                (&r, Strand::Reverse)
            } else {
                (&f, Strand::Forward)
            };
            let value = expected.alignment.score;
            let range = &expected.alignment.query;
            let original = if minus {
                q.len() - range.end..q.len() - range.start
            } else {
                range.clone()
            };
            for bound in [
                None,
                Some(0),
                value.checked_sub(1),
                Some(value),
                value.checked_add(1),
                Some(usize::MAX),
            ] {
                let input = Request::new(q, bound);
                let ok = bound.is_none_or(|k| if local { value >= k } else { value <= k });
                let want = ok.then_some(StrandScore {
                    strand,
                    score: value,
                });
                assert_eq!(
                    a.strands(policy).score(input, target.dag()),
                    Ok(want),
                    "{q:?} {scoring:?} {policy:?} {bound:?}"
                );
                let got = a.strands(policy).align(input, target.dag()).unwrap();
                let mut view = a.strands(policy).evidence();
                let (winner, evidence) = view.score(input, target.dag()).unwrap().into_parts();
                assert_eq!(winner, want);
                let detailed = view.align(input, target.dag()).unwrap();
                assert_eq!(detailed.evidence(), evidence);
                assert_eq!(detailed.winner(), got.as_ref());
                assert_eq!(evidence.policy(), policy);
                let outcome = |p: &Placement, omitted| {
                    let score = p.alignment.score;
                    if omitted {
                        NotRequested
                    } else if bound.is_none_or(|k| if local { score >= k } else { score <= k }) {
                        Score(score)
                    } else {
                        Miss
                    }
                };
                let plus = outcome(&f, policy == Reverse);
                let neg = outcome(&r, policy == Forward);
                assert_eq!((evidence.forward(), evidence.reverse()), (plus, neg));
                let tied = (ok && policy == Both).then_some(key(&f) == key(&r));
                assert_eq!(evidence.tied(), tied);
                assert_eq!(
                    evidence.margin(),
                    match (plus, neg) {
                        (Score(_), Score(_)) => Some(key(&f).abs_diff(key(&r))),
                        _ => None,
                    }
                );
                assert_eq!(got.is_some(), ok);
                if let Some(got) = got {
                    assert_eq!(got.strand, strand);
                    assert_eq!(got.query, original);
                    assert_eq!(
                        &got.oriented, expected,
                        "{q:?} {scoring:?} {policy:?} {bound:?}"
                    );
                    if bound.is_none() {
                        let slice = &q[original.clone()];
                        let bytes = if minus { rc(slice) } else { slice.to_vec() };
                        assert_eq!(&*got.oriented_slice(q).unwrap(), bytes.as_slice());
                        target.replay_stranded(q, &got).unwrap();
                    }
                }
            }
        }
        // Reverse-complementing the input and swapping allowances exchanges
        // the two solves. On ties the other original walk is now forward.
        let swapped = if matches!(mode, Mode::Overlap(_)) {
            caps(qs, qp)
        } else {
            mode
        };
        let mut other = Aligner::new(Scoring {
            mode: swapped,
            bound: None,
            ..scoring
        })
        .unwrap();
        let hit = other
            .strands(Both)
            .align(&reverse, target.dag())
            .unwrap()
            .unwrap();
        if key(&r) <= key(&f) {
            assert_eq!(hit.strand, Strand::Forward);
            assert_eq!(hit.oriented, r);
        } else {
            assert_eq!(hit.strand, Strand::Reverse);
            assert_eq!(hit.oriented, f);
        }
    }
}

fn prices() -> [Costs<'static>; 2] {
    [
        Costs {
            mismatch: 2,
            gaps: &[(5, 1)],
        },
        Costs {
            mismatch: 4,
            gaps: &[(0, 3), (4, 1)],
        },
    ]
}

fn tiny(g: &Input, q: &[u8]) {
    let paths = g.paths().unwrap();
    let target = Target::from(Dag::new(&g.nodes, &g.edges).unwrap());
    for costs in prices() {
        scenario(&target, q, costs, |text, mode| {
            let best = intervals::tiny(text, &paths, costs, mode).unwrap();
            intervals::replay(text, &paths, costs, mode, &best);
            best
        });
    }
}

fn exhaustive_panel(nodes: usize) -> usize {
    let words = |n| {
        exhaustive::words(n).map(|mut s| {
            for b in &mut s {
                if *b == b'C' {
                    *b = b'T';
                }
            }
            s
        })
    };
    let queries = (0..=3).flat_map(words).collect::<Vec<_>>();
    let mut cases = 0;
    for n in 0..=nodes {
        exhaustive::ordered(n, |topology| {
            if topology.paths().is_none() {
                return;
            }
            for labels in words(n) {
                let g = Input::new(&labels, &topology.edges);
                for q in &queries {
                    tiny(&g, q);
                    cases += 1;
                }
            }
        });
    }
    cases
}

#[test]
fn every_short_query_and_graph_through_two_vertices() {
    assert_eq!(exhaustive_panel(2), 675);
}

#[test]
#[ignore = "all labelled three-vertex DAGs with full scripts and threshold neighbors"]
fn extended_strands() {
    assert_eq!(exhaustive_panel(3), 15315);
}

#[test]
fn seeded_sparse_branches_and_unrestricted_target_labels() {
    differential::tiny_graphs(
        0xbbf76543,
        if cfg!(debug_assertions) { 24 } else { 120 },
        |mut g, mut q| {
            for (_, b) in &mut g.nodes {
                *b = b"AGTCNatRY\0\xff"[*b as usize % 11];
            }
            for b in &mut q {
                *b = b"ATGCRYKBVDHSWNMacgt"[*b as usize % 19];
            }
            tiny(&g, &q);
        },
    );
}

#[test]
fn whole_gap_reference_across_strips_repeats_and_skewed_lengths() {
    let mut state = 197u64;
    let mut next = || {
        state = state * 16807 % 2147483647;
        state as usize
    };
    for (n, m) in [(16, 25), (25, 31), (33, 64), (4, 129), (65, 7), (36, 68)] {
        let mut g = Input {
            nodes: Vec::new(),
            edges: Vec::new(),
        };
        let id = |i| if i == 0 { S } else { T - 71 * i };
        let alphabet = if m == 64 { &b"AA"[..] } else { b"TACGRNacgt" };
        for i in 1..=n {
            g.nodes.push((id(i), alphabet[next() % alphabet.len()]));
            g.edges.push((id(i - 1), id(i)));
            if i >= 2 && next() % 3 == 0 {
                g.edges.push((id(next() % (i - 1)), id(i)));
            }
        }
        g.edges.push((id(n), T));
        g.edges.push((id(n / 2), T));
        g.nodes.reverse();
        let reference = Reference::new(&g);
        let target = Target::from(Dag::new(&g.nodes, &g.edges).unwrap());
        let q = (0..m)
            .map(|_| alphabet[next() % alphabet.len()])
            .collect::<Vec<_>>();
        for costs in prices() {
            scenario(&target, &q, costs, |text, mode| {
                reference.region(text, mode, costs)
            });
        }
    }
}
