use super::{
    Input, S, T,
    affine_oracle::Costs,
    intervals::{self, Objective},
};
use crate::{
    affine::Gap,
    graph::{
        Dag, FreeEnds,
        batch::{Aligner, Mode, Request, Scoring},
    },
};

#[test]
fn scripts_and_walks_across_all_modes_and_thresholds() {
    let g = Input {
        nodes: vec![(T - 1, b'A'), (42, b'A'), (98, 0), (2, 255)],
        edges: vec![
            (S, T - 1),
            (S, 42),
            (S, T),
            (42, 98),
            (T - 1, 98),
            (98, T),
            (98, 2),
            (2, T),
            (S, 2),
        ],
    };
    let paths = g.paths().unwrap();
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let queries: &[&[u8]] = &[
        b"A\0", b"A\0\xff", b"\0", b"\xffA", b"", b"X", b"A\0", b"X\0A",
    ];
    for lines in [1, 2] {
        let prices = Costs {
            mismatch: 4,
            gaps: &[(0, 3), (3, 1)][..lines],
        };
        for (mode, objective) in [
            (Mode::Global, Objective::Overlap([0; 4])),
            (Mode::Prefix, Objective::Prefix),
            (Mode::Infix, Objective::Infix),
            (
                Mode::Overlap(FreeEnds {
                    graph_prefix: 1,
                    graph_suffix: 2,
                    ..Default::default()
                }),
                Objective::Overlap([0, 0, 1, 2]),
            ),
            (Mode::Local { reward: 3 }, Objective::Local(3)),
        ] {
            let mut batch = Aligner::new(Scoring {
                mode,
                gap: Gap { open: 0, extend: 3 },
                mismatch: 4,
                second_gap: (lines == 2).then_some(Gap { open: 3, extend: 1 }),
                bound: Some(9),
            })
            .unwrap();
            let mut requests = Vec::new();
            let mut expected = Vec::new();
            for &q in queries {
                let exact = intervals::tiny(q, &paths, prices, objective).unwrap();
                let value = exact.alignment.score;
                for bound in [
                    None,
                    Some(0),
                    value.checked_sub(1),
                    Some(value),
                    Some(value + 1),
                    Some(usize::MAX),
                ] {
                    requests.push(Request::new(q, bound));
                    expected.push(bound.is_none_or(|k| {
                        if objective.reward() > 0 {
                            value >= k
                        } else {
                            value <= k
                        }
                    }));
                }
            }
            let scores = batch.score_batch(&requests, &dag);
            for (i, hit) in batch.alignments_against(&requests, &dag).enumerate() {
                let q = requests[i].query;
                let hit = hit.unwrap();
                assert_eq!(hit.is_some(), expected[i]);
                assert_eq!(scores[i], Ok(hit.as_ref().map(|p| p.alignment.score)));
                if let Some(hit) = hit {
                    intervals::replay(q, &paths, prices, objective, &hit);
                    assert_eq!(Some(hit), intervals::tiny(q, &paths, prices, objective));
                }
            }
        }
    }
}
