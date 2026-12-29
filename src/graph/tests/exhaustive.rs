use super::oracle::{Input, S, T, replay};
use super::{Aligner, Dag, MODELS, scoring, scripts, traceback};
use crate::affine;

const TOPOLOGIES: [usize; 5] = [1, 2, 10, 122, 3346];
const INSTANCES: [usize; 5] = [31, 124, 1240, 30256, 1659616];

// All subsets of forward edges in S, 1, ..., n, T. The direct edge is
// optional even for n=0 (in which case omitting it makes the graph invalid).
pub(in crate::graph) fn ordered(n: usize, mut visit: impl FnMut(&Input)) {
    let vertices = [S].into_iter().chain(1..=n).chain([T]).collect::<Vec<_>>();
    let mut possible = Vec::new();
    for &a in &vertices {
        for &b in &vertices {
            if a < b { possible.push((a, b)); }
        }
    }
    for mask in 0..1usize << possible.len() {
        let mut g = Input::new(&vec![0; n], &[]);
        for (bit, &edge) in possible.iter().enumerate() {
            if mask & (1 << bit) != 0 { g.edges.push(edge); }
        }
        visit(&g);
    }
}

// Independently of the recursive enumerator, each subset of byte nodes
// proposes exactly one walk in this order. Test every adjacent edge.
fn subsets(g: &Input) -> Option<Vec<Vec<usize>>> {
    let n = g.nodes.len();
    let mut valid = Vec::new();
    let mut covered = 0;
    for mask in 0..1usize << n {
        let ids = (1..=n).filter(|id| mask & (1 << (id - 1)) != 0).collect::<Vec<_>>();
        let from = [S].into_iter().chain(ids.iter().copied());
        let to = ids.iter().copied().chain([T]);
        if from.zip(to).all(|edge| g.edges.contains(&edge)) {
            covered |= mask;
            valid.push(ids);
        }
    }
    if valid.is_empty() || covered != (1 << n) - 1 { return None; }
    valid.sort_unstable();
    Some(valid)
}

#[test]
fn every_walk_and_topology_through_four_nodes() {
    let mut counts = [0; 5];
    for (n, count) in counts.iter_mut().enumerate() {
        ordered(n, |g| {
            let expected = subsets(g);
            let actual = g.paths().map(|paths| {
                let mut ids = paths.into_iter().map(|p| p.ids).collect::<Vec<_>>();
                ids.sort_unstable();
                ids
            });
            assert_eq!(actual, expected, "{g:?}");
            scoring::validate(g, expected.is_some());
            *count += usize::from(expected.is_some());
        });
    }
    assert_eq!(counts, TOPOLOGIES);
    assert_eq!(counts.iter().sum::<usize>(), 3481);
    assert_eq!(std::array::from_fn(|n| counts[n] * (1 << n) * 31), INSTANCES);
    assert_eq!(INSTANCES.iter().sum::<usize>(), 1_691_267);
}

pub(in crate::graph) fn words(n: usize) -> impl Iterator<Item = Vec<u8>> {
    (0..1usize << n).map(move |value| {
        (0..n).map(|bit| b"AC"[value >> bit & 1]).collect()
    })
}

// The leading one distinguishes different lengths, including zero.
pub(super) fn key(word: &[u8]) -> usize {
    word.iter().rev().fold(1, |a, &b| 2 * a + usize::from(b == b'C')) - 1
}

fn panel(through: usize) {
    let strings = (0..=4).flat_map(words).collect::<Vec<_>>();
    for (i, word) in strings.iter().enumerate() { assert_eq!(key(word), i); }
    for model in MODELS {
        // 31 x 31 independent whole-gap prices checked against *every*
        // edit script. Cache spellings, retaining all walks for the tie test.
        let cache = strings.iter().map(|q| {
            strings.iter().map(|t| scripts::tiny(q, t, model)).collect::<Vec<_>>()
        }).collect::<Vec<_>>();
        let mut worker = Aligner::new(model.0, model.1, model.2).unwrap();
        let mut wave = Aligner::new(model.0, model.1, model.2).unwrap();
        wave.control.force = crate::graph::adaptive::Force::Wave;
        let mut pairwise = affine::Aligner::new(model.0, model.1, model.2).unwrap();
        let mut total = 0;
        for n in 0..=through {
            let (mut graphs, mut cases) = (0, 0);
            ordered(n, |input| {
                if subsets(input).is_none() { return; }
                graphs += 1;
                for labels in words(n) {
                    let g = Input::new(&labels, &input.edges);
                    let paths = g.paths().unwrap();
                    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
                    for (q, row) in strings.iter().zip(&cache) {
                        let scripts = paths.iter().map(|p| &row[key(&p.text)]);
                        let (walk, best) = scripts::winner(&paths, scripts);
                        assert_eq!(g.spell(&walk.ids), walk.text);
                        let runs = best.runs();
                        assert_eq!(replay(q, &walk.text, model, &runs), best.price);
                        let price = usize::try_from(best.price).unwrap();
                        scoring::check(&mut worker, &dag, q, Some(price));
                        let hit = traceback::check(&mut worker, &dag, &g, q, model, Some(price)).unwrap();
                        assert_eq!(hit.walk, walk.ids, "{q:?} {g:?} {model:?}");
                        assert_eq!(hit.runs, runs, "{q:?} {g:?} {model:?}");
                        if through == 4 || n <= 2 {
                            assert_eq!(wave.score(q, &dag), Ok(price));
                            assert_eq!(wave.control.last.wave, Some(Ok(true)));
                            assert_eq!(wave.align(q, &dag).unwrap(), hit);
                            assert_eq!(wave.control.last.wave, Some(Ok(true)));
                        }
                        if !q.is_empty() && (through == 4 || n <= 2) {
                            // Ignore the small-input dispatch threshold.
                            super::super::strip::tests::both_widths(worker.prices, &dag, q, &hit);
                        }
                        if paths.len() == 1 {
                            assert_eq!(pairwise.score(q, &walk.text, affine::Mode::Global), Ok(price));
                        }
                        cases += 1;
                    }
                }
            });
            assert_eq!((graphs, cases), (TOPOLOGIES[n], INSTANCES[n]));
            total += cases;
        }
        assert_eq!(total, INSTANCES[..=through].iter().sum::<usize>());
        eprintln!("{model:?} through {through} nodes, {total} graph/query pairs");
    }
}

#[test]
fn through_three_nodes() { panel(3); }

#[test]
#[ignore = "extended release panel over 5,073,801 priced instances"]
fn through_four_nodes() { panel(4); }
