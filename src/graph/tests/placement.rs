//! Price cuts of complete source-to-sink walks in the original input.
//! No ranks or prepared predecessor lists enter the reference answer.

use super::exhaustive::{key, ordered, words};
use super::oracle::{Path, cheapest};
use super::scripts::{self, Script};
use super::{D, EXPENSIVE, I, Input, M, MODELS, Model, Op, S, STANDARD, T, X, replay};
use crate::affine::{Aligner as Pair, Mode};

fn example(g: &Input, q: &[u8], model: Model, price: u128, walk: &[usize], steps: &[Op]) {
    let paths = g.paths().unwrap();
    let spans = paths.iter().flat_map(Path::prefixes).collect::<Vec<_>>();
    let answers = spans.iter().map(|s| scripts::tiny(q, s.text, model)).collect::<Vec<_>>();
    let (span, script) = scripts::placed(spans.into_iter().zip(&answers));
    assert_eq!(span.start, S);
    assert_eq!(span.ids, walk);
    assert_eq!(span.end(), walk.last().copied().unwrap_or(S));
    assert_eq!(script.steps, steps);
    assert_eq!(script.price, price);
    let expected = usize::try_from(price).ok().map(|p| (p, span.end()));
    assert_eq!(cheapest(paths.iter().flat_map(Path::prefixes), q, model), expected);
    assert_eq!(replay(q, span.text, model, &script.runs()), price);
}

#[test]
fn prefix_cuts_are_free_only_after_the_charged_walk() {
    let g = Input::chain(b"ACGG");
    assert_eq!(super::whole_gaps(b"AC", b"ACGG", STANDARD), Some(7));
    example(&g, b"AC", STANDARD, 0, &[1, 2], &[M, M]);
    example(&g, b"", STANDARD, 0, &[], &[]);
    example(&g, b"T", STANDARD, 2, &[1], &[X]);
    example(&g, b"T", EXPENSIVE, 6, &[], &[I]);
    example(&g, b"T", (6, 5, 1), 6, &[], &[I]);
    example(&Input::chain(b"GACG"), b"AC", (4, 0, 1), 1, &[1, 2, 3], &[D, M, M]);
    example(&Input::chain(b"A"), b"GA", STANDARD, 6, &[1], &[I, M]);
    example(&Input::chain(b"A"), b"AG", STANDARD, 6, &[1], &[M, I]);
    example(&Input::chain(b""), b"AAAA", STANDARD, 9, &[], &[I; 4]);
}

#[test]
fn prefix_respects_real_edges_and_stable_cuts() {
    let mut g = Input::new(b"AC", &[(S, 1), (1, T), (S, 2), (2, T)]);
    example(&g, b"AC", STANDARD, 6, &[1], &[M, I]);
    g.edges.push((1, 2));
    example(&g, b"AC", STANDARD, 0, &[1, 2], &[M, M]);

    let mut twins = Input {
        nodes: vec![(T - 1, b'A'), (5, b'A'), (4, b'C')],
        edges: vec![(S, T - 1), (T - 1, T), (S, 5), (5, 4), (4, T)],
    };
    for _ in 0..2 {
        example(&twins, b"A", STANDARD, 0, &[5], &[M]);
        twins.nodes.reverse();
        twins.edges.reverse();
    }

    // At C the cheaper completed prefix uses the direct edge. The open
    // deletion after AC wins at G and the following pairs pin the end.
    let mut join = Input::chain(b"ACG12345!");
    join.edges.push((S, 2));
    example(&join, b"A12345", STANDARD, 7, &[1, 2, 3, 4, 5, 6, 7, 8],
            &[M, D, D, M, M, M, M, M]);
}

#[test]
fn prefix_prices_at_the_word_limit() {
    let max = usize::MAX;
    let g = Input::chain(b"A");
    example(&g, b"C", (max, max, max), max as u128, &[1], &[X]);
    example(&g, b"A", (max, max, max), 0, &[1], &[M]);
    let empty = Input::chain(b"");
    example(&empty, b"C", (1, max - 1, 1), max as u128, &[], &[I]);
    example(&empty, b"C", (1, max, 1), max as u128 + 1, &[], &[I]);
}

fn cache(strings: &[Vec<u8>], model: Model) -> Vec<Vec<Script>> {
    let cache = strings.iter().map(|q| {
        strings.iter().map(|t| scripts::tiny(q, t, model)).collect::<Vec<_>>()
    }).collect::<Vec<_>>();
    assert_eq!(cache.iter().flatten().map(|s| s.examined).sum::<usize>(), 127_241);
    cache
}

fn prefixes(through: usize) {
    let strings = (0..=4).flat_map(words).collect::<Vec<_>>();
    for model in MODELS {
        let cache = cache(&strings, model);
        let mut pair = Pair::new(model.0, model.1, model.2).unwrap();
        let mut counts = [0usize; 4];
        for n in 0..=through {
            ordered(n, |input| {
                if input.paths().is_none() { return; }
                for labels in words(n) {
                    let g = Input::new(&labels, &input.edges);
                    let paths = g.paths().unwrap();
                    let spans = paths.iter().flat_map(Path::prefixes).collect::<Vec<_>>();
                    for (q, row) in strings.iter().zip(&cache) {
                        let offers = spans.iter().map(|&s| {
                            let script = &row[key(s.text)];
                            counts[3] += script.examined;
                            (s, script)
                        });
                        let (span, script) = scripts::placed(offers);
                        let price = usize::try_from(script.price).unwrap();
                        assert_eq!(replay(q, span.text, model, &script.runs()), price as u128);
                        if paths.len() == 1 {
                            let t = &paths[0].text;
                            let loc = pair.locate(q, t, Mode::Prefix).unwrap();
                            assert_eq!((loc.score, loc.query, loc.target), (price, 0..q.len(), 0..span.end()));
                            let hit = pair.align(q, t, Mode::Prefix).unwrap();
                            assert_eq!((hit.score, hit.query, hit.target), (price, 0..q.len(), 0..span.end()));
                        }
                        counts[0] += 1;
                        counts[1] += paths.len();
                        counts[2] += spans.len();
                    }
                }
            });
        }
        eprintln!("prefix {model:?} through {through} nodes, visits {counts:?}");
        let expected = if through == 4 { [1_691_267, 10_561_421, 30_331_113, 628_614_649] }
            else { [31_651, 125_085, 312_697, 4_151_433] };
        assert_eq!(counts, expected);
    }
}

#[test]
fn prefixes_through_three_nodes() { prefixes(3); }

#[test]
#[ignore = "extended prefix panel over 5,073,801 priced instances"]
fn prefixes_through_four_nodes() { prefixes(4); }
