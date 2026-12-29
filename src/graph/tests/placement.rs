//! Price cuts of complete source-to-sink walks in the original input.
//! No ranks or prepared predecessor lists enter the reference answer.

use super::super::Ends;
use super::{Aligner, Dag, Error};
use super::exhaustive::{key, ordered, words};
use super::oracle::{Path, Span, cheapest};
use super::scripts::{self, Script};
use super::{D, EXPENSIVE, I, Input, M, MODELS, Model, Op, S, STANDARD, T, X, replay};
use crate::affine::{Aligner as Pair, Mode};

fn check(
    mode: Mode, worker: &mut Aligner, dag: &Dag, q: &[u8], model: Model, span: Span<'_>, script: &Script,
) {
    let infix = mode == Mode::Infix;
    let ends = if infix { Ends::Infix } else { Ends::Prefix };
    let score = if infix { Aligner::score_infix } else { Aligner::score_prefix };
    let align = if infix { Aligner::align_infix } else { Aligner::align_prefix };
    let bounded = if infix { Aligner::score_infix_at_most } else { Aligner::score_prefix_at_most };
    let trace = if infix { Aligner::align_infix_at_most } else { Aligner::align_prefix_at_most };
    let price = usize::try_from(script.price).ok();
    assert_eq!(score(worker, q, dag), price.ok_or(Error::ScoreOverflow));
    assert_eq!(worker.core.scratch.len(), 2 * dag.width());
    let Some(cost) = price else {
        assert_eq!(bounded(worker, q, dag, usize::MAX), Ok(None));
        assert_eq!(align(worker, q, dag), Err(Error::ScoreOverflow));
        assert_eq!(trace(worker, q, dag, usize::MAX), Ok(None));
        return;
    };
    let hit = align(worker, q, dag).unwrap();
    assert_eq!((hit.start, hit.end), (span.start, span.end()));
    let path = &hit.alignment;
    assert_eq!((path.score, &path.query), (cost, &(0..q.len())));
    assert_eq!(path.walk, span.ids);
    assert_eq!(path.runs, script.runs());
    assert_eq!(replay(q, span.text, model, &path.runs), script.price);
    for k in cost.saturating_sub(1)..=cost.saturating_add(1) {
        let expected = (k >= cost).then_some(&hit);
        assert_eq!(bounded(worker, q, dag, k), Ok((k >= cost).then_some(cost)));
        assert_eq!(trace(worker, q, dag, k).unwrap().as_ref(), expected);
    }
    if dag.width() <= 5 && q.len() <= 4 && model.0 <= 15 && model.1 <= 5 && model.2 == 1 {
        super::adaptive::engines(&mut worker.core, ends, dag, q, (span.start, span.end()), path);
    }
    for stride in 1..=q.len().max(1) {
        let other = worker.core.prices.place(ends, q, dag, cost, &mut worker.core.scratch, stride);
        assert_eq!(other.unwrap().as_ref(), Some(&hit), "stride {stride} {model:?} {q:?} {dag:?}");
    }
}

fn example(g: &Input, q: &[u8], model: Model, price: u128, walk: &[usize], steps: &[Op]) {
    expect(Mode::Prefix, g, q, model, (price, S, walk, steps));
}

fn candidates(paths: &[Path], mode: Mode) -> Vec<Span<'_>> {
    match mode {
        Mode::Prefix => paths.iter().flat_map(Path::prefixes).collect(),
        Mode::Infix => paths.iter().flat_map(Path::intervals).collect(),
        _ => unreachable!(),
    }
}

fn expect(
    mode: Mode, g: &Input, q: &[u8], model: Model,
    (price, start, walk, steps): (u128, usize, &[usize], &[Op]),
) {
    let paths = g.paths().unwrap();
    let spans = candidates(&paths, mode);
    let answers = spans.iter().map(|s| scripts::tiny(q, s.text, model)).collect::<Vec<_>>();
    let (span, script) = scripts::placed(spans.into_iter().zip(&answers));
    assert_eq!(span.start, start);
    assert_eq!(span.ids, walk);
    assert_eq!(span.end(), walk.last().copied().unwrap_or(start));
    assert_eq!(script.steps, steps);
    assert_eq!(script.price, price);
    let expected = usize::try_from(price).ok().map(|p| (p, span.end()));
    assert_eq!(cheapest(candidates(&paths, mode).into_iter(), q, model), expected);
    assert_eq!(replay(q, span.text, model, &script.runs()), price);
    let mut a = Aligner::new(model.0, model.1, model.2).unwrap();
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    check(mode, &mut a, &dag, q, model, span, script);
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
fn the_last_byte_can_have_the_first_end_id() {
    // AX against AYX can end after A, Y or X for six. Use sparse
    // IDs on this single path. ID 1 wins even at the last offset.
    let g = Input {
        nodes: vec![(601, b'A'), (T - 1, b'Y'), (1, b'X')],
        edges: vec![(S, 601), (601, T - 1), (T - 1, 1), (1, T)],
    };
    example(&g, b"AX", (6, 5, 1), 6, &[601, T - 1, 1], &[M, D, M]);
    // An infix can instead pair A with Y. The pair beats a deletion
    // at that cut, leaving 601 just outside the charged walk.
    expect(Mode::Infix, &g, b"AX", (6, 5, 1), (6, 601, &[T - 1, 1], &[X, M]));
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

fn panel(through: usize, mode: Mode) {
    let strings = (0..=4).flat_map(words).collect::<Vec<_>>();
    for model in MODELS {
        let cache = cache(&strings, model);
        let mut worker = Aligner::new(model.0, model.1, model.2).unwrap();
        let mut pair = Pair::new(model.0, model.1, model.2).unwrap();
        let mut counts = [0usize; 4];
        for n in 0..=through {
            ordered(n, |input| {
                if input.paths().is_none() { return; }
                for labels in words(n) {
                    let g = Input::new(&labels, &input.edges);
                    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
                    let paths = g.paths().unwrap();
                    let spans = candidates(&paths, mode);
                    for (q, row) in strings.iter().zip(&cache) {
                        let offers = spans.iter().map(|&s| {
                            let script = &row[key(s.text)];
                            counts[3] += script.examined;
                            (s, script)
                        });
                        let (span, script) = scripts::placed(offers);
                        let price = usize::try_from(script.price).unwrap();
                        check(mode, &mut worker, &dag, q, model, span, script);
                        if paths.len() == 1 {
                            let t = &paths[0].text;
                            // IDs on these single paths are 1..=n. Pairwise
                            // location prefers the latest start at the best end.
                            let start = spans.iter().filter(|s| {
                                s.end() == span.end() && row[key(s.text)].price == script.price
                            }).map(|s| s.start).max().unwrap();
                            let loc = pair.locate(q, t, mode).unwrap();
                            assert_eq!((loc.score, loc.query, loc.target), (price, 0..q.len(), start..span.end()));
                            let hit = pair.align(q, t, mode).unwrap();
                            assert_eq!((hit.score, hit.query, hit.target.end), (price, 0..q.len(), span.end()));
                            if mode == Mode::Prefix { assert_eq!(hit.target.start, S); }
                            assert_eq!(replay(q, &t[hit.target], model, &hit.runs), script.price);
                        }
                        counts[0] += 1;
                        counts[1] += paths.len();
                        counts[2] += spans.len();
                    }
                }
            });
        }
        eprintln!("{mode:?} {model:?} through {through} nodes, visits {counts:?}");
        let expected = match (mode, through) {
            (Mode::Prefix, 3) => [31_651, 125_085, 312_697, 4_151_433],
            (Mode::Prefix, 4) => [1_691_267, 10_561_421, 30_331_113, 628_614_649],
            (Mode::Infix, 3) => [31_651, 125_085, 594_549, 5_383_429],
            (Mode::Infix, 4) => [1_691_267, 10_561_421, 63_979_877, 864_303_605],
            _ => unreachable!(),
        };
        assert_eq!(counts, expected);
    }
}

#[test]
fn prefixes_through_three_nodes() { panel(3, Mode::Prefix); }

#[test]
#[ignore = "extended prefix panel over 5,073,801 priced instances"]
fn prefixes_through_four_nodes() { panel(4, Mode::Prefix); }

#[test]
fn placement_random_sparse_ids_and_reuse() {
    let max = usize::MAX;
    let mut workers = [STANDARD, EXPENSIVE, (1, 0, 1), (max, max - 1, 1), (max, 0, max)]
        .map(|m| (m, Aligner::new(m.0, m.1, m.2).unwrap()));
    let mut trial = 0;
    super::differential::tiny_graphs(0xf609_b050_5906_fd0b, 500, |g, q| {
        let (model, worker) = &mut workers[trial % 5];
        let paths = g.paths().unwrap();
        let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
        dag.reverse_incoming();
        for mode in [Mode::Prefix, Mode::Infix] {
            let spans = candidates(&paths, mode);
            let answers = spans.iter().map(|s| scripts::tiny(&q, s.text, *model)).collect::<Vec<_>>();
            let (span, script) = scripts::placed(spans.into_iter().zip(&answers));
            check(mode, worker, &dag, &q, *model, span, script);
        }
        assert_eq!(worker.score(&q, &dag), super::minimum(&paths, &q, *model).ok_or(Error::ScoreOverflow));
        trial += 1;
    });
    assert_eq!(trial, 500);
}

#[test]
fn placements_at_a_wide_join_and_all_byte_values() {
    let mut g = Input::new(&[b'!'; 302], &[(301, 302), (302, T)]);
    for i in 1..=300 {
        g.edges.extend([(S, i), (i, 301)]);
    }
    g.nodes[299].1 = 0;
    g.nodes[300].1 = 255;
    example(&g, &[0, 255], STANDARD, 0, &[300, 301], &[M, M]);
    expect(Mode::Infix, &g, &[255], STANDARD, (0, 1, &[301], &[M]));
    for byte in 0..=255 {
        let g = Input::chain(&[byte, 0]);
        example(&g, &[byte], STANDARD, 0, &[1], &[M]);
        example(&g, &[!byte], STANDARD, 2, &[1], &[X]);
        let middle = Input::chain(&[!byte, byte, !byte]);
        expect(Mode::Infix, &middle, &[byte], STANDARD, (0, 1, &[2], &[M]));
    }
}

#[test]
fn prefix_maximum_across_slabs_and_a_long_free_suffix() {
    let target = [[b'A'; 112], [b'B'; 112]].concat();
    let query = [&target[..112], &[b'Z'; 16], &target[112..]].concat();
    // At this length the automatic trace uses 31 rows. Check both sides
    // of the retention limit, starting with just the two score rows.
    for (tail, retained) in [(1024, 31), (2048, 2)] {
        let g = Input::chain(&[&target[..], &vec![b'!'; tail]].concat());
        let dag = Dag::new(&g.nodes, &g.edges).unwrap();
        let mut a = Aligner::new(usize::MAX, usize::MAX - 16, 1).unwrap();
        assert_eq!(a.score_prefix(&query, &dag), Ok(usize::MAX));
        assert_eq!(a.core.scratch.len(), 2 * dag.width());
        assert_eq!(a.align(&query, &dag), Err(Error::ScoreOverflow));
        assert_eq!(a.align_prefix_at_most(&query, &dag, usize::MAX - 1), Ok(None));
        let hit = a.align_prefix(&query, &dag).unwrap();
        assert_eq!((hit.start, hit.end, hit.alignment.score), (S, 224, usize::MAX));
        assert!(hit.alignment.walk.iter().copied().eq(1..=224));
        assert_eq!(hit.alignment.runs, [
            crate::Run { op: M, len: 112 }, crate::Run { op: I, len: 16 }, crate::Run { op: M, len: 112 },
        ]);
        for stride in [1, 16, 120, 239, 240] {
            let same = a.core.prices.place(Ends::Prefix, &query, &dag, usize::MAX, &mut a.core.scratch, stride);
            assert_eq!(same.unwrap().as_ref(), Some(&hit));
        }
        assert_eq!(a.core.scratch.len(), retained * dag.width());
        assert_eq!(a.score_prefix(b"", &dag), Ok(0));
    }
}

#[test]
fn infix_can_be_empty_and_charges_both_query_flanks() {
    let g = Input::chain(b"GACG");
    expect(Mode::Infix, &g, b"AC", STANDARD, (0, 1, &[2, 3], &[M, M]));
    expect(Mode::Infix, &g, b"", STANDARD, (0, S, &[], &[]));
    expect(Mode::Infix, &g, b"T", (6, 5, 1), (6, S, &[], &[I]));
    expect(Mode::Infix, &g, b"TT", EXPENSIVE, (7, S, &[], &[I, I]));
    expect(Mode::Infix, &g, b"TAC", EXPENSIVE, (6, 1, &[2, 3], &[I, M, M]));
    expect(Mode::Infix, &g, b"ACT", EXPENSIVE, (6, 1, &[2, 3], &[M, M, I]));
    let empty = Input::chain(b"");
    let max = usize::MAX;
    expect(Mode::Infix, &empty, b"T", (1, max, 1), (max as u128 + 1, S, &[], &[I]));
    expect(Mode::Infix, &g, b"T", (max, max, max), (max as u128, S, &[1], &[X]));
}

#[test]
fn infix_follows_one_path_and_pays_for_internal_deletions() {
    let mut arms = Input::new(b"AC", &[(S, 1), (1, T), (S, 2), (2, T)]);
    expect(Mode::Infix, &arms, b"AC", STANDARD, (6, S, &[1], &[M, I]));
    arms.edges.push((1, 2));
    expect(Mode::Infix, &arms, b"AC", STANDARD, (0, S, &[1, 2], &[M, M]));
    let g = Input::chain(b"-ABXCD-");
    expect(Mode::Infix, &g, b"ABCD", EXPENSIVE, (6, 1, &[2, 3, 4, 5, 6], &[M, M, D, M, M]));
}

#[test]
fn infix_names_the_excluded_predecessor_and_uses_end_ids_first() {
    let mut g = Input {
        nodes: vec![(T - 1, b'X'), (5, b'Y'), (3, b'A')],
        edges: vec![(S, T - 1), (T - 1, 3), (S, 5), (5, 3), (3, T)],
    };
    expect(Mode::Infix, &g, b"A", STANDARD, (0, 5, &[3], &[M]));
    g.edges.push((S, 3));
    expect(Mode::Infix, &g, b"A", STANDARD, (0, S, &[3], &[M]));
    let later = Input {
        nodes: vec![(9, b'A'), (8, b'B'), (4, b'A')],
        edges: vec![(S, 9), (9, 8), (8, 4), (4, T)],
    };
    expect(Mode::Infix, &later, b"A", STANDARD, (0, 8, &[4], &[M]));

    // At C either a pair or a leading insertion costs one. Prefer
    // the pair. Pairwise locate chooses the other (latest) start.
    let chain = Input::chain(b"CA");
    expect(Mode::Infix, &chain, b"AA", (1, 0, 1), (1, S, &[1, 2], &[X, M]));
    let loc = Pair::new(1, 0, 1).unwrap().locate(b"AA", b"CA", Mode::Infix).unwrap();
    assert_eq!(loc.target, 1..2);
}

#[test]
fn infixes_through_three_nodes() { panel(3, Mode::Infix); }

#[test]
#[ignore = "extended infix panel over 5,073,801 priced instances"]
fn infixes_through_four_nodes() { panel(4, Mode::Infix); }

#[test]
fn infix_rebuilds_the_free_start_and_keeps_paid_deletions_at_a_save() {
    // Two perfect suffixes share A. The longer free flank ends at
    // the lower ID. Charging it again when refilling the first row
    // would switch the start from 2 to 3 at stride one.
    let fork = Input::new(b"XXXAB", &[
        (S, 1), (1, 2), (2, 4), (S, 3), (3, 4), (4, 5), (5, T),
    ]);
    expect(Mode::Infix, &fork, b"AB", STANDARD, (0, 2, &[4, 5], &[M, M]));

    let query = [[b'A'; 112], [b'B'; 112]].concat();
    let mut g = Input::chain(&[
        &[b'!'; 600][..], &query[..112], &[b'Z'; 16], &query[112..], &[b'!'; 1234],
    ].concat());
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let mut a = Aligner::new(usize::MAX, usize::MAX - 16, 1).unwrap();
    assert_eq!(a.score_infix(&query, &dag), Ok(usize::MAX));
    assert_eq!(a.align_prefix(&query, &dag), Err(Error::ScoreOverflow));
    assert_eq!(a.align_infix_at_most(&query, &dag, usize::MAX - 1), Ok(None));
    let hit = a.align_infix(&query, &dag).unwrap();
    assert_eq!((hit.start, hit.end, hit.alignment.score), (600, 840, usize::MAX));
    assert!(hit.alignment.walk.iter().copied().eq(601..=840));
    assert_eq!(hit.alignment.runs, [
        crate::Run { op: M, len: 112 }, crate::Run { op: D, len: 16 }, crate::Run { op: M, len: 112 },
    ]);
    for stride in [1, 14, 111, 112, 113, 224] {
        let same = a.core.prices.place(Ends::Infix, &query, &dag, usize::MAX, &mut a.core.scratch, stride);
        assert_eq!(same.unwrap().as_ref(), Some(&hit));
    }
    // Only an actual bypass permits skipping the sixteen charged bytes.
    g.edges.push((712, 729));
    let shortcut = Dag::new(&g.nodes, &g.edges).unwrap();
    let exact = a.align_infix_at_most(&query, &shortcut, 0).unwrap().unwrap();
    assert!(exact.alignment.walk.iter().copied().eq((601..=712).chain(729..=840)));
    assert_eq!(a.align_infix(&query, &dag), Ok(hit));
}
