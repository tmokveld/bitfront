use super::*;
use crate::affine::Gap;
use crate::graph::{Cell, Dag, Prices, scalar::Row, tests::oracle::{Input, S, T}};

const LIMITS: Limits = Limits {
    price: 200, probe: None, work: 200_000, comparisons: 1 << 20,
    slots: 8192, queued: 32768, records: 32768,
};

fn fields<const N: usize, const F: usize>(req: Request<'_, N>) {
    let Request { dag, prices, query, ends, .. } = req;
    let mut prev = vec![Cell::DEAD; dag.width()];
    let mut next = prev.clone();
    let layout = Layout::new(dag).unwrap();
    for price in [0, 1, 5, 17, 60, 200] {
        let limits = Limits { price, ..LIMITS };
        let mut reach = Reach::<F>::new(&layout, LIMITS, 1, query.len(), ends == Ends::Infix).unwrap();
        let end = collect::<N, F, true>(req, limits, &layout, &mut reach).unwrap();
        let cap = end.map_or(price as u128, |(cost, _)| cost as u128) + 1;
        ends.start(prices, dag, &mut prev);
        for i in 0..=query.len() {
            if i > 0 {
                prices.layer(dag, Some((&prev, query[i - 1])), &mut next);
                std::mem::swap(&mut prev, &mut next);
            }
            for (v, want) in prev.iter().enumerate() {
                let got: Cell<N> = reach.row(i).at(v);
                let check = |a: u128, b: u128| assert_eq!(a.min(cap), b.min(cap),
                    "row {i}, vertex {}, ceiling {cap}", dag.id(v));
                check(got.best, want.best);
                for f in 0..N {
                    check(got.insert[f], want.insert[f]);
                    check(got.delete[f], want.delete[f]);
                }
            }
        }
        assert_eq!(end, ends.finish(dag, prev.as_slice(), price as usize));
    }
}

#[test]
fn every_live_line_before_and_after_a_join() {
    let mut g = Input::chain(&(0..50).map(|j| (j % 4) as u8).collect::<Vec<_>>());
    g.edges.extend([(S, 6), (7, 11), (8, 16), (12, 16), (33, 36), (44, T), (S, T)]);
    g.nodes.push((T - 1, 0));
    g.edges.extend([(4, T - 1), (T - 1, 23)]);
    let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
    dag.reverse_incoming();
    for q in [&[0, 1, 1, 3, 2, 0, 3, 2, 3][..], &[7; 61], &[0; 37], b""] {
        let x = 13;
        let a = Gap { open: 0, extend: 3 };
        let b = Gap { open: 4, extend: 1 };
        for ends in [Ends::Global, Ends::Prefix, Ends::Infix] {
            fields::<1, 3>(Request {
                prices: Prices::new(x, [a]).unwrap(), ends, dag: &dag, query: q, cutoff: usize::MAX,
            });
        }
        for lines in [[a, b], [b, a], [a, a]] {
            fields::<2, 5>(Request {
                prices: Prices::new(x, lines).unwrap(), ends: Ends::Global,
                dag: &dag, query: q, cutoff: usize::MAX,
            });
        }
    }
}

#[test]
fn refusals_are_distinct_from_a_drained_miss() {
    let input = Input::chain(b"AAAA");
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let prices = Prices::new(2, [Gap { open: 3, extend: 1 }]).unwrap();
    let req = Request { prices, ends: Ends::Global, dag: &dag, query: b"AAAC", cutoff: 2 };
    for (change, reason) in [
        (Limits { work: 0, ..LIMITS }, Stop::Work),
        (Limits { comparisons: 2, ..LIMITS }, Stop::Work),
        (Limits { slots: 1, ..LIMITS }, Stop::Width),
        (Limits { price: 1, ..LIMITS }, Stop::Price),
        (Limits { price: 4096, ..LIMITS }, Stop::Size),
        (Limits { queued: 0, ..LIMITS }, Stop::Queue),
        (Limits { records: 0, ..LIMITS }, Stop::History),
    ] {
        assert_eq!(attempt::<1, 3, true>(req, change).err(), Some(reason));
    }
    assert_eq!(filled(usize::MAX, 0u8), Err(Stop::Allocation));
    // Score-only must be able to run with no history allowance.
    let score = attempt::<1, 3, false>(req, Limits { records: 0, ..LIMITS }).unwrap().unwrap();
    assert_eq!(score.score, 2);
    assert!(score.hit.is_none());
    let lower = Request { cutoff: 1, ..req };
    assert!(attempt::<1, 3, true>(lower, Limits { price: 1, ..LIMITS }).unwrap().is_none());
    assert!(attempt::<1, 3, true>(req, LIMITS).unwrap().unwrap().hit.is_some());
}

#[test]
fn last_representable_vertex_and_query_length() {
    let m = usize::from(u16::MAX) - 1;
    let text = vec![219; m + 1];
    let make = |len| {
        let input = Input::chain(&text[..len]);
        Dag::new(&input.nodes, &input.edges).unwrap()
    };
    let prices = Prices::new(2, [Gap { open: 3, extend: 1 }]).unwrap();
    let dag = make(m);
    let req = Request { prices, ends: Ends::Global, dag: &dag, query: &text[..m], cutoff: 0 };
    let outcome = attempt::<1, 3, true>(req, LIMITS).unwrap().unwrap().hit.unwrap();
    assert_eq!((outcome.end, outcome.alignment.score), (m, 0));
    assert!(outcome.alignment.walk.iter().copied().eq(1..=m));
    let longer = Request { query: &text, ..req };
    assert_eq!(attempt::<1, 3, false>(longer, LIMITS).err(), Some(Stop::Size));
    let bigger = make(m + 1);
    let wider = Request { dag: &bigger, ..req };
    assert_eq!(attempt::<1, 3, false>(wider, LIMITS).err(), Some(Stop::Size));
}
