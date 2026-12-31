use super::*;
use super::super::{D, I};
use crate::affine::Gap;
use crate::graph::{Cell, Dag, FreeEnds, Prices, SINK, SOURCE,
    adaptive::{Engine, Force, Worker}, clipped::distances, scalar::KEEP_BYTES, tests::oracle::Input};

fn check<const N: usize, const F: usize, const LOCAL: bool>(job: Region<'_, N, LOCAL>) {
    let fees = Fees::<u16, N>::new(job.prices).unwrap();
    let width = job.dag.width();
    let mut cache = vec![[if LOCAL { TOP } else { 0 }; F]; 1024];
    let want = job.place(&mut Vec::new(), 13).unwrap().unwrap();
    let hit = attempt(job, 1, true, &mut cache).unwrap();
    assert_eq!(hit.hit, want.hit);
    // A live maximum at a rank due for eviction must survive all
    // subsequent batches. Poison the reused storage in either direction.
    for batch in [1, 3, 32, usize::MAX] {
        let ring = Ring::new(job.dag.reach(), width, batch);
        cache.fill([if LOCAL { TOP } else { 0 }; F]);
        assert_eq!(score(job, fees, ring, &mut cache), Some(want.score as u128), "{ring:?}");
    }

    // Also compare the nonwinning fields. In the cost kernel only
    // prices through the strict limit have to agree.
    let mut border = vec![[0; F]; width];
    let mut tiles = vec![[[0; STRIP]; F]; width];
    let mut prev = vec![Cell::DEAD; width];
    let mut row = prev.clone();
    job.first(&mut prev);
    initial(job, fees, &mut border);
    let cap = if LOCAL { u128::from(TOP) } else { (fees.limit().unwrap() + 1) as u128 };
    for (j, part) in job.query.chunks(STRIP).enumerate() {
        let block = Block::new(job, fees, j, part);
        block.fill(&border, &mut tiles, Flat(0), 0..width);
        for (k, _) in part.iter().enumerate() {
            let i = j * STRIP + k + 1;
            job.layer(i, &prev, &mut row);
            for (v, cell) in row.iter().enumerate() {
                let same = |field: usize, value: u128| {
                    if LOCAL { assert!(value < cap); }
                    let actual = u128::from(tiles[v][field][k]);
                    assert_eq!(actual.min(cap), value.min(cap), "local={LOCAL} ({i},{v}) field {field}");
                };
                same(H, cell.best);
                for f in 0..N {
                    same(I + 2 * f, cell.insert[f]);
                    same(D + 2 * f, cell.delete[f]);
                }
            }
            std::mem::swap(&mut prev, &mut row);
        }
        save(&mut border, &tiles);
    }
}

fn branches(n: usize, reach: usize) -> Dag {
    let mut input = Input::chain(&(0..n).map(|i| ((3 * i + i / 5) % 7) as u8).collect::<Vec<_>>());
    input.edges.extend((2..n - reach).step_by(13).map(|v| (v, v + reach)));
    // Expensive source edges stay live until the final batch. Sinks
    // and labels can appear before the cheapest stopping rank.
    input.edges.extend([(SOURCE, n - 2), (SOURCE, n), (1, SINK), (n / 2, SINK)]);
    let mut dag = Dag::new(&input.nodes, &input.edges).unwrap();
    dag.reverse_incoming();
    assert_eq!(dag.reach(), reach);
    dag
}

#[test]
fn all_live_fields_including_partial_lanes_and_retired_ranks() {
    let steep = Gap { open: 0, extend: 3 };
    let shallow = Gap { open: 4, extend: 1 };
    let extreme = Gap { open: 21_000, extend: 44_535 };
    let upper = Gap { open: 57_000, extend: 8_001 };
    let mut q: Vec<_> = (0..193).map(|i| ((3 * i + i / 5) % 7) as u8).collect();
    q[32..43].fill(244);
    q[53..72].fill(253);
    let stops: &[_] = if cfg!(debug_assertions) { &[7, 65, 129] } else { &[1, 7, 8, 9, 57, 63, 64, 65, 127, 128, 129, 193] };
    for (index, &m) in stops.iter().enumerate() {
        let dag = branches(159, [2, 3, 7, 17, 32, 33][index % 6]);
        let query = &q[..m];
        let cuts = distances(&dag).unwrap();
        let free = FreeEnds {
            query_prefix: m.min([0, 1, 7, 63, 64, 65][index % 6]), query_suffix: m / 3,
            graph_prefix: 3, graph_suffix: 2,
        };
        for lines in [[steep, shallow], [shallow, steep], [steep; 2], [upper, shallow], [extreme, shallow]] {
            let prices = Prices::new(13, lines).unwrap();
            check::<2, 5, true>(Region { query, dag: &dag, prices, free: FreeEnds::default(),
                reward: 251, limit: 0, cuts: &[] });
            if !lines.contains(&extreme) {
                check::<2, 5, false>(Region { query, dag: &dag, prices, free, reward: 0, limit: usize::MAX, cuts: &cuts });
            }
        }
        let prices = Prices::new(13, [steep]).unwrap();
        check::<1, 3, true>(Region { query, dag: &dag, prices, free: FreeEnds::default(),
            reward: 6, limit: 0, cuts: &[] });
        check::<1, 3, false>(Region { query, dag: &dag, prices, free, reward: 0, limit: usize::MAX, cuts: &cuts });
    }
}

#[test]
fn no_saturated_answer_or_false_miss() {
    let g = Input::chain(&[b'A'; 257]);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let q = [b'A'; 257];
    let top = usize::from(TOP);
    for (reward, n, value) in [(255, 256, top - 255), (255, 257, top), (256, 257, top + 257)] {
        let prices = Prices::new(3, [Gap { open: 5, extend: 1 }]).unwrap();
        let mut worker = Worker::<1, 3>::new(prices);
        for force in [Force::Strips, Force::Auto] {
            worker.control.force = force;
            for k in value - 1..=value + 1 {
                for trace in [false, true] {
                    let hit = worker.local(&q[..n], &dag, reward, k, trace).unwrap();
                    assert_eq!(hit.as_ref().map(|a| a.score), (k <= value).then_some(value));
                    if trace && k <= value { assert_eq!(hit.unwrap().hit.unwrap().alignment.query, 0..n); }
                    let engine = if value < top { Engine::Strips } else { Engine::Wide };
                    assert_eq!(worker.control.last.engine, Some(engine));
                    assert_eq!(worker.control.last.strips, value < top || force == Force::Strips);
                }
            }
        }
    }

    let mut other = q;
    other[72] = b'B';
    for price in [top - 8, top - 7, top, top + 1] {
        let prices = Prices::new(price, [Gap { open: 60_000, extend: 1 }]).unwrap();
        let mut worker = Worker::<1, 3>::new(prices);
        for k in price - 1..=price + 1 {
            for trace in [false, true] {
                let hit = worker.overlap(&other, &dag, FreeEnds::default(), k, trace).unwrap();
                assert_eq!(hit.as_ref().map(|a| a.score), (k >= price).then_some(price));
                if trace && k >= price { assert_eq!(hit.unwrap().hit.unwrap().alignment.walk.len(), q.len()); }
                let engine = if price < top - 7 { Engine::Strips } else { Engine::Wide };
                assert_eq!(worker.control.last.engine, Some(engine));
                assert_eq!(worker.control.last.strips, price <= top);
            }
        }
    }
}

#[test]
fn ignored_padding_cannot_win_or_saturate() {
    // The next zero in the last strip would saturate the high score.
    let g = Input::chain(&[0; 81]);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let prices = Prices::new(1, [Gap { open: 0, extend: 1 }]).unwrap();
    let mut worker = Worker::<1, 3>::new(prices);
    let q = [0; 65];
    for trace in [true, false] {
        let hit = worker.local(&q, &dag, 1000, 65_000, trace).unwrap().unwrap();
        assert_eq!(hit.score, 65_000);
        assert_eq!(worker.control.last.engine, Some(Engine::Strips));
        if let Some(p) = hit.hit { assert_eq!(p.end, 65); }
    }
}

#[test]
#[ignore = "multiple packed strips per slab and scratch spill"]
fn winner_earlier_than_the_last_slab() {
    let input = Input::chain(&[b'A'; 97]);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let prices = Prices::new(150, [Gap { open: 4, extend: 1 }, Gap { open: 0, extend: 3 }]).unwrap();
    let mut worker = Worker::<2, 5>::new(prices);
    let mut q = vec![b'Z'; 16_513];
    let m = q.len();
    for (begin, n) in [(0, 0), (0, 64), (64, 64), (95, 89), (128, 97), (16_411, 97)] {
        q.fill(b'Z');
        q[begin..begin + n].fill(b'A');
        let free = FreeEnds { query_prefix: begin, query_suffix: m, ..FreeEnds::default() };
        for local in [false, true] {
            let mut run = |force| {
                worker.control.force = force;
                let got = if local { worker.local(&q, &dag, 3, 0, true).unwrap() }
                    else { worker.overlap(&q, &dag, free, usize::MAX, true).unwrap() };
                let (wide, packed) = worker.capacities();
                assert!(wide * size_of::<Cell<2>>() + packed * size_of::<State<u16, 5>>() <= KEEP_BYTES);
                got.unwrap().hit.unwrap()
            };
            assert_eq!(run(Force::Wide), run(Force::Strips));
            assert_eq!(worker.control.last.engine, Some(Engine::Strips));
        }
    }
    let g = Input::chain(&[b'A'; 4000]);
    let long = Dag::new(&g.nodes, &g.edges).unwrap();
    worker.control.force = Force::Auto;
    let small = worker.capacities();
    assert_eq!(worker.local(&q[..128], &long, 3, 0, true).unwrap().unwrap().score, 0);
    assert_eq!(worker.capacities(), small);
}
