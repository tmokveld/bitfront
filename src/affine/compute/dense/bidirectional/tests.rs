use super::{Bound, Gap, Path, Ring, Scoring, Search, Strip, search};
use crate::affine::Mode;

#[test]
fn dense_extensions_and_forecast_at_every_block_offset() {
    let q: Vec<_> = (0..173).map(|i| (i * 79) as u8).collect();
    let scoring = Scoring::new(4, [Gap { open: 6, extend: 2 }], 64);
    for pos in 0..=q.len() {
        let mut t = q.clone();
        if pos < t.len() { t[pos] ^= 128; }
        let input = Search::new(&q, &t, Mode::Global).unwrap();
        let mut row = [0i32];
        let hit = input.extend_row::<false, _>(0, 0, &mut row, None);
        assert_eq!(hit.is_some(), pos == q.len());
        assert_eq!(row[0] as usize, pos);
        row[0] = 0;
        let hit = input.extend_row::<true, _>(0, 0, &mut row, None);
        assert_eq!(hit.is_some(), pos == q.len());
        assert_eq!(row[0] as usize, if pos == q.len() { pos } else { q.len() - pos - 1 });
        let bound = input.script_bound::<1, false>(0, &scoring).0;
        assert_eq!(bound.limit, if pos == q.len() { 0 } else { 4 });
    }
}

#[test]
fn block_projection_covers_the_last_lane_and_wide_sentinels() {
    let mut strip = Strip { cells: vec![i32::MIN; 70], lo: -33, stride: 65 };
    strip.cells[31] = 90;
    strip.cells[64] = 146;
    strip.cells[65] = 1000; // retained capacity beyond this strip
    assert_eq!(strip.query_bound(), 123);
    strip.cells[31] = 0;
    assert_eq!(strip.query_bound(), 115);
    strip.lo = 1;
    strip.cells[..65].fill(i32::MIN);
    assert_eq!(strip.query_bound(), 0);
}

#[test]
fn predicted_gap_and_exact_retry_choose_the_same_cut() {
    let q: Vec<_> = (0..320).map(|x| x as u8).collect();
    let mut t = q.clone();
    for i in 0..8 {
        t[18 * i] ^= 197;
        t[319 - 18 * i] ^= 197;
    }
    let gaps = [Gap { open: 6, extend: 2 }, Gap { open: 24, extend: 1 }];
    // Both halves of 31 bytes prefer the short piece in isolation.
    // The whole run uses 24 + 31. Each side has eight substitutions.
    let d = 64 + 24 + 31;
    let scoring = Scoring::new(4, gaps, d + 40);
    let mut early = t.clone();
    early.splice(9..9, [255; 31]);
    let off = Search::new(&q, &early, Mode::Global).unwrap();
    assert!(!off.script_bound::<2, false>(0, &scoring).0.mid_gap);
    t.splice(160..160, [255; 31]);
    // A successful exact budget can be exhausted before an equal tail.
    let padded = [q.as_slice(), &[7; 20]].concat();
    let shifted = [t.as_slice(), &[7; 20]].concat();
    let padded = Search::new(&padded, &shifted, Mode::Global).unwrap();
    let predicts = |k| padded.script_bound::<2, false>(0, &Scoring::new(4, gaps, k)).0.mid_gap;
    assert!(!predicts(d - 1));
    assert!(predicts(d));
    let mut rings = [Ring::<i16>::default(), Ring::default()];
    for (a, b) in [(&q, &t), (&t, &q)] {
        let input = Search::new(a, b, Mode::Global).unwrap();
        let trial = input.script_bound::<2, false>(0, &scoring).0;
        assert!(trial.mid_gap);
        assert_eq!(trial.limit, d);
        let miss = search::<2, true, true, _>(
            &mut rings, &input, &scoring, Bound::new(d - 1), Some(0), d - 1,
        ).unwrap();
        assert!(miss.is_none());
        let deferred = search::<2, true, false, _>(
            &mut rings, &input, &scoring, trial, Some(0), d,
        ).unwrap().unwrap();
        assert_eq!(deferred.score, d);
        assert!(matches!(deferred.path, Path::Wavefront { .. }));
        for limit in [d + 40, d] {
            let hit = search::<2, true, true, _>(
                &mut rings, &input, &scoring, Bound::new(limit), Some(0), limit,
            ).unwrap().unwrap();
            assert_eq!(hit.score, d);
            let Path::Split { query, target, left, right, .. } = hit.path else { panic!() };
            assert_eq!((left, right), (32, 32));
            assert_eq!(query, 160..a.len() - 160);
            assert_eq!(target, 160..b.len() - 160);
        }
    }
}

#[test]
fn exact_price_holes_and_free_roots_match_complete_gap_dp() {
    use crate::affine::tests::oracle::{Costs, optimum};

    // Force the rolling search even on inputs normally dispatched to a
    // grid. The two families leave holes at different prices. Check both
    // orientations and reuse rings across changes in width and lag.
    let mut rings = [Ring::<i32>::default(), Ring::default()];
    let mut state = 41u32;
    let mut bytes = |n| (0..n).map(|_| {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        [0, 0, 127, 255][(state >> 30) as usize]
    }).collect::<Vec<_>>();
    for (m, n) in [(25, 17), (89, 23), (31, 37), (9, 67)] {
        let q = bytes(m);
        let t = bytes(n);
        let free = Mode::EndsFree { query_prefix: 3, query_suffix: 1, target_prefix: 2, target_suffix: 4 };
        for (q, t) in [(&q, &t), (&t, &q)] {
            for mode in [Mode::Global, free] {
                let input = Search::new(q, t, mode).unwrap();
                for rates in [[(3, 4), (16, 1)], [(0, 3), (12, 2)]] {
                    let costs = Costs { mismatch: 7, gaps: &rates };
                    let d = optimum(q, t, mode, costs).unwrap().score;
                    let gaps = rates.map(|(open, extend)| Gap { open, extend });
                    for k in [d - 1, d, d + 20] {
                        let scoring = Scoring::new(7, gaps, k);
                        let hit = search::<2, false, false, _>(
                            &mut rings, &input, &scoring, Bound::new(k), None, k,
                        ).unwrap();
                        assert_eq!(hit.map(|h| h.score), (k >= d).then_some(d));
                        let trace = search::<2, true, true, _>(
                            &mut rings, &input, &scoring, Bound::new(k), None, k,
                        ).unwrap();
                        assert_eq!(trace.map(|h| h.score), (k >= d).then_some(d));
                    }
                }
            }
        }
    }
}
