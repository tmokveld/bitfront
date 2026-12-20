use super::*;
use crate::affine::{Gap, Mode, compute::Path, tests::oracle::{Costs, optimum}};

fn end(hit: Hit) -> (usize, usize, usize) {
    let Path::Wavefront { query_end, target_end, .. } = hit.path else { unreachable!() };
    (hit.score, query_end, target_end)
}

fn ends([query_prefix, target_prefix, query_suffix, target_suffix]: [usize; 4]) -> Mode {
    Mode::EndsFree { query_prefix, target_prefix, query_suffix, target_suffix }
}

#[test]
fn moving_edges_keep_the_preferred_end_in_both_directions() {
    let mut row = [[-1; 3]; 24];
    let mut state = 317u64;
    let mut draw = |n| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) as usize) % n
    };
    for case in 0..160 {
        let (n, m) = (draw(14) + 1, draw(19) + 1);
        let q: Vec<_> = (0..n).map(|_| draw(3) as u8).collect();
        let t: Vec<_> = (0..m).map(|_| draw(3) as u8).collect();
        let rq: Vec<_> = q.iter().rev().copied().collect();
        let rt: Vec<_> = t.iter().rev().copied().collect();
        let [qp, tp, qs, ts] = [draw(n + 1), draw(m + 1), draw(n + 1), draw(m + 1)];
        let mode = ends([qp, tp, qs, ts]);
        let search = Search::new(&q, &t, mode).unwrap();
        let gap = Gap { open: 0, extend: 201 };
        let other = Gap { open: 201, extend: 134 };
        let x = if case % 3 == 0 { 1 } else { 201 };
        let costs = if case % 2 == 0 {
            Costs { mismatch: x, gaps: &[(0, 201)] }
        } else {
            Costs { mismatch: x, gaps: &[(0, 201), (201, 134)] }
        };
        let a = optimum(&q, &t, mode, costs).unwrap();
        let b = optimum(&rq, &rt, ends([qs, ts, qp, tp]), costs).unwrap();
        assert_eq!(a.score, b.score);
        for k in [a.score, a.score.saturating_sub(1), a.score + 3000] {
            let expected = (k >= a.score).then_some((a.score, a.query.end, a.target.end));
            let reversed = (k >= b.score).then_some((b.score, b.query.end, b.target.end));
            let cells = &mut row[..=m];
            if case % 2 == 0 {
                let scoring = Scoring::new(x, [gap], k);
                assert_eq!(search.clipped::<1, false>(scoring, k, cells).map(end), expected);
                assert_eq!(search.reversed().clipped::<1, true>(scoring, k, cells).map(end), reversed);
            } else {
                let scoring = Scoring::new(x, [gap, other], k);
                assert_eq!(search.clipped::<2, false>(scoring, k, cells).map(end), expected);
                assert_eq!(search.reversed().clipped::<2, true>(scoring, k, cells).map(end), reversed);
            }
            if k < costs.gap(1) {
                assert_eq!(search.ungapped::<false>(x, k).map(end), expected);
                assert_eq!(search.reversed().ungapped::<true>(x, k).map(end), reversed);
            }
        }
    }
}

#[test]
fn large_penalties_and_reused_start_search() {
    let mode = ends([3, 4, 9, 7]);
    for costs in [
        Costs { mismatch: 131, gaps: &[(12, 2), (0, 4)] },
        Costs { mismatch: 7, gaps: &[(5903, 503)] },
        Costs { mismatch: 301, gaps: &[(67, 313), (518, 123)] },
    ] {
        let mut a = costs.aligner();
        let mut t = [0; 113];
        for i in (0..t.len()).step_by(4) { t[i] = 255; }
        for q in [[255; 109], [0; 109]] {
            let hit = optimum(&q, &t, mode, costs).unwrap();
            for k in [usize::MAX, hit.score.saturating_sub(1), hit.score] {
                let expected = (hit.score <= k).then(|| hit.clone());
                assert_eq!(a.score_at_most(&q, &t, mode, k), Ok(expected.as_ref().map(|h| h.score)));
                assert_eq!(a.locate_at_most(&q, &t, mode, k), Ok(expected));
            }
        }
    }
}

#[test]
fn sentinel_must_remain_outside_the_price_domain() {
    let search = Search::new(&[0; 128], &[255; 128], Mode::Prefix).unwrap();
    let scoring = Scoring::new(7, [Gap { open: usize::MAX, extend: 1 }], usize::MAX);
    let mut ws = grid::Workspace::default();
    let mut trial = Trial::new(&search);
    assert!(trial.free_band::<1, false>(&mut ws, &search, scoring, usize::MAX).is_continue());
}

#[test]
fn sparse_work_can_defer_the_restart_but_cannot_change_its_price() {
    let (q, t) = ([0; 144], [255; 144]);
    let mode = ends([3, 4, 2, 7]);
    let costs = Costs { mismatch: 131, gaps: &[(12, 2), (0, 4)] };
    let expected = optimum(&q, &t, mode, costs).unwrap();
    let search = Search::new(&q, &t, mode).unwrap();
    let gaps = [Gap { open: 12, extend: 2 }, Gap { open: 0, extend: 4 }];
    let mut ws = grid::Workspace::default();
    for k in [expected.score, expected.score - 1, usize::MAX] {
        let mut trial = Trial::new(&search);
        let scoring = Scoring::new(131, gaps, k);
        let row = Band { lo: -70, hi: 70 };
        assert!(trial.due(row));
        assert!(trial.free_band::<2, false>(&mut ws, &search, scoring, k).is_continue());
        assert!(trial.remaining > 0);
        assert!((0..64).any(|_| trial.due(row)));
        let Break(hit) = trial.free_band::<2, false>(&mut ws, &search, scoring, k) else { panic!() };
        let answer = (expected.score <= k).then_some((expected.score, expected.query.end, expected.target.end));
        assert_eq!(hit.map(end), answer);
        assert!(!trial.due(row));
    }
}

#[test]
fn pure_diagonals_can_stop_at_a_chunk_boundary() {
    let q: Vec<_> = (0..130).collect();
    let mut t = vec![255; 2];
    t.extend_from_slice(&q);
    t.push(255);
    for i in [0, 63, 64, 129] { t[i + 2] = 255; }
    let mode = ends([2, 4, 2, 3]);
    let costs = Costs { mismatch: 2, gaps: &[(0, 257), (129, 217)] };
    let expected = optimum(&q, &t, mode, costs).unwrap();
    assert_eq!(expected.score, 8);
    let qr: Vec<_> = q.iter().rev().copied().collect();
    let tr: Vec<_> = t.iter().rev().copied().collect();
    let f = Search::new(&q, &t, mode).unwrap();
    let b = Search::new(&qr, &tr, mode).unwrap();
    for k in [7, 8, 9] {
        let want = (k >= 8).then_some((8, expected.query.end, expected.target.end));
        assert_eq!(f.ungapped::<false>(2, k).map(end), want);
        assert_eq!(b.ungapped::<true>(2, k).map(end), want);
    }
}

#[test]
fn shifted_literals_keep_the_sparse_solver() {
    let gaps = [Gap { open: 23, extend: 18 }, Gap { open: 1, extend: 22 }];
    // The full diagonal looks noisy after one insertion. A 24-byte
    // sample still occurs on the other side. Prices were independently
    // computed by scalar affine DP over the permitted roots.
    for (mut state, n, alphabet, score) in [
        (0xc00aa8660b5b1a00u64, 1312, 4, 541),
        (0x1fe04423b57ffade, 1681, 16, 645),
    ] {
        let mut draw = |n| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 36) as usize % n
        };
        let q: Vec<_> = (0..n).map(|_| draw(alphabet) as u8).collect();
        let mut t = q.clone();
        for _ in 0..1 + draw(10) { t[draw(n)] ^= 1; }
        let drift = draw(16) + 1;
        let at = 1 + draw(n - 1);
        t.splice(at..at, (0..drift).map(|_| draw(alphabet) as u8));
        let mode = ends([draw(4), draw(4), draw(7), draw(7)]);
        let search = Search::new(&q, &t, mode).unwrap();
        let mut trial = Trial::new(&search);
        let scoring = Scoring::new(1034, gaps, 2 * score);
        assert_eq!(trial.screen::<2, false>(&search, scoring, 2 * score), None);
        assert_eq!(trial.budget, None);
        let mut a = crate::affine::Aligner::two_piece(1034, gaps[0], gaps[1]).unwrap();
        for k in [score - 1, score, 2 * score] {
            assert_eq!(a.score_at_most(&q, &t, mode, k), Ok((score <= k).then_some(score)));
        }
    }
}

#[test]
fn common_short_words_can_hide_unrelated_binary_inputs() {
    let mut state = 0x7847f19cda0129b3u64;
    let mut bit = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 63) as u8
    };
    let q: Vec<_> = (0..1024).map(|_| bit()).collect();
    let t: Vec<_> = (0..1024).map(|_| bit()).collect();
    let (missing, words) = grid::disjoint(&q, &t);
    assert!(4 * missing <= words);
    let gaps = [Gap { open: 12, extend: 2 }, Gap { open: 0, extend: 4 }];
    let search = Search::new(&q, &t, ends([3, 4, 2, 7])).unwrap();
    let mut trial = Trial::new(&search);
    let scoring = Scoring::new(131, gaps, usize::MAX);
    assert_eq!(trial.screen::<2, false>(&search, scoring, usize::MAX), None);
    assert!(trial.budget.is_some());
    assert!(trial.remaining > 0);
}

#[test]
fn repriced_dense_lags_can_keep_the_rolling_band() {
    let q: Vec<_> = (0..121u8).collect();
    let t: Vec<_> = (0..128u8).map(|b| 255 - b).collect();
    let mode = ends([3, 4, 1, 2]);
    let costs = Costs { mismatch: 193, gaps: &[(11, 3), (0, 7)] };
    let original = Scoring::new(193, [Gap { open: 11, extend: 3 }, Gap { open: 0, extend: 7 }], 4096);
    let mut grid = grid::Workspace::default();
    for (q, t) in [(&q, &t), (&t, &q)] {
        let search = Search::new(q, t, mode).unwrap();
        let best = optimum(q, t, mode, costs).unwrap();
        for k in [best.score - 1, best.score, best.score + 1] {
            let (trial, unit) = original.reprice(k).unwrap();
            assert_eq!(unit, 1);
            let Break(hit) = Trial::repriced::<2, false>(&mut grid, &search, trial) else { panic!() };
            let expected = (k >= best.score).then_some((best.score, best.query.end, best.target.end));
            assert_eq!(hit.map(end), expected);
        }
        let short = original.reprice(31).unwrap().0;
        assert!(Trial::repriced::<2, false>(&mut grid, &search, short).is_continue());
        let similar = Search::new(q, q, mode).unwrap();
        let high = original.reprice(4096).unwrap().0;
        assert!(Trial::repriced::<2, false>(&mut grid, &similar, high).is_continue());
    }
}

#[test]
fn repriced_samples_change_only_the_choice_of_solver() {
    let mut grid = grid::Workspace::default();
    for n in [31, 32, 95, 96, 257] {
        let q = vec![0u8; n];
        let mut t = vec![255; n + 5];
        let mode = Mode::Global;
        let prices = Scoring::new(14, [Gap { open: 11, extend: 3 }, Gap { open: 0, extend: 7 }], 4096);
        for shared in [false, true] {
            // Every short word occurs in a single 8-byte stretch.
            if shared { t[2..10].fill(0); }
            let search = Search::new(&q, &t, mode).unwrap();
            let result = Trial::repriced::<2, false>(&mut grid, &search, prices);
            let minimum = if shared { 96 } else { 32 };
            assert_eq!(result.is_break(), n >= minimum);
            if let Break(hit) = result {
                let costs = Costs { mismatch: 193, gaps: &[(11, 3), (0, 7)] };
                let want = optimum(&q, &t, mode, costs).unwrap();
                assert_eq!(end(hit.unwrap()), (want.score, n, n + 5));
            }
        }
    }
}
