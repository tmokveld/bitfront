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
