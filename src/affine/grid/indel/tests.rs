use super::*;
use crate::affine::{Mode, tests::oracle::{Costs, check, check_global, global_score}};

const UNIT: Costs<'static> = Costs { mismatch: 2, gaps: &[(0, 1)] };

#[test]
fn either_direction_and_partial_last_words() {
    let mut state = 317u64;
    let mut draw = |alphabet| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) as usize % alphabet) as u8
    };
    let mut ws = Workspace::default();
    for (n, m) in [(1, 1), (63, 24), (64, 63), (65, 65), (127, 113), (128, 64), (129, 126), (287, 261)] {
        for alphabet in [2, 4, 256] {
            let q: Vec<_> = (0..n).map(|_| draw(alphabet)).collect();
            let t: Vec<_> = (0..m).map(|_| draw(alphabet)).collect();
            let d = global_score(&q, &t, UNIT);
            let delta = n - m;
            assert_eq!(d % 2, delta % 2);
            for k in [delta, d.saturating_sub(1).max(delta), d, n + m] {
                let expected = (k >= d).then_some(d);
                let width = 1 + (k - delta) / 2;
                let mut h = vec![0; 2 * width];
                assert_eq!(meet(&q, &t, delta, &mut h, false), expected);
                h.fill(0);
                assert_eq!(forward(&q, &t, delta, &mut h[..width]), expected);
                assert_eq!(stripes(&q, &t, k, &mut vec![0; m]), expected);
                assert_eq!(ws.indel(&q, &t, k).unwrap(), expected);
            }
        }
    }
}

#[test]
fn scale_and_reuse_after_stripes_and_meetings() {
    for costs in [
        UNIT, Costs { mismatch: 7, gaps: &[(0, 3)] },
        Costs { mismatch: 16, gaps: &[(0, 8), (13, 8)] },
    ] {
        let mut a = costs.aligner();
        let q = [255; 325];
        let t = [0; 270];
        check_global(&mut a, &q, &t, costs);
        let t = [0; 4097];
        let mut u = t;
        u[0] = 255;
        u[4096] = 255;
        let d = 4 * costs.gap(1);
        assert_eq!(a.score(&u, &t, Mode::Global), Ok(d));
        assert_eq!(a.score_at_most(&u, &t, Mode::Global, d - 1), Ok(None));
        assert_eq!(a.locate_at_most(&u, &t, Mode::Global, d).unwrap().unwrap().score, d);
        check_global(&mut a, &t[..257], &q, costs);
        check(&mut a, b"abcabc", b"cbaabcab", Mode::Infix, costs);
    }
}

#[test]
fn only_the_optimum_needs_to_fit() {
    let half = usize::MAX / 2;
    for slope in [half, half + 1] {
        let costs = Costs { mismatch: usize::MAX, gaps: &[(0, slope)] };
        let mut a = costs.aligner();
        check(&mut a, b"a", b"b", Mode::Global, costs);
        check(&mut a, b"aa", b"bb", Mode::Global, costs);
    }
}

#[test]
fn a_too_narrow_frontier_cannot_reject_a_larger_budget() {
    let mut ws = Workspace::default();
    for (n, changed, drift) in [(9000, 1024, 0), (4096, 16, 1207)] {
        let mut q: Vec<_> = (0..n).map(|i| (i % 251) as u8).collect();
        let mut t = q.clone();
        // Every changed position forces one target-only byte and a
        // compensating query-only byte in addition to the displacement.
        for k in 0..changed { t[k * (n - 1) / (changed - 1)] = 255; }
        q.splice(n / 2..n / 2, std::iter::repeat_n(0, drift));
        let d = drift + 2 * changed;
        assert_eq!(ws.indel(&q, &t, d - 1).unwrap(), None);
        assert_eq!(ws.indel(&q, &t, n * 2 + drift).unwrap(), Some(d));
    }
}

#[test]
fn dense_ends_only_abandon_a_speculative_meeting() {
    let q: Vec<_> = (0..1024).map(|i| (i % 251) as u8).collect();
    let mut t = q.clone();
    for i in 0..34 {
        t[4 * i] = 255;
        t[1023 - 4 * i] = 255;
    }
    // A long matching interior can still settle a slow start.
    assert_eq!(meet(&q, &t, 0, &mut [0; 256], true), Some(136));
    for i in 0..52 { t[192 + 12 * i] = 255; }
    // Every 255 requires a deletion and a compensating insertion.
    // The speculative meeting now gives up even though its full width
    // admits the optimum. The complete solver must still return it.
    assert_eq!(meet(&q, &t, 0, &mut [0; 256], true), None);
    assert_eq!(meet(&q, &t, 0, &mut [0; 256], false), Some(240));
    let mut ws = Workspace::default();
    assert_eq!(ws.indel(&q, &t, 2048).unwrap(), Some(240));
    assert_eq!(ws.indel(&q, &t, 239).unwrap(), None);
    assert_eq!(ws.indel(&q, &t, 240).unwrap(), Some(240));
}
