use super::*;
use crate::affine::{Alignment, Mode::Global, grid::Region, tests::observe};
use crate::affine::tests::oracle::{Costs, check_global, global_score, optimum, replay};

const PRICES: &[Costs<'_>] = &[
    Costs { mismatch: 4, gaps: &[(6, 2)] },
    Costs { mismatch: 4, gaps: &[(6, 2), (24, 1)] },
    Costs { mismatch: 6, gaps: &[(4, 3), (24, 2)] },
    Costs { mismatch: 7, gaps: &[(3, 1), (0, 3)] },
    Costs { mismatch: 127, gaps: &[(125, 1), (0, 1)] },
    Costs { mismatch: 128, gaps: &[(0, 63), (63, 1)] },
];

fn compare(ws: &mut Workspace, q: &[u8], t: &[u8], p: usize, costs: Costs<'_>) -> bool {
    let a = costs.aligner();
    let model = Model::new(&a).unwrap();
    let (value, work) = observe(|| ws.fold::<false>(model, q, t, p).unwrap());
    assert_eq!(work, 0);
    assert!(ws.period.is_none());
    assert_eq!(ws.fold::<true>(model, q, t, p), Ok(value));
    let Some(k) = value else {
        assert!(ws.period.is_none());
        return false;
    };
    let score = k * a.unit;
    assert_eq!(score, global_score(q, t, costs), "{q:?} {t:?} {costs:?} p={p}");
    if q.len() <= 7 { assert_eq!(optimum(q, t, Global, costs).unwrap().score, score); }
    for (q, t) in [(q, t), (t, q)] {
        let mut runs = Vec::new();
        let region = Region::Global { prefix: 0, suffix: 0 };
        let mut summary = ws.trace(model, region, q, t, k, Some(&mut runs)).unwrap();
        summary.score *= a.unit;
        runs.reverse();
        let path = Alignment { query: 0..q.len(), target: 0..t.len(), score, runs };
        assert_eq!(replay(q, t, Global, costs, &path), summary);
    }
    true
}

#[test]
fn a_better_residue_walk_may_exceed_the_available_length() {
    let costs = Costs { mismatch: 4, gaps: &[(0, 1)] };
    let model = Model::new(&costs.aligner()).unwrap();
    let best = solve::<false, false>(model, b"aba", b"bb", 2, model.first, &mut []);
    assert_eq!((best.price, best.span), (1, 5));
    assert_eq!(global_score(b"aba", b"bb", costs), 3);
    let mut ws = Workspace::default();
    assert!(compare(&mut ws, b"ababa", b"bb", 2, costs));
    assert!(!compare(&mut ws, b"aba", b"bb", 2, costs));
}

#[test]
fn short_periods_allow_incomplete_turns_and_both_vertical_pieces() {
    let mut ws = Workspace::default();
    let mut accepted = 0;
    for n in 2..=6 {
        for p in 1..=3.min(n) {
            for word in 0..1 << p {
                let q: Vec<_> = (0..n).map(|i| if word & (1 << (i % p)) == 0 { 0 } else { 255 }).collect();
                for bits in 2..1u32 << n {
                    let t: Vec<_> = (0..bits.ilog2()).map(|i| if bits & (1 << i) == 0 { 0 } else { 255 }).collect();
                    for &costs in PRICES {
                        accepted += usize::from(compare(&mut ws, &q, &t, p, costs));
                    }
                }
            }
        }
    }
    assert!(accepted > 5000);
}

#[test]
fn a_period_must_hold_to_the_end_and_leave_no_history_after_scoring() {
    let costs = PRICES[1];
    let mut a = costs.aligner();
    let model = Model::new(&a).unwrap();
    let mut ws = Workspace::default();
    let mut q: Vec<_> = (0..4103).map(|i| (i % 64) as u8).collect();
    let t: Vec<_> = (0..137).map(|i| ((5 * i + 1) % 64) as u8).collect();
    assert!(ws.period::<true>(model, &q, &t).unwrap().is_some());
    assert_eq!(ws.period.as_ref().unwrap().p, 64);
    assert!(ws.period::<false>(model, &t, &q).unwrap().is_some());
    assert!(ws.period.is_none());
    q[4102] ^= 1;
    assert_eq!(ws.period::<false>(model, &q, &t), Ok(None));
    q[4102] ^= 1;
    let framed = |s: &[u8]| [b"left".as_slice(), s, b"right"].concat();
    let (q, t) = (framed(&q), framed(&t));
    let short = [4, 0, 0xff].repeat(185);
    assert!(ws.period::<true>(model, &short, &t).unwrap().is_some());
    check_global(&mut a, &short, &t, costs);
    for (q, t) in [(&q, &t), (&t, &q)] {
        let (_, paths) = observe(|| {
            a.score(q, t, Global).unwrap();
            a.locate(q, t, Global).unwrap();
        });
        assert_eq!(paths, 0);
        check_global(&mut a, q, t, costs);
    }
}

#[test]
#[ignore = "larger period and price campaign"]
fn random_periods_against_absolute_costs() {
    let trials = std::env::var("PERIOD_TRIALS").map_or(20_000, |v| v.parse().unwrap());
    let mut seed = std::env::var("PERIOD_SEED").map_or(241791u64, |v| v.parse().unwrap());
    let mut pick = |n| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed as usize % n
    };
    let mut ws = Workspace::default();
    let mut accepted = 0;
    for step in 0..trials {
        let p = 1 + pick(if step % 3 == 0 { MAX } else { 11 });
        let n = p + 1 + pick(100);
        let m = 1 + pick(n - 1);
        let alphabet = [2, 4, 256][pick(3)];
        let motif: Vec<_> = (0..p).map(|_| pick(alphabet) as u8).collect();
        let q: Vec<_> = (0..n).map(|i| motif[i % p]).collect();
        let t: Vec<_> = (0..m).map(|i| if pick(4) < step % 4 { q[i] } else { pick(alphabet) as u8 }).collect();
        let gaps = [(pick(32), 1 + pick(20)), (pick(32), 1 + pick(20))];
        let mut costs = Costs { mismatch: 1 + pick(255), gaps: &gaps };
        if step % 2 == 0 { costs = PRICES[pick(PRICES.len())]; }
        accepted += usize::from(compare(&mut ws, &q, &t, p, costs));
    }
    eprintln!("{accepted} attaining walks in {trials} trials");
    assert!(accepted > trials / 2);
}
