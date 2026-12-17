use super::{grid::*, *};
use crate::tests::oracle::{Anchor, replay, scalar, scalar_row};

// Recompute a rectangle cold with scalar DP, independent of lane boundaries
// and extension order. Check each discarded tail, not just every 128th one.
pub(super) fn audit_block(
    a: &Search<'_>, k: usize, old: &Edge, edge: &Edge, horiz: &[H], cut: i32,
) {
    let start = k * STEP;
    let l = edge.first * W;
    let stop = (edge.last() * W).min(a.t.len());
    let at = |j: usize| old.value(j.min(old.last() * W)) + j.saturating_sub(old.last() * W) as i32;
    let mut row: Vec<_> = (l..=stop).map(at).collect();
    let delta = a.t.len() as i32 - a.q.len() as i32;
    let label = |i: usize, j: usize, g: i32, next: usize| {
        let z = j as i32 - i as i32;
        let mut fuel = usize::MAX;
        g + a.proof.bound(next, z, z, delta, &mut fuel).unwrap()
    };
    for j in old.first * W..l {
        assert!(label(start, j, at(j), k) >= cut);
    }
    for (x, d) in horiz.iter().enumerate() {
        let i = start + x;
        let last = *row.last().unwrap();
        if stop < a.t.len() {
            assert!(label(i, stop, last, k + 1) >= cut);
        }
        let mut diag = row[0];
        row[0] += 1;
        for y in 1..row.len() {
            let cur = (row[y] + 1).min(row[y - 1] + 1).min(diag + i32::from(a.q[i] != a.t[l + y - 1]));
            diag = row[y];
            row[y] = cur;
        }
        if stop == edge.last() * W {
            assert_eq!(row.last().unwrap() - last, d.value());
        }
    }
    for (r, v) in row.into_iter().enumerate() {
        assert_eq!(v, edge.value(l + r), "{k} {r}");
    }
}

pub(super) fn draw(n: usize) -> Vec<u8> {
    let mut x = 78914323u32;
    (0..n).map(|_| {
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        [0, 127, 193, 255][x as usize % 4]
    }).collect()
}

fn check(q: &[u8], t: &[u8], reverse: bool) {
    let d = scalar(q, t);
    if q.is_empty() {
        assert!(attempt(q, t, 0, true).is_none());
        replay(Anchor::Global, q, t, &crate::align(q, t).unwrap(), d);
        return;
    }
    let (mut g, _) = evidence::guide(q, t).unwrap();
    let mut fuel = usize::MAX;
    g.build(q, t, &mut fuel).unwrap();
    assert!(g.lower() <= d && d <= g.upper);
    let rev: Vec<_> = t.iter().rev().copied().collect();
    for (k, piece) in g.pieces.iter().enumerate() {
        let i = k * STEP;
        let before = scalar_row(&q[..i], t);
        let suffix = scalar_row(&q[i..].iter().rev().copied().collect::<Vec<_>>(), &rev);
        for (j, &cost) in before.iter().enumerate() {
            let z = j as i32 - i as i32;
            let mut fuel = usize::MAX;
            let h = g.bound(k, z, z, t.len() as i32 - q.len() as i32, &mut fuel).unwrap() as usize;
            let best = suffix[t.len() - j];
            // The evidence is conditional on total cost <= U.
            if cost + best <= g.upper {
                assert!(h <= best && piece.floor as usize <= best);
            }
        }
    }
    for limit in [0, d, d.saturating_sub(1), usize::MAX] {
        for path in [false, true] {
            let (proof, _) = evidence::guide(q, t).unwrap();
            let budget = Budget { audit: true, ..BUDGET };
            match solve(q, t, limit, path, proof, reverse, budget).expect("no refusal on tiny inputs") {
                Answer::Path(a) => {
                    assert!(path && limit >= d);
                    replay(Anchor::Global, q, t, &a, d);
                }
                Answer::Score(x) => {
                    assert!(!path && limit >= d);
                    assert_eq!(x, d);
                }
                Answer::Miss => assert!(limit < d),
            }
        }
    }
}

#[test]
fn binary_cutoffs_and_literal_bytes() {
    let texts: Vec<Vec<u8>> = (1u32..32)
        .map(|v| (0..v.ilog2()).map(|i| ((v >> i) & 1) as u8).collect()).collect();
    for q in &texts {
        for t in &texts { check(q, t, false); }
    }
    for n in [31, 32, 33, 63, 64, 65, 127, 128, 129, 255, 256, 257, 511, 512, 513] {
        let q = draw(n);
        let mut t = q.clone();
        t[0] = 127;
        t[n - 1] = 255;
        t.splice(n / 2..n / 2, [0, 255, 0]);
        check(&q, &t, false);
        check(&t, &q, true);
    }
    for edits in [63, 64, 65] {
        let q = vec![0; STEP];
        let mut t = q.clone();
        t[..edits].fill(255);
        assert_eq!(scalar(&q, &t), edits);
        check(&q, &t, false);
    }
}

#[test]
fn a_late_improvement_replaces_the_pilot_and_its_boundaries() {
    let q = draw(1651);
    let mut t = q[..512].to_vec();
    t.extend([255; 270]);
    t.extend_from_slice(&q[512..q.len() - 270]);
    let d = scalar(&q, &t);
    let (mut p, _) = evidence::guide(&q, &t).unwrap();
    // Force a misleading but attainable diagonal guide. The optimum needs
    // to leave the pilot near a query cut, then come back into the band.
    p.upper = q.len();
    for (k, a) in p.pieces.iter_mut().enumerate() {
        a.end = ((k + 1) * STEP).min(t.len()) as u32;
    }
    let mut fuel = usize::MAX;
    p.build(&q, &t, &mut fuel).unwrap();
    let profile = Profile::new(&t).unwrap();
    let search = Search { q: &q, t: &t, proof: p, profile: &profile };
    let mut budget = Budget { audit: true, ..BUDGET };
    let pilot = search.pass(None, None, &mut budget).unwrap();
    assert!(pilot > d);
    let (v, sites) = search.certify(pilot, usize::MAX, true, &mut budget).unwrap();
    assert_eq!(d, v);
    let hit = recover::recover(&q, &t, &profile, &sites, v, budget.refill).unwrap();
    replay(Anchor::Global, &q, &t, &hit, d);
}

#[test]
fn free_infix_matches_still_have_to_pay_between_hulls() {
    let q = draw(3 * STEP);
    let mut t = q.clone();
    t.splice(STEP..STEP, [255; 256]);
    let (mut p, _) = evidence::guide(&q, &t).unwrap();
    let mut fuel = usize::MAX;
    p.build(&q, &t, &mut fuel).unwrap();
    // Every piece occurs verbatim. A competitor must nevertheless leave
    // a cheap hull or move between the two separated groups of matches.
    assert!(p.pieces.iter().all(|a| a.floor == 0));
    assert!((1..=256).contains(&p.lower()));
    check(&q, &t, false);
}

#[test]
fn misplaced_guide_can_resynchronize_before_spending_the_forward_budget() {
    let q = draw(24 * STEP);
    let mut t = q.clone();
    for i in [0, t.len() - 1] { t[i] = if q[i] == 0 { 255 } else { 0 }; }
    let mut proof = evidence::guide(&q, &t).unwrap().0;
    // A jump to the wrong copy carries on for many cuts before rejoining.
    // The trivial script is still attainable; the two edits at the ends
    // are necessary, and each interior piece has a cheap local placement.
    for (k, p) in proof.pieces[2..20].iter_mut().enumerate() {
        p.end = ((k + 7) * STEP).min(20 * STEP) as u32;
    }
    proof.upper = q.len();
    // Two passes over four lanes per piece plus a lane at each wall.
    let budget = Budget { words: 2 * 2 * 6 * q.len(), ..BUDGET };
    let Some(Answer::Path(hit)) = solve(&q, &t, usize::MAX, true, proof, false, budget) else { panic!() };
    replay(Anchor::Global, &q, &t, &hit, 2);
}

#[test]
fn duplicated_gap_with_empty_guide_spans_in_both_orientations() {
    let q = draw(9 * STEP + 37);
    let mut t = q.clone();
    let d = 5 * STEP;
    t.splice(2 * STEP..2 * STEP, q[..d].iter().copied());
    // The length difference is attainable, independent of where the
    // guide puts the jump. Reflection moves the partial tail to the front.
    for (a, b) in [(&q, &t), (&t, &q)] {
        for reverse in [false, true] {
            for k in [0, d - 1, d, usize::MAX] {
                let mut proof = evidence::guide(a, b).unwrap().0;
                proof.upper = d;
                for (i, s) in proof.pieces.iter_mut().enumerate() {
                    s.end = if i == 0 { 0 } else { b.len() as u32 };
                }
                match solve(a, b, k, true, proof, reverse, BUDGET).unwrap() {
                    Answer::Miss => assert!(k < d),
                    Answer::Path(hit) => {
                        assert!(k >= d);
                        replay(Anchor::Global, a, b, &hit, d);
                    }
                    Answer::Score(_) => unreachable!(),
                }
            }
        }
    }
}

#[test]
fn reflected_guide_may_be_the_only_optimum_outside_the_pilot() {
    // A valid first piece ends at (512,768). Reblocking after reflection
    // places the next top wall at 640. The pilot pays 257, though the
    // original 256 deletions remain attainable. Pruning ties at U loses it.
    let q = vec![0; 513];
    let t = [&[1; 256][..], &q].concat();
    let make = || {
        let (mut p, _) = evidence::guide(&q, &t).unwrap();
        p.pieces[0].end = 768;
        p.upper = 256;
        p
    };
    let mut p = make();
    p.mirror(q.len(), t.len());
    let rt: Vec<_> = t.iter().rev().copied().collect();
    let profile = Profile::new(&rt).unwrap();
    let search = Search { q: &q, t: &rt, proof: p, profile: &profile };
    let mut budget = Budget { audit: true, ..BUDGET };
    assert_eq!(search.pass(None, None, &mut budget), Some(257));
    let Some(Answer::Path(hit)) = solve(&q, &t, 256, true, make(), true, budget) else { panic!() };
    replay(Anchor::Global, &q, &t, &hit, 256);
    assert!(matches!(solve(&q, &t, 255, false, make(), true, budget), Some(Answer::Miss)));
    let q = draw(531);
    let mut t = q.clone();
    t.splice(511..511, [255; 181]);
    check(&t, &q, true);
    check(&q, &t, true);
}

#[test]
fn witness_horizon_and_interrupted_enumeration() {
    for n in [65, 129, 516] {
        let q = draw(n);
        let mut t = q[5..].to_vec();
        t.extend([0; 5]);
        let (mut p, _) = evidence::guide(&q, &t).unwrap();
        p.upper = n;
        let mut fuel = usize::MAX;
        p.build(&q, &t, &mut fuel).unwrap();
        for (k, x) in p.pieces.iter().enumerate() {
            let cut = k * STEP;
            let a = &q[cut..q.len().min(cut + STEP)];
            for j in 0..=t.len() {
                // Only lengths near a.len() can beat the skip price.
                let end = (j + a.len() + x.skip as usize).min(t.len());
                if end - j + (x.skip as usize) < a.len() { continue; }
                for (len, &cost) in scalar_row(a, &t[j..end]).iter().enumerate() {
                    assert!(cost >= x.floor as usize);
                    if cost < x.skip as usize {
                        let z = j as i32 - cut as i32;
                        assert!((x.lo..=x.hi).contains(&z));
                        assert!((x.lo..=x.hi).contains(&(z + len as i32 - a.len() as i32)));
                    }
                }
            }
        }
    }
    let q = vec![1; 2049];
    let (mut p, _) = evidence::guide(&q, &q).unwrap();
    p.upper = q.len();
    let mut fuel = usize::MAX;
    p.build(&q, &q, &mut fuel).unwrap();
    // Even the position price must be erased when a chain is interrupted.
    assert!(p.pieces.iter().all(|a| a.skip == 0 && a.floor == 0));
}

#[test]
fn spent_resources_never_prove_a_miss_or_force_score_history() {
    let q = draw(1537);
    let mut t = q.clone();
    t.splice(513..513, [0; 94]);
    let run = |path, budget| {
        let (p, _) = evidence::guide(&q, &t).unwrap();
        solve(&q, &t, usize::MAX, path, p, false, budget)
    };
    for budget in [
        Budget { words: 0, ..BUDGET }, Budget { transitions: 0, ..BUDGET },
        Budget { history: 0, ..BUDGET }, Budget { refill: 0, ..BUDGET },
    ] {
        assert!(run(true, budget).is_none());
    }
    let (p, _) = evidence::guide(&q, &t).unwrap();
    let profile = Profile::new(&t).unwrap();
    let search = Search { q: &q, t: &t, proof: p, profile: &profile };
    let mut budget = BUDGET;
    assert!(search.pass(None, None, &mut budget).is_some());
    let only_pilot = Budget { words: BUDGET.words - budget.words, ..BUDGET };
    for path in [false, true] { assert!(run(path, only_pilot).is_none()); }
    assert!(alloc::<u128>(usize::MAX).is_none());
    let score = run(false, Budget { history: 0, refill: 0, ..BUDGET });
    assert!(matches!(score, Some(Answer::Score(94))));
}

#[test]
fn short_handoff_and_tail_gap_in_both_directions() {
    let q = draw(65537);
    let mut t = q.clone();
    t.extend([193; 8192]);
    assert!(evidence::guide(&q, &t).unwrap().1);
    for (a, b) in [(&q, &t), (&t, &q)] {
        let Probe::Hit(hit) = align(a, b, usize::MAX) else { panic!() };
        replay(Anchor::Global, a, b, &hit, 8192);
        assert!(matches!(score(a, b, usize::MAX), Probe::Hit(8192)));
        assert!(matches!(score(a, b, 8192 + 2047), Probe::Switch(_)));
    }
    let near = &t[..q.len() + 1023];
    let Probe::Hit(hit) = align(&q, near, 1023 + 2048) else { panic!() };
    replay(Anchor::Global, &q, near, &hit, 1023);
    assert!(matches!(score(near, &q, 1023 + 2048), Probe::Hit(1023)));
    assert!(matches!(score(&q[..65535], &t, usize::MAX), Probe::Switch(_)));
}

#[test]
fn worker_reentry_after_decline_and_outlier() {
    use crate::batch::{Aligner, Scoring};
    let mut a = Aligner::new(Scoring::Levenshtein {
        mode: crate::affine::Mode::Global, max_distance: None,
    }).unwrap();
    let q: Vec<_> = (0..132000).map(|i| (i % 7) as u8).collect();
    let mut t = q.clone();
    for i in (0..q.len()).step_by(24) { t[i] = 255; }
    *t.last_mut().unwrap() = 255;
    let d = t.iter().filter(|&&x| x == 255).count();
    assert!(matches!(align(&q, &t, usize::MAX), Probe::Switch(_)));
    for (x, y, z) in [(&q[..], &t[..], d), (b"aa", b"a", 1), (&t, &q, d), (b"x\0", b"\xff\0", 1)] {
        assert_eq!(a.score(x, y).unwrap(), Some(z));
        let hit = a.align(x, y).unwrap().unwrap();
        assert_eq!(hit.query, 0..x.len());
        replay(Anchor::Global, x, y, &Alignment { target: hit.target, score: hit.score, runs: hit.runs }, z);
    }
}
