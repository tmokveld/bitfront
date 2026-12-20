use super::*;
use crate::affine::{Error, Mode, tests::oracle::{Costs, check_global, global_score}};

fn check(q: &[u8], t: &[u8], costs: Costs<'_>, windows: bool) {
    let mut a = costs.aligner();
    let d = global_score(q, t, costs);
    assert_eq!(a.unit, 1);
    let gaps = [a.first, a.second.map_or(a.first, |s| s.gap)];
    let prices = Prices { x: a.mismatch, gaps, e: gaps[0].extend.min(gaps[1].extend) };
    for k in [d - 1, d, d + 1, usize::MAX] {
        let expected = (k >= d).then_some(d);
        let probe = if windows { prices.windows(q, t, k) } else { prices.symbols(q, t, k) };
        assert_eq!(probe, Break(expected), "{costs:?}");
        assert_eq!(a.insertion_groups(t, q, k), Break(expected));
    }
    check_global(&mut a, q, t, costs);
    check_global(&mut a, t, q, costs);
}

const SINGLE: Costs<'static> = Costs { mismatch: 3, gaps: &[(3, 1)] };
const DUAL: Costs<'static> = Costs { mismatch: 3, gaps: &[(1, 2), (4, 1)] };

#[test]
fn private_runs_on_both_axes() {
    let mut q: Vec<_> = (0..128).map(|i| i % 7).collect();
    let mut t = q.clone();
    q[0] = 255;
    q[127] = 255;
    q.splice(28..28, [255; 9]);
    for i in [96, 64, 32] { t.splice(i..i, [128; 64]); }
    for costs in [SINGLE, DUAL, Costs { mismatch: 3, gaps: &[(4, 1), (1, 2)] }] {
        check(&q, &t, costs, false);
    }
}

#[test]
fn shared_markers_and_a_failed_witness() {
    let mut q: Vec<_> = (0..160).map(|i| i % 11).collect();
    q[36..44].fill(255);
    q[91] = 254;
    let mut t = q.clone();
    q[0] = 254;
    q[159] = 254;
    for i in [160, 72, 0] { t.splice(i..i, [255; 127]); }
    let costs = Costs { mismatch: 2, ..DUAL };
    check(&q, &t, costs, false);
    let mut a = costs.aligner();
    q.swap(11, 12);
    assert_eq!(a.insertion_groups(&q, &t, usize::MAX), Continue(()));
    check_global(&mut a, &q, &t, costs);
    q.swap(11, 12);
    check_global(&mut a, &q, &t, costs);
}

#[test]
fn tighter_separator_distinguishes_two_nearby_insertions() {
    let q = [0; 144];
    let mut t = q.to_vec();
    for i in [144, 2, 0] { t.splice(i..i, [255; 100]); }
    let costs = Costs { mismatch: 2, ..SINGLE };
    let prices = Prices { x: 2, gaps: [Gap { open: 3, extend: 1 }; 2], e: 1 };
    let marks = t.iter().map(|&c| usize::from(c == 255));
    // At price 308 a single opening allows two unmatched bytes.
    // Charging the two certain openings leaves room for just one.
    assert_eq!(prices.groups(marks.clone(), 2, 2), 6);
    assert_eq!(prices.groups(marks, 1, 2), 9);
    check(&q, &t, costs, false);
}

#[test]
fn interrupted_windows_and_colliding_hashes() {
    let q: Vec<_> = (0..192).map(|i| (i / 2) % 2).collect();
    let mut t = q.clone();
    for i in [192, 96, 0] {
        t.splice(i..i, (0..192).map(|j| 1 - j % 2));
    }
    check(&q, &t, SINGLE, true);
    check(&q, &t, DUAL, true);

    // Both hashes collide with zero. No actual equality is inferred.
    let word = [0, 61, 115, 55, 153, 225, 131, 222, 241];
    let words = Words::new(&[0; 9]);
    assert!(words.missing_ends(&word).all(|x| !x));
    let mut t = q.clone();
    t.splice(64..64, word.repeat(20));
    check_global(&mut DUAL.aligner(), &q, &t, DUAL);
}

#[test]
fn unsupported_prices_leave_overflow_to_the_solver() {
    let mut a = Aligner::new(usize::MAX, usize::MAX, usize::MAX - 1).unwrap();
    let (q, t) = ([0; 64], [255; 256]);
    assert_eq!(a.insertion_groups(&q, &t, usize::MAX), Continue(()));
    assert_eq!(a.score(&q, &t, Mode::Global), Err(Error::ScoreOverflow));
    assert_eq!(a.score_at_most(&q, &t, Mode::Global, usize::MAX), Ok(None));
}

#[test]
fn marked_chunks_preserve_separators_and_premiums() {
    let prices = Prices {
        x: 3, e: 1, gaps: [Gap { open: 2, extend: 2 }, Gap { open: 19, extend: 1 }],
    };
    let mut insert = [false; 256];
    insert[0] = true;
    insert[255] = true;
    for n in [1, 15, 16, 17, 31, 32, 33, 128] {
        let mut t = vec![0; n];
        t.extend_from_slice(&[1, 255, 1, 2]);
        t.extend(std::iter::repeat_n(255, n));
        t.extend(std::iter::repeat_n(0, n));
        t.extend_from_slice(&[2, 1, 255]);
        let chunks = marked_chunks(&t, &insert);
        let bytes: Vec<_> = chunks.clone().flat_map(|(b, n)| std::iter::repeat_n(b, n.max(1))).collect();
        assert_eq!(bytes, t);
        for separator in 0..=3 {
            for discount in [0, 1, 16, 17, 31, 128] {
                let singles = t.iter().map(|&c| usize::from(insert[c as usize]));
                assert_eq!(
                    prices.groups(chunks.clone().map(|(_, n)| n), separator, discount),
                    prices.groups(singles, separator, discount),
                );
            }
        }
    }
}
