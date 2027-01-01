use super::*;

// Enumerate every emission length in 0..=2 independently at each
// position. No shared prefixes, row normalizations or backward table.
fn probability(w: &[u8], r: &[u8], p: Rates) -> f64 {
    let mut result = 0.;
    for mut code in 0..3usize.pow(w.len() as u32) {
        let mut remaining = r;
        let mut mass = 1.;
        for &byte in w {
            let len = code % 3;
            code /= 3;
            if len > remaining.len() {
                mass = 0.;
                break;
            }
            mass *= match &remaining[..len] {
                [] => p.drop,
                [x] if *x == byte => 1. - p.drop - p.add - p.sub,
                [_] => p.sub,
                [x, y] => {
                    let mut pair = 0.01 / 4.;
                    if *x == byte {
                        pair += 0.99 * (1. - p.copy) * p.first / 2.;
                    }
                    if *y == byte {
                        pair += 0.99 * (1. - p.copy) * (1. - p.first) / 2.;
                    }
                    if *x == byte && *y == byte {
                        pair += 0.99 * p.copy;
                    }
                    p.add * pair
                }
                _ => unreachable!(),
            };
            remaining = &remaining[len..];
        }
        if remaining.is_empty() {
            result += mass;
        }
    }
    result
}

fn words(n: usize) -> Vec<Vec<u8>> {
    (1..1usize << (n + 1))
        .map(|mut bits| {
            let mut word = vec![];
            while bits > 1 {
                word.push((bits & 1) as u8);
                bits >>= 1;
            }
            word
        })
        .collect()
}

#[test]
fn whole_word_probabilities_and_rescored_edits() {
    let mut tmp = Workspace::default();
    let p = Rates { drop: 0.12, add: 0.17, sub: 0.09, copy: 0.4, first: 0.83 };
    for w in words(3) {
        let m = w.len();
        for r in words(4) {
            let z = probability(&w, &r, p);
            let mut events = vec![];
            if m >= 2 {
                for active in [0, 2] {
                    events.push(CopyChange { pos: 0, span: 2, active, gain: 0 });
                }
            }
            let mut scores = Scores::new(&w, &[0, 1], events).unwrap();
            let ok = scores.observe(&w, &r, 10, p.kernel(2), &vec![1.; m], &mut tmp).unwrap();
            assert_eq!(ok, z > 0.);
            if !ok {
                continue;
            }
            assert!((scores.log - z.ln()).abs() < 1e-11);
            assert!((scores.amounts.total - m as f64).abs() < 1e-11);
            for (Reverse(score), i, len, insert) in scores.offers(&w, i64::MIN).unwrap() {
                let mut next = w.clone();
                next.splice(i..i + len, insert.iter().copied());
                let target = probability(&next, &r, p);
                let expected = ((target / z).max(1e-50).ln() * 4096.).round() as i64;
                assert_eq!(score, expected, "{w:?} -> {next:?} on {r:?}");
            }
        }
    }
}

// Check every possible boundary cut of a small row against individual
// emissions. Use distinct neighbors so a one-cell shift cannot cancel.
#[test]
fn incomplete_windows_match_scalar_cells() {
    let bytes = [0, 255, 255, 45, 0, 45];
    let values: Vec<f64> = (1..=bytes.len() + 4).map(|i| i as f64 / 11.).collect();
    let p = Rates { drop: 0.11, add: 0.23, sub: 0.07, copy: 0.61, first: 0.37 }.kernel(4);
    for n in 0..=bytes.len() {
        let read = &bytes[..n];
        for byte in [0, 255, 45, 77] {
            for lo in 0..=n {
                for hi in lo + 1..=n + 1 {
                    let mut forward = vec![f64::NAN; hi - lo];
                    let mut backward = forward.clone();
                    p.advance(byte, read, lo, &values[lo..], &mut forward);
                    p.retreat(byte, read, lo, &values, &mut backward);
                    for j in lo..hi {
                        let mut a = values[j + 2] * p.drop;
                        if j > 0 {
                            a += values[j + 1] * p.single(byte, read[j - 1]);
                        }
                        if j > 1 {
                            a += values[j] * p.pair(byte, read[j - 2], read[j - 1]);
                        }
                        let mut b = p.drop * values[j];
                        if j < n {
                            b += p.single(byte, read[j]) * values[j + 1];
                        }
                        if j + 1 < n {
                            b += p.pair(byte, read[j], read[j + 1]) * values[j + 2];
                        }
                        assert_eq!(forward[j - lo].to_bits(), a.to_bits());
                        assert_eq!(backward[j - lo].to_bits(), b.to_bits());
                    }
                }
            }
        }
    }
}

#[test]
fn likelihood_reuses_two_rows_through_changes_of_band_and_length() {
    let mut work = Workspace::default();
    let ch = Rates::balanced(0.17).kernel(4);
    let w: Vec<_> = (0..41).map(|i| (i * 5 % 4) as u8).collect();
    let r: Vec<_> = (0..83).map(|i| (i * 3 % 4) as u8).collect();
    for radius in [0, 4, 1, 17, 6] {
        for m in [0, 1, 7, 30, 41, 20, 2] {
            for n in [2 * m + 1, 2 * m, m + 1, m, m / 2, 1, 0] {
                let want = work.forward::<true>(&w[..m], &r[..n], radius, ch).unwrap();
                let got = work.likelihood(&w[..m], &r[..n], radius, ch).unwrap();
                assert_eq!(got.map(f64::to_bits), want.map(f64::to_bits));
                if n <= 2 * m {
                    assert_eq!(work.rows.len(), 2 * (work.width + 4));
                }
            }
        }
    }
    assert_eq!(work.defer(usize::MAX), Err(super::super::InputTooLong));
}
