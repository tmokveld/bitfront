#![no_main]

use bitfront::{InfixBatch, infix_pair_endpoints_at_most};
use bitfront::search::{Mode, Options, Overhang, Searcher, Strand};
use bitfront_fuzz::{pair, unit::{Anchor, replay_by, scalar_by, scalar_from}};
use libfuzzer_sys::fuzz_target;
use std::ops::ControlFlow::Continue;

fn endpoints(q: &[u8], t: &[u8], k: usize) {
    let reverse: Vec<_> = q.iter().rev().copied().collect();
    let queries = [q, &reverse];
    let rows = queries.map(|pattern| scalar_from(pattern, t, vec![0; t.len() + 1]));
    // The two streams may interleave, but not skip, repeat or reorder ends.
    let expected = || rows.each_ref().map(|row| {
        row.iter().copied().enumerate().filter(|&(_, score)| score <= k)
    });
    let mut pair = expected();
    infix_pair_endpoints_at_most(queries, t, k, |i, end, score| {
        assert_eq!(pair[i].next(), Some((end, score)));
    }).unwrap();
    assert!(pair.iter_mut().all(|it| it.next().is_none()));
    if (1..=64).contains(&q.len()) {
        // Cross a packed group with duplicate lanes for four-byte pieces,
        // including literal bytes that collide in the two-bit projection.
        let lanes = if (2..=5).contains(&k) && q.len() / (k + 1) == 4 { 16 } else { 2 };
        let panel = std::array::from_fn::<_, 16, _>(|i| queries[i % 2]);
        let panel = InfixBatch::new(&panel[..lanes], k).unwrap();
        let mut batch = std::array::from_fn::<_, 16, _>(|i| {
            rows[i % 2].iter().copied().enumerate().filter(|&(_, score)| score <= k)
        });
        let flow = panel.endpoints(t, |i, end, score| {
            assert!(i < lanes);
            assert_eq!(batch[i].next(), Some((end, score)));
            Continue(())
        }).unwrap();
        assert_eq!(flow, Continue(()));
        assert!(batch[..lanes].iter_mut().all(|it| it.next().is_none()));
    }
}

// Independent base sets and complements, not the engine's bit-mask table.
const LETTERS: &[u8; 16] = b"ACGTRYSWKMBDHVNU";
const COMPLEMENTS: &[u8; 16] = b"TGCAYRSWMKVHDBNA";

fn bases(x: u8) -> &'static [u8] {
    match x.to_ascii_uppercase() {
        b'A' => b"A", b'C' => b"C", b'G' => b"G", b'T' | b'U' => b"T",
        b'R' => b"AG", b'Y' => b"CT", b'S' => b"CG", b'W' => b"AT",
        b'K' => b"GT", b'M' => b"AC", b'B' => b"CGT", b'D' => b"AGT",
        b'H' => b"ACT", b'V' => b"ACG", b'N' => b"ACGT",
        _ => unreachable!(),
    }
}

fn matches(x: u8, y: u8) -> bool {
    bases(x).iter().any(|b| bases(y).contains(b))
}

// Enumerate clipped query slices independently of the discounted DP column.
// Left clips pin the start; right clips pin the end. Cost is 1/2 per byte.
fn scores(q: &[u8], t: &[u8], cap: usize) -> Vec<usize> {
    let mut scores = scalar_by(q, t, vec![0; t.len() + 1], matches);
    if cap == 0 || t.is_empty() { return scores; }
    scores.resize(t.len() + cap + 1, usize::MAX);
    for left in 0..=cap {
        for right in 0..=cap.min(q.len() - left - 1) {
            if left + right == 0 { continue; }
            let first = if left == 0 { vec![0; t.len() + 1] } else { (0..=t.len()).collect() };
            let row = scalar_by(&q[left..q.len() - right], t, first, matches);
            let penalty = left / 2 + right / 2;
            if right == 0 {
                for (best, d) in scores.iter_mut().zip(row).skip(1) {
                    *best = (*best).min(d + penalty);
                }
            } else {
                let best = &mut scores[t.len() + right];
                *best = (*best).min(row[t.len()] + penalty);
            }
        }
    }
    scores
}

fn iupac(q: &[u8], t: &[u8], k: usize, flags: u8, panel: bool) {
    let mode = match flags % 4 {
        1 => Mode::All,
        2 => Mode::Best,
        _ => Mode::Minima,
    };
    let extra = (flags >> 2) % 4;
    let index = |x: &u8| usize::from(x % if panel { 4 } else { 16 });
    let mut forward: Vec<_> = q.iter().map(|x| LETTERS[index(x)]).collect();
    let mut reverse: Vec<_> = q.iter().rev().map(|x| COMPLEMENTS[index(x)]).collect();
    if panel && flags & 32 != 0 {
        let pos = usize::from(flags) % q.len();
        let code = 4 + usize::from(q[pos]) % 12;
        forward[pos] = LETTERS[code];
        reverse[q.len() - 1 - pos] = COMPLEMENTS[code];
    }
    let mut text: Vec<_> = t.iter().map(|x| LETTERS[index(x)].to_ascii_lowercase()).collect();
    if panel {
        text[usize::from(flags) % t.len()] = LETTERS[4 + usize::from(flags) % 12].to_ascii_lowercase();
    }
    if extra == 2 && q.len() <= 16 && text.len() <= 64 && text.contains(&b'n') {
        // With zero Ns permitted, existence reduces to independent N-free
        // runs. One edit keeps alternative traceback cheap even on repeats.
        let k = usize::from(q.len() > 1);
        let options = Options {
            mode: Mode::Alignments, reverse_complement: false, max_n_frac: 0.0, ..Options::default()
        };
        let panel = Searcher::new(&[&forward], k, options).unwrap();
        let any = text.split(|&b| b == b'n').any(|run| {
            scalar_by(&forward, run, vec![0; run.len() + 1], matches).into_iter().any(|d| d <= k)
        });
        assert_eq!(panel.contains(&text).unwrap(), any);
    }
    // At most nine scalar fills per orientation on small cases. Disable the
    // span-dependent N filter here: tied optimal starts need not be canonical.
    let overhang = (extra == 1 && q.len() * t.len() <= 1024)
        .then_some(Overhang { cost: 0.5, max: Some(2) });
    let cap = if overhang.is_some() { 2.min(q.len() - 1) } else { 0 };
    let options = Options { mode, overhang, max_n_frac: 1.0, ..Options::default() };
    let copies = if !panel { 1 } else if flags & 128 != 0 { 16 } else { 2 };
    let panel = Searcher::new(&[forward.as_slice(); 16][..copies], k, options).unwrap();
    let patterns = [&forward, &reverse];
    let mut expected = Vec::new();
    for (lane, pattern) in patterns.into_iter().enumerate() {
        if lane == 1 && forward == reverse { break; }
        let row = scores(pattern, &text, cap);
        let mut start = 0;
        for (end, &score) in row.iter().enumerate() {
            if end > 0 && row[end - 1] != score { start = end; }
            if score > k { continue; }
            // A minimum is the last end of a plateau with higher neighbours.
            if mode == Mode::Minima && ((start > 0 && row[start - 1] < score)
                || row.get(end + 1).is_some_and(|&next| next <= score)) {
                continue;
            }
            expected.push((score, lane, end));
        }
    }
    if mode == Mode::Best && let Some(&winner) = expected.iter().min() {
        expected.clear();
        expected.push(winner);
    }
    assert_eq!(panel.contains(&text).unwrap(), !expected.is_empty());
    let hits = panel.search(&text).unwrap();
    assert_eq!(hits.len(), copies * expected.len());
    let ordered = (0..copies).flat_map(|i| expected.iter().map(move |&hit| (i, hit)));
    for (mut hit, (index, (score, lane, end))) in hits.into_iter().zip(ordered) {
        assert_eq!((hit.pattern_index, hit.text_index), (index, 0));
        assert_eq!(hit.strand, [Strand::Forward, Strand::Reverse][lane]);
        assert!(!hit.pattern.is_empty() && hit.pattern.end <= q.len());
        assert!(!hit.alignment.target.is_empty());
        let (a, b) = (hit.pattern.start, q.len() - hit.pattern.end);
        let (left, right) = if lane == 0 { (a, b) } else { (b, a) };
        assert!(left <= cap && right <= cap);
        assert!(left == 0 || hit.alignment.target.start == 0);
        assert_eq!(hit.alignment.target.end, end.min(t.len()));
        assert_eq!(right, end.saturating_sub(t.len()));
        assert_eq!(hit.alignment.score, score);
        let penalty = left / 2 + right / 2;
        hit.alignment.score -= penalty;
        let slice = &patterns[lane][left..q.len() - right];
        replay_by(Anchor::Infix, slice, &text, &hit.alignment, score - penalty, matches);
    }
}

fuzz_target!(|data: &[u8]| {
    let Some((&[flags, split, limit], bytes)) = data.split_first_chunk::<3>() else { return };
    let (q, t) = pair(bytes, split, 96, 384);
    if flags % 4 == 0 || q.is_empty() {
        let k = if limit == u8::MAX { usize::MAX } else { usize::from(limit) % (q.len() + 1) };
        endpoints(q, t, k);
        // Exercise both suffix filters and exact striped scoring without
        // requiring multi-kilobyte fuzz inputs. Include saturated cutoffs.
        if flags & 64 != 0 && q.len() >= 24 {
            let mut text = vec![limit; 2048 + usize::from(split)];
            let start = 1024 + usize::from(limit) - q.len();
            text[start..start + q.len()].copy_from_slice(q);
            let cutoff = if flags & 32 == 0 { (q.len() / 4).min(12) } else { k };
            let changes = cutoff.min(q.len());
            for i in 0..changes {
                text[start + i * q.len() / changes] ^= 0x20;
            }
            endpoints(q, &text, cutoff);
        }
        // Exercise full and partial SIMD blocks with an actual survivor.
        // Random byte strings rarely contain even one intact seed.
        if flags & 128 != 0 && (12..=63).contains(&q.len()) {
            let width = 4 + usize::from((flags >> 2) & 3);
            let count = (q.len() / width).min(8);
            if count >= 3 {
                let mut planted = vec![limit; 256 + usize::from(flags & 15)];
                let start = planted.len() - q.len();
                planted[start..].copy_from_slice(q);
                for seed in 0..count {
                    if seed != usize::from(split) % count {
                        planted[start + seed * q.len() / count + 1] ^= 0x20;
                    }
                }
                endpoints(q, &planted, count - 1);
            }
        }
    } else {
        iupac(q, t, usize::from(limit) % q.len(), flags, false);
        // Exercise exact, one-edit and triad witnesses, with ambiguity in
        // the text or both sides. Check every lane in pattern/strand order.
        if flags & 64 != 0 && (5..=64).contains(&q.len()) && t.len() >= q.len() {
            let width = if flags & 32 == 0 { 4 } else { 5 };
            iupac(q, t, usize::from(limit) % (q.len() / width), flags, true);
        }
    }
});
