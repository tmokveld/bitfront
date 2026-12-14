#![no_main]

use bitfront::{InfixBatch, infix_pair_endpoints_at_most};
use bitfront::search::{Mode, Options, Searcher, Strand};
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
        let mut batch = expected();
        let panel = InfixBatch::new(&queries, k).unwrap();
        let flow = panel.endpoints(t, |i, end, score| {
            assert_eq!(batch[i].next(), Some((end, score)));
            Continue(())
        }).unwrap();
        assert_eq!(flow, Continue(()));
        assert!(batch.iter_mut().all(|it| it.next().is_none()));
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

fn iupac(q: &[u8], t: &[u8], k: usize, mode: Mode) {
    let index = |x: &u8| usize::from(x % 16);
    let forward: Vec<_> = q.iter().map(|x| LETTERS[index(x)]).collect();
    let reverse: Vec<_> = q.iter().rev().map(|x| COMPLEMENTS[index(x)]).collect();
    let text: Vec<_> = t.iter().map(|x| LETTERS[index(x)].to_ascii_lowercase()).collect();
    // Disable the span-dependent N filter: here every end is scored solely by DP.
    let options = Options { mode, max_n_frac: 1.0, ..Options::default() };
    let panel = Searcher::new(&[&forward], k, options).unwrap();
    let patterns = [&forward, &reverse];
    let mut expected = Vec::new();
    for (lane, pattern) in patterns.into_iter().enumerate() {
        if lane == 1 && forward == reverse { break; }
        let row = scalar_by(pattern, &text, vec![0; text.len() + 1], matches);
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
    assert_eq!(hits.len(), expected.len());
    for (hit, (score, lane, end)) in hits.iter().zip(expected) {
        assert_eq!((hit.pattern_index, hit.text_index), (0, 0));
        assert_eq!(hit.strand, [Strand::Forward, Strand::Reverse][lane]);
        assert_eq!(hit.pattern, 0..q.len());
        assert_eq!(hit.alignment.target.end, end);
        replay_by(Anchor::Infix, patterns[lane], &text, &hit.alignment, score, matches);
    }
}

fuzz_target!(|data: &[u8]| {
    let Some((&[flags, split, limit], bytes)) = data.split_first_chunk::<3>() else { return };
    let (q, t) = pair(bytes, split, 96, 384);
    if flags % 4 == 0 || q.is_empty() {
        let k = if limit == u8::MAX { usize::MAX } else { usize::from(limit) % (q.len() + 1) };
        endpoints(q, t, k);
    } else {
        let mode = match flags % 4 {
            1 => Mode::All,
            2 => Mode::Best,
            _ => Mode::Minima,
        };
        iupac(q, t, usize::from(limit) % q.len(), mode);
    }
});
