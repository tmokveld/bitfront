#![no_main]

use bitfront::*;
use bitfront_fuzz::{check_batch, pair, unit::{Anchor, check_paths, scalar, scalar_from, scalar_row}};
use libfuzzer_sys::fuzz_target;

type Distance = fn(&[u8], &[u8]) -> Result<usize, Error>;
type Bounded = fn(&[u8], &[u8], usize) -> Result<Option<usize>, Error>;
type Locate = fn(&[u8], &[u8]) -> Result<Location, Error>;
type LocateBounded = fn(&[u8], &[u8], usize) -> Result<Option<Location>, Error>;

fuzz_target!(|data: &[u8]| {
    let Some((&[mode, split, limit], bytes)) = data.split_first_chunk::<3>() else { return };
    let (q, t) = pair(bytes, split, 255, 512);
    let (anchor, distance, bounded, locate): (Anchor, Distance, Bounded, Option<(Locate, LocateBounded)>) =
        match mode % 4 {
            0 => (Anchor::Global, distance, distance_at_most, None),
            1 => (Anchor::Prefix, prefix_distance, prefix_distance_at_most, Some((prefix_locate, prefix_locate_at_most))),
            2 => (Anchor::Suffix, suffix_distance, suffix_distance_at_most, Some((suffix_locate, suffix_locate_at_most))),
            _ => (Anchor::Infix, infix_distance, infix_distance_at_most, Some((infix_locate, infix_locate_at_most))),
        };
    // The first row determines whether the target start is free. The last
    // column vs. the minimum of the final row determines whether its end is.
    let row = match anchor {
        Anchor::Global | Anchor::Prefix => scalar_row(q, t),
        Anchor::Suffix | Anchor::Infix => scalar_from(q, t, vec![0; t.len() + 1]),
    };
    let d = match anchor {
        Anchor::Global | Anchor::Suffix => row[t.len()],
        Anchor::Prefix | Anchor::Infix => *row.iter().min().unwrap(),
    };
    let k = if limit == u8::MAX { usize::MAX } else { usize::from(limit) };
    let bounds = [d.saturating_sub(1), d, k];
    let end = if bounds[..2].contains(&k) { 2 } else { 3 };
    let cutoffs = &bounds[usize::from(d == 0)..end];
    let check = |q: &[u8], t: &[u8], d: usize, cutoffs: &[usize]| {
        assert_eq!(distance(q, t), Ok(d));
        for &k in cutoffs {
            assert_eq!(bounded(q, t, k), Ok((d <= k).then_some(d)));
        }
        check_paths(anchor, q, t, d, cutoffs);
    };
    let locations = |q: &[u8], t: &[u8], d: usize, cutoffs: &[usize]| {
        let Some((locate, at_most)) = locate else { return };
        // Tied spans need not agree. Score each returned span globally.
        let check = |hit: &Location| {
            if matches!(anchor, Anchor::Prefix) { assert_eq!(hit.target.start, 0); }
            if matches!(anchor, Anchor::Suffix) { assert_eq!(hit.target.end, t.len()); }
            assert_eq!(hit.score, d);
            assert_eq!(scalar(q, &t[hit.target.clone()]), d);
        };
        let first = locate(q, t).unwrap();
        check(&first);
        for &k in cutoffs {
            let hit = at_most(q, t, k).unwrap();
            assert_eq!(hit.is_some(), d <= k);
            if let Some(hit) = hit && hit != first { check(&hit); }
        }
    };
    check(q, t, d, cutoffs);
    locations(q, t, d, cutoffs);
    let max_distance = match limit % 4 {
        0 => Some(d), 1 => Some(d.saturating_sub(1)), 2 => None, _ => Some(k),
    };
    let edge = match anchor {
        Anchor::Global => affine::Mode::Global,
        Anchor::Prefix => affine::Mode::Prefix,
        Anchor::Suffix => affine::Mode::Suffix,
        Anchor::Infix => affine::Mode::Infix,
    };
    check_batch(q, t, mode, batch::Scoring::Levenshtein { mode: edge, max_distance });
    if matches!(anchor, Anchor::Infix) {
        let mut expected = row.into_iter().enumerate().filter(|&(_, score)| score <= k);
        infix_endpoints_at_most(q, t, k, |end, score| {
            assert_eq!(expected.next(), Some((end, score)));
        }).unwrap();
        assert_eq!(expected.next(), None);

        // Keep exactly one intact short seed after a long free prefix.
        // Every other seed contains an absent byte, so the constructed
        // deletion/substitution script gives the exact optimum.
        if mode & 0x3c == 0x10 && !bytes.is_empty() {
            let width = 5 + usize::from(limit % 5);
            let count = 16 + 2 * usize::from(split % 8);
            let intact = usize::from(limit) % count;
            let mut query = Vec::with_capacity(count * width);
            let mut text = vec![253; 1024 + intact];
            for (i, &x) in bytes.iter().cycle().take(count * width).enumerate() {
                if i / width != intact && i % width == usize::from(split) % width {
                    query.push(255);
                    if x & 1 != 0 { text.push(254); }
                } else {
                    query.push(x & 127);
                    text.push(x & 127);
                }
            }
            let cutoffs = [count - 2, count - 1, count];
            check(&query, &text, count - 1, &cutoffs);
            // Paired retries recover the start separately for locate and align.
            locations(&query, &text, count - 1, &cutoffs);
        }
    }

    // Cross the dense/checkpoint and replay-stride boundaries. The absent
    // bytes force one edit each even for free ends, independently of ties.
    if mode & 0xfc == 0x90 && split & 7 == 0 && !bytes.is_empty() {
        let edits = [128, 256, 320, 512][usize::from(limit % 4)] + usize::from(split % 3) - 1;
        let n = 17 * (edits - 1) + 1;
        let mut q = Vec::with_capacity(n + 1);
        let mut t = Vec::with_capacity(n);
        for (i, &x) in bytes.iter().cycle().take(n).enumerate() {
            let edit = i % 17 == 0;
            q.push(if edit { 255 } else { x & 127 });
            if !edit || x & 1 == 0 { t.push(x & 127); }
        }
        check(&q, &t, edits, &[edits - 1, edits, edits + 1]);

        // Drop the first marker's partner if present, forcing a length gap
        // on the final hit. Removing or adding a marker changes the optimum
        // by exactly one. Keep the paths alive while reusing one worker.
        let tail = &t[usize::from(bytes[0] & 1 == 0)..];
        q.push(255);
        let pairs: [(&[u8], &[u8]); 4] = [
            (&q[1..n], tail), (b"x", b"y"), (&q, tail), (&q[..n], tail),
        ];
        let expected = [Some(edits - 1), Some(1), None, Some(edits)].map(Ok);
        let scoring = batch::Scoring::Levenshtein { mode: edge, max_distance: Some(edits) };
        let mut a = batch::Aligner::new(scoring).unwrap();
        let hits = pairs.map(|(x, y)| a.align(x, y));
        bitfront_fuzz::batch_oracle::paths(scoring, &pairs, &expected, hits.into_iter());
    }

    // Occasionally cross the 1024-byte dispatch boundary without a quadratic
    // oracle. Every 255 in the query needs an edit in every possible span;
    // deleting or substituting just those bytes yields the entire target.
    if mode & 0xf8 == 0x80 && !bytes.is_empty() {
        let n = 1023 + usize::from(split);
        let stride = 4 + usize::from(limit % 64);
        let mut q = Vec::with_capacity(n);
        let mut t = Vec::with_capacity(n);
        let mut edits = 0;
        for (i, &x) in bytes.iter().cycle().take(n).enumerate() {
            let edit = i % stride == 0 || i == n - 1;
            q.push(if edit { 255 } else { x & 0x7f });
            if !edit || x & 1 == 0 { t.push(x & 0x7f); }
            edits += usize::from(edit);
        }
        if matches!(anchor, Anchor::Global) && mode & 4 != 0 {
            std::mem::swap(&mut q, &mut t);
        }
        check(&q, &t, edits, &[edits - 1, edits, edits + 1]);
    }
});
