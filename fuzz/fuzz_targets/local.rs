#![no_main]

use bitfront::{affine::Gap, batch::Scoring, local::{self, AffineError, Aligner}};
use bitfront_fuzz::{
    check_batch,
    local_oracle::{affine_score, replay_two_piece, single_piece, smith_waterman, two_piece_score},
    pair, unit::scalar,
};
use libfuzzer_sys::fuzz_target;
use std::ops::Range;

// A cutoff may change which optimum wins. Validate each distinct result,
// without requiring canonical spans or repeating a quadratic span check.
fn check<T: PartialEq>(
    best: usize, limit: u8, first: T, mut at_least: impl FnMut(usize) -> Option<T>, validate: impl Fn(&T),
) {
    validate(&first);
    let k = match limit {
        0 => best.saturating_sub(1),
        u8::MAX => usize::MAX,
        _ => usize::from(limit),
    };
    let edge = best..=best.saturating_add(1);
    let extra = (!edge.contains(&k)).then_some(k);
    for minimum in edge.chain(extra) {
        let hit = at_least(minimum);
        assert_eq!(hit.is_some(), minimum <= best, "best={best}, minimum={minimum}");
        if let Some(hit) = hit && hit != first { validate(&hit); }
    }
}

fn spans<'a>(
    q: &'a [u8], t: &'a [u8], best: usize, score: usize, query: &Range<usize>, target: &Range<usize>,
) -> (&'a [u8], &'a [u8]) {
    assert_eq!(score, best);
    if best == 0 { assert_eq!((query, target), (&(0..0), &(0..0))); }
    (&q[query.clone()], &t[target.clone()])
}

fn fixed(q: &[u8], t: &[u8], limit: u8) {
    let best = smith_waterman(q, t);
    check(best, limit, local::score(q, t).unwrap(), |k| local::score_at_least(q, t, k).unwrap(),
        |&score| assert_eq!(score, best));
    check(best, limit, local::locate(q, t).unwrap(), |k| local::locate_at_least(q, t, k).unwrap(), |h| {
        let (x, y) = spans(q, t, best, h.score, &h.query, &h.target);
        assert_eq!(scalar(x, y), h.edits);
        assert_eq!(x.len() + y.len(), best + 3 * h.edits);
    });
    check(best, limit, local::align(q, t).unwrap(), |k| local::align_at_least(q, t, k).unwrap(), |h| {
        let (x, y) = spans(q, t, best, h.score, &h.query, &h.target);
        assert_eq!(x.len() + y.len(), best + 3 * h.edits);
        replay_two_piece(x, y, single_piece([2, 1, 0, 2]), best, h.runs.iter().map(|r| (r.op, r.len)));
    });
}

fn affine(q: &[u8], t: &[u8], limit: u8, dual: bool, [r, x, o, e, p, f]: [usize; 6]) {
    let single = [r, x, o, e];
    let (mut a, costs, optimum) = if dual {
        let costs = [r, x, o, e, p, f];
        let a = Aligner::two_piece(r, x, Gap { open: o, extend: e }, Gap { open: p, extend: f }).unwrap();
        (a, costs, two_piece_score::<false>(q, t, costs))
    } else {
        (Aligner::new(r, x, o, e).unwrap(), single_piece(single), affine_score::<false>(q, t, single))
    };
    let Ok(best) = usize::try_from(optimum) else {
        assert_eq!(a.score(q, t), Err(AffineError::ScoreOverflow));
        assert_eq!(a.locate(q, t), Err(AffineError::ScoreOverflow));
        assert_eq!(a.align(q, t), Err(AffineError::ScoreOverflow));
        assert_eq!(a.score_at_least(q, t, usize::MAX), Err(AffineError::ScoreOverflow));
        assert_eq!(a.locate_at_least(q, t, usize::MAX), Err(AffineError::ScoreOverflow));
        assert_eq!(a.align_at_least(q, t, usize::MAX), Err(AffineError::ScoreOverflow));
        return;
    };
    check(best, limit, a.score(q, t).unwrap(), |k| a.score_at_least(q, t, k).unwrap(),
        |&score| assert_eq!(score, best));
    // Transpose between calls on the same workspace. Both gap directions
    // have the same price, so the reference optimum is unchanged.
    check(best, limit, a.locate(t, q).unwrap(), |k| a.locate_at_least(t, q, k).unwrap(), |h| {
        let (u, v) = spans(t, q, best, h.score, &h.query, &h.target);
        let selected = if dual { two_piece_score::<true>(u, v, costs) } else { affine_score::<true>(u, v, single) };
        assert_eq!(selected, optimum);
    });
    check(best, limit, a.align(q, t).unwrap(), |k| a.align_at_least(q, t, k).unwrap(), |h| {
        let (u, v) = spans(q, t, best, h.score, &h.query, &h.target);
        replay_two_piece(u, v, costs, best, h.runs.iter().map(|r| (r.op, r.len)));
    });
}

// A configurable search crops a long input around each group of seeds in
// turn. Arbitrary bytes rarely share one 12-byte seed, so spread edited
// copies of a query over a target at least four times as long. An unedited
// copy would end every call before the crops.
fn copies(flags: u8, limit: u8, bytes: &[u8]) {
    let Some((&[seed, len, room, shape, r, x, o, e, p, f], edits)) = bytes.split_first_chunk::<10>() else { return };
    let mut state = 1 + u32::from(seed);
    let mut letter = || {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        (state >> 8) as u8 % 4
    };
    const OTHER: u8 = 4;
    let n = 24 + usize::from(len % 97);
    let count = 2 + usize::from(shape & 3);
    let q: Vec<_> = (0..n).map(|_| letter()).collect();
    // Without spare room the last crops do not fit and leave the rest to
    // the full search.
    let size = 4 * n + 3 * usize::from(room);
    let mut t: Vec<_> = (0..size).map(|_| if shape & 4 == 0 { OTHER } else { letter() }).collect();
    let mut copies = vec![q.clone(); count];
    for edit in edits.chunks_exact(3).take(16) {
        let copy = &mut copies[usize::from(edit[0]) % count];
        let at = usize::from(edit[1]) % copy.len();
        let k = 1 + usize::from(edit[2] >> 3 & 3);
        match edit[2] % 8 {
            0 | 1 => { copy.splice(at..at, std::iter::repeat_n(OTHER, k)); }
            2 | 3 if copy.len() > k => { copy.drain(at..(at + k).min(copy.len())); }
            4 => copy.truncate(at.max(12)),
            _ => copy[at] = OTHER,
        }
    }
    let edge = if shape & 8 == 0 { 0 } else { n / 4 };
    for (i, copy) in copies.iter_mut().enumerate() {
        if *copy == q { copy[n / 2] = OTHER; }
        let at = edge + i * size.saturating_sub(copy.len() + 2 * edge) / (count - 1);
        t[at..at + copy.len()].copy_from_slice(copy);
    }
    let (q, t) = if shape & 16 == 0 { (q, t) } else { (t, q) };
    if flags & 3 == 0 { return fixed(&q, &t, limit); }
    // The solver divides all prices by their common factor.
    let factor = 1 + usize::from(shape >> 5);
    let costs = [1 + r % 8, 1 + x % 16, o % 16, 1 + e % 8, p % 32, 1 + f % 8].map(|c| factor * usize::from(c));
    affine(&q, &t, limit, flags & 2 != 0, costs);
}

fuzz_target!(|data: &[u8]| {
    let Some((&[flags, split, limit], bytes)) = data.split_first_chunk::<3>() else { return };
    if flags >> 4 == 5 { return copies(flags, limit, bytes); }
    let min_score = if limit == u8::MAX { usize::MAX } else { usize::from(limit) };
    if flags & 3 == 0 {
        let (q, t) = pair(bytes, split, 255, 384);
        fixed(q, t, limit);
        check_batch(q, t, flags, Scoring::Local { min_score });
        return;
    }
    let Some((&[r, x, o, e, p, f], bytes)) = bytes.split_first_chunk::<6>() else { return };
    // A short input can also drive the striped score kernel. Keep the
    // column alphabet within eight symbols and the match off the trial
    // diagonal. Vary the lane-crossing gap across byte-score saturation.
    if flags == 5 && split & 7 == 0 && !bytes.is_empty() {
        let n = 255 + usize::from(split % 3);
        let gap = 1 + usize::from(x % 32);
        let mut q = vec![7; n];
        let mut t = vec![8; n + 1];
        t[0] = 7;
        t[n] = 7;
        for (i, &b) in bytes.iter().cycle().take(136).enumerate() {
            q[1 + i + if i < 68 { 0 } else { gap }] = b % 7;
            t[110 + i] = b % 7;
        }
        affine(&q, &t, limit, false, [2, 2, usize::from(o % 16), 1, 0, 1]);
    }
    // Bound scalar work, but let balanced pairs cross the 256-column SIMD threshold.
    let (q, t) = if flags & 4 == 0 {
        pair(bytes, split, 255, 384)
    } else {
        let bytes = &bytes[..bytes.len().min(640)];
        bytes.split_at(bytes.len() / 2)
    };
    let cost = |byte: u8, small: usize| {
        // Biased byte scores reach 255, but increments must fit i8.
        if flags >> 4 == 6 && byte >= 128 { return 126 + usize::from(byte % 4); }
        if flags >> 4 != 7 { return small; }
        match byte % 8 {
            0..=2 => small,
            3 => 255,
            4 => 65535,
            5 => i32::MAX as usize,
            6 => usize::MAX / (1 + usize::from(byte / 8)),
            _ => usize::MAX,
        }
    };
    let positive = |b: u8| cost(b, 1 + usize::from(b % 8));
    let open = |b: u8| cost(b, usize::from(b % 32));
    let costs = [positive(r), cost(x, 1 + usize::from(x % 32)), open(o), positive(e), open(p), positive(f)];
    let dual = flags & 2 != 0;
    affine(q, t, limit, dual, costs);
    let [reward, mismatch, o, e, p, f] = costs;
    check_batch(q, t, flags, Scoring::LocalAffine {
        reward, mismatch, gap: Gap { open: o, extend: e },
        second_gap: dual.then_some(Gap { open: p, extend: f }), min_score,
    });
});
