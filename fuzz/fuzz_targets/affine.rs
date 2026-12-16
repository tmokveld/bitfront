#![no_main]

use bitfront::{affine::{Gap, Mode}, batch::Scoring};
use bitfront_fuzz::{affine_oracle::{Costs, check}, check_batch, pair};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some((&[flags, split, x, o, e, p, f, qp, qs, tp, ts], bytes)) = data.split_first_chunk::<11>() else {
        return;
    };
    // The reference enumerates every complete gap at every cell (cubic work).
    // Two infix flag values exercise broad free-start probes and the
    // crossover from direct to pinned traceback at the largest dense lag.
    if matches!(flags, 248 | 253) && bytes.len() >= 272 {
        let (q, t) = pair(bytes, split, 160, 180);
        let gaps = [(1, 62), (6, 57)];
        let costs = Costs { mismatch: 64, gaps: &gaps[..1 + usize::from(flags & 1)] };
        check(&mut costs.aligner(), q, t, Mode::Infix, costs);
        return;
    }
    // Sparse penalties can yield many distinct sums. Keep those pairs
    // small while testing both sides of the dense lag and integer limits.
    let sparse = flags >> 4 == 7;
    let cap = if sparse { 10 } else { 64 };
    let (q, t) = pair(bytes, split, cap, cap);
    let mode = match flags % 5 {
        0 => Mode::Global,
        1 => Mode::Prefix,
        2 => Mode::Suffix,
        3 => Mode::Infix,
        _ => Mode::EndsFree {
            query_prefix: usize::from(qp) % (q.len() + 1),
            query_suffix: usize::from(qs) % (q.len() + 1),
            target_prefix: usize::from(tp) % (t.len() + 1),
            target_suffix: usize::from(ts) % (t.len() + 1),
        },
    };
    let penalty = |byte: u8, small: usize| {
        if !sparse { return small; }
        match byte % 8 {
            0..=2 => small,
            3..=5 => 63 + usize::from(byte % 8 - 3),
            6 => usize::MAX / (1 + usize::from(byte / 32)),
            _ => usize::MAX - usize::from(byte / 32),
        }
    };
    let gap = |o: u8, e: u8| (penalty(o, usize::from(o % 32)), penalty(e, 1 + usize::from(e % 8)));
    let gaps = [gap(o, e), gap(p, f)];
    let costs = Costs {
        mismatch: penalty(x, 1 + usize::from(x % 16)),
        gaps: if flags & 1 == 0 { &gaps[..1] } else { &gaps },
    };
    check(&mut costs.aligner(), q, t, mode, costs);
    let gap = |(open, extend)| Gap { open, extend };
    let max_score = match qp % 4 {
        0 => None, 1 => Some(costs.mismatch), 2 => Some(0), _ => Some(usize::MAX),
    };
    check_batch(q, t, flags, Scoring::Affine {
        mode, mismatch: costs.mismatch, gap: gap(gaps[0]), second_gap: costs.gaps.get(1).copied().map(gap), max_score,
    });
});
