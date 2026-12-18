#![no_main]

use bitfront::{affine::{Gap, Mode}, batch::Scoring};
use bitfront_fuzz::{affine_oracle::{Costs, check, check_global}, check_batch, pair};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some((&[flags, split, x, o, e, p, f, qp, qs, tp, ts], bytes)) = data.split_first_chunk::<11>() else {
        return;
    };
    // A rolling scalar oracle keeps much larger global cases affordable.
    // Vary both partial strips and the last tile. Force a nonempty core
    // even after common-end cancellation, then reuse it on a tiny pair.
    if matches!(flags, 245 | 250) && bytes.len() >= 64 {
        // Occasionally exercise the long-range pilot and both suffix tables.
        let n = match split {
            0 => 2048 + usize::from(qp),
            1..=7 => 1021 + usize::from(qp % 49),
            _ => 224 + usize::from(split),
        };
        let mut q: Vec<_> = bytes.iter().copied().cycle().take(n).collect();
        let mut t = q.clone();
        let width = 1 + usize::from(qs);
        let at = n / 2;
        let extra = bytes.iter().copied().rev().cycle().take(width);
        match tp % 4 {
            0 => { t.splice(at..at, extra); }
            1 => { t.splice(at..at, extra); t.drain(1..1 + width.min(at - 1)); }
            2 => {
                let flank = n / 5;
                for b in &mut t[flank..n - flank] { *b ^= x | 1; }
            }
            _ => {
                t.splice(0..0, extra);
                t.extend(bytes.iter().copied().cycle().take(1 + usize::from(ts)));
            }
        }
        if tp % 4 != 3 {
            q[0] = !t[0];
            q[n - 1] = !t[t.len() - 1];
        }
        let gaps = [(usize::from(o % 56), 1 + usize::from(e % 8)),
                    (usize::from(p % 56), 1 + usize::from(f % 8))];
        let costs = Costs { mismatch: 1 + usize::from(x % 127), gaps: &gaps[..1 + usize::from(flags & 1)] };
        let mut a = costs.aligner();
        check_global(&mut a, &q, &t, costs);
        check(&mut a, &t[..7], &q[..8], Mode::Global, costs);
        return;
    }
    // Give the free-end selector obligatory spans, paid edges and ties.
    // These cases keep the independent whole-gap oracle affordable.
    if matches!(flags, 244 | 249) && bytes.len() >= 32 {
        let n = 96 + usize::from(split % 49);
        let m = 96 + usize::from(e % 49);
        let q: Vec<_> = bytes.iter().copied().cycle().take(n).collect();
        let t: Vec<_> = bytes.iter().rev().copied().cycle().take(m).collect();
        let gaps = [(usize::from(o % 48), 1 + usize::from(e % 8)),
                    (usize::from(p % 48), 1 + usize::from(f % 8))];
        let costs = Costs { mismatch: 1 + usize::from(x % 127), gaps: &gaps[..1 + usize::from(flags & 1)] };
        let mode = match split % 5 {
            0 => Mode::Prefix,
            1 => Mode::Suffix,
            2 => Mode::Infix,
            _ => Mode::EndsFree {
                query_prefix: usize::from(qp % 24), query_suffix: usize::from(qs % 24),
                target_prefix: usize::from(tp) % (m + 1), target_suffix: usize::from(ts) % (m + 1),
            },
        };
        check(&mut costs.aligner(), &q, &t, mode, costs);
        return;
    }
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
