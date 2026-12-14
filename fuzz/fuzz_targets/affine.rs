#![no_main]

use bitfront::affine::Mode;
use bitfront_fuzz::{affine_oracle::{Costs, check}, pair};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some((&[flags, split, x, o, e, p, f, qp, qs, tp, ts], bytes)) = data.split_first_chunk::<11>() else {
        return;
    };
    // The reference enumerates every complete gap at every cell (cubic work).
    let (q, t) = pair(bytes, split, 64, 64);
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
    let gap = |open: u8, extend: u8| (usize::from(open % 32), 1 + usize::from(extend % 8));
    let gaps = [gap(o, e), gap(p, f)];
    let costs = Costs {
        mismatch: 1 + usize::from(x % 16),
        gaps: if flags & 1 == 0 { &gaps[..1] } else { &gaps },
    };
    check(&mut costs.aligner(), q, t, mode, costs);
});
