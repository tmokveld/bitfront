use std::time::{Duration, Instant};

const ROUNDS: usize = 9;
pub(crate) type Samples = [usize; ROUNDS];

pub(crate) fn median(mut row: Samples) -> usize {
    row.sort_unstable();
    row[ROUNDS / 2]
}

// Calibrate whole sweeps, then rotate the first engine on each round.
pub(crate) fn sample<const N: usize>(
    units: usize, mut sweep: impl FnMut(usize), warmup: Duration, minimum: Duration,
) -> [Samples; N] {
    let mut time = |i: usize, count| {
        let start = Instant::now();
        for _ in 0..count { sweep(i); }
        start.elapsed()
    };
    let mut counts = [1; N];
    for (i, count) in counts.iter_mut().enumerate() {
        if !warmup.is_zero() {
            let start = Instant::now();
            while start.elapsed() < warmup { time(i, 1); }
        }
        while time(i, *count) < minimum { *count *= 2; }
    }
    let mut rows = [[0; ROUNDS]; N];
    for round in 0..ROUNDS {
        for order in 0..N {
            let i = (round + order) % N;
            let elapsed = time(i, counts[i]).as_nanos();
            let calls = (counts[i] * units) as u128;
            rows[i][round] = ((elapsed + calls / 2) / calls) as usize;
        }
    }
    rows
}
