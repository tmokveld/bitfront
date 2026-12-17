use std::time::{Duration, Instant};

const ROUNDS: usize = 9;
pub(crate) type Samples = [usize; ROUNDS];

pub(crate) fn median(mut row: Samples) -> usize {
    row.sort_unstable();
    row[ROUNDS / 2]
}

// Calibrate whole sweeps, then rotate the first engine on each round.
pub(crate) fn sample<const N: usize>(
    units: usize, sweep: impl FnMut(usize), warmup: Duration, minimum: Duration,
) -> [Samples; N] {
    let mut rows = [[0; ROUNDS]; N];
    sample_into(units, sweep, warmup, minimum, &mut [1; N], &mut rows);
    rows
}

// A resource-limited panel can have a different set of engines on each input.
pub(crate) fn sample_into(
    units: usize, mut sweep: impl FnMut(usize), warmup: Duration, minimum: Duration,
    counts: &mut [usize], rows: &mut [Samples],
) {
    assert_eq!(counts.len(), rows.len());
    let mut time = |i: usize, count| {
        let start = Instant::now();
        for _ in 0..count { sweep(i); }
        start.elapsed()
    };
    for (i, count) in counts.iter_mut().enumerate() {
        if !warmup.is_zero() {
            let start = Instant::now();
            while start.elapsed() < warmup { time(i, 1); }
        }
        while time(i, *count) < minimum { *count *= 2; }
    }
    for round in 0..ROUNDS {
        for order in 0..rows.len() {
            let i = (round + order) % rows.len();
            let elapsed = time(i, counts[i]).as_nanos();
            let calls = (counts[i] * units) as u128;
            rows[i][round] = ((elapsed + calls / 2) / calls) as usize;
        }
    }
}
