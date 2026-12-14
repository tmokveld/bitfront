use criterion::{BenchmarkGroup, measurement::WallTime};
use serde::Deserialize;
use std::fs;
use std::hint::black_box;
use std::io;
use std::path::Path;
use std::time::{Duration, Instant};

const ROUNDS: usize = 9;
pub(super) type Samples = [usize; ROUNDS];

pub(super) enum Measurement<const N: usize> {
    Time([Samples; N]),
    Heap([usize; N]),
}

pub(super) fn median(mut row: Samples) -> usize {
    row.sort_unstable();
    row[ROUNDS / 2]
}

// Calibrate whole sweeps, then rotate the first engine on each round.
pub(super) fn samples<const N: usize>(units: usize, mut sweep: impl FnMut(usize)) -> [Samples; N] {
    let mut time = |i: usize, count| {
        let start = Instant::now();
        for _ in 0..count { sweep(i); }
        start.elapsed()
    };
    let mut counts = [1; N];
    for (i, count) in counts.iter_mut().enumerate() {
        // On Apple Silicon the first short panels can finish while the CPU
        // is still ramping up. Warm the actual kernel before sizing sweeps.
        let minimum = if cfg!(feature = "figures") {
            let start = Instant::now();
            while start.elapsed() < Duration::from_millis(200) { time(i, 1); }
            Duration::from_millis(5)
        } else {
            Duration::from_micros(500)
        };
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

pub(super) struct Pair {
    pub query: Vec<u8>,
    pub target: Vec<u8>,
    pub distance: usize,
    pub cutoff: Option<usize>,
}

pub(super) fn measure<T>(
    group: &mut BenchmarkGroup<'_, WallTime>, directory: Option<&Path>, engine: &str,
    pairs: &[Pair], mut align: impl FnMut(&[u8], &[u8], Option<usize>) -> T,
) -> io::Result<()> {
    if let Some(directory) = directory {
        // Don't report last run's estimate if Criterion fails to save this one.
        // Criterion's saved baseline is in base/, not new/.
        match fs::remove_file(directory.join(engine).join("new/estimates.json")) {
            Err(err) if err.kind() == io::ErrorKind::NotFound => (),
            result => result?,
        }
    }
    group.bench_function(engine, |b| b.iter(|| {
        for pair in pairs {
            drop(black_box(align(black_box(pair.query.as_slice()), black_box(pair.target.as_slice()), pair.cutoff)));
        }
    }));
    Ok(())
}

// Criterion exposes estimates on disk, not through BenchmarkGroup. Only read
// the pinned version's median: WallTime is in ns and an iteration is one panel.
pub(super) fn median_per_pair(directory: &Path, engine: &str, pairs: usize) -> io::Result<f64> {
    #[derive(Deserialize)]
    struct Estimates { median: Estimate }
    #[derive(Deserialize)]
    struct Estimate { point_estimate: f64 }

    let path = directory.join(engine).join("new/estimates.json");
    let read = || -> io::Result<Estimates> { Ok(serde_json::from_slice(&fs::read(&path)?)?) };
    let estimates = read().map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))?;
    Ok(estimates.median.point_estimate / pairs as f64)
}
