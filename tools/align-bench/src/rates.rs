//! Unbounded score and traceback timings on the same edit-rate grid as local alignment.

use crate::{
    Mode, Score, Task, affine, case_pairs, validated_aligner,
    timing::{Pair, Samples, median, samples},
    workload::{Case, RATES},
};
use std::{hint::black_box, io::{self, Write}};

const LENGTH: usize = 1000;

fn sweep<T>(pairs: &[Pair], mut align: impl FnMut(&[u8], &[u8]) -> T) {
    for pair in pairs {
        drop(black_box(align(black_box(&pair.query), black_box(&pair.target))));
    }
}

fn levenshtein(mode: Mode, task: Task, pairs: &[Pair]) -> [Samples; 3] {
    let mut wfa = validated_aligner(mode, pairs, task, None::<Score>);
    samples(pairs.len(), |i| match (task, i) {
        (Task::Score, 0) => sweep(pairs, |q, t| mode.bitfront(q, t, None)),
        (Task::Score, 1) => sweep(pairs, |q, t| mode.rust_edlib(q, t, None)),
        (Task::Score, 2) => sweep(pairs, |q, t| wfa.score(q, t, None)),
        (Task::Path, 0) => sweep(pairs, |q, t| mode.bitfront_path(q, t, None)),
        (Task::Path, 1) => sweep(pairs, |q, t| mode.edlib_path(q, t, None)),
        (Task::Path, 2) => sweep(pairs, |q, t| wfa.path(q, t, None)),
        _ => unreachable!(),
    })
}

pub fn run_rates() -> io::Result<()> {
    let mut args = std::env::args().skip(1).filter(|arg| arg != "--bench");
    let rates = match (args.next().as_deref(), args.next()) {
        (None, None) => RATES,
        (Some("--smoke"), None) => &[0, 100, 1000, 10000][..],
        _ => return Err(io::Error::new(io::ErrorKind::InvalidInput, "Usage: --bench rates -- [--smoke]")),
    };
    let mut out = io::stdout().lock();
    write!(out, "model,mode,length,target_bp,rate_bp,task,engine,median_ns")?;
    for i in 1..=Samples::default().len() { write!(out, ",round_{i}_ns")?; }
    writeln!(out)?;
    for &rate in rates {
        let mut report = |model: &str, mode: Mode, target, task, engines: [&str; 3], rows: [Samples; 3]| -> io::Result<()> {
            let op = if task == Task::Score { "score" } else { "align" };
            for (engine, row) in engines.into_iter().zip(rows) {
                write!(out, "{model},{},{LENGTH},{target},{rate},{op},{engine},{}", mode.name(), median(row))?;
                for ns in row { write!(out, ",{ns}")?; }
                writeln!(out)?;
            }
            Ok(())
        };
        for mode in [Mode::Global, Mode::Prefix, Mode::Suffix, Mode::Infix] {
            let flank = if mode == Mode::Global { 0 } else { 3 * LENGTH };
            let pairs = case_pairs(&Case::seeded(mode, LENGTH, rate, flank, None), 4);
            for task in [Task::Score, Task::Path] {
                report("levenshtein", mode, LENGTH + flank, task, ["Bitfront", "rust-edlib", "WFA2"],
                    levenshtein(mode, task, &pairs))?;
            }
        }
        let timings = affine::global_timings(LENGTH, rate);
        for (model, dual) in [("affine", false), ("dual", true)] {
            for (task, engine) in [(Task::Score, "WFA2 High"), (Task::Path, "WFA2 Singletrack")] {
                report(model, Mode::Global, LENGTH, task, ["Bitfront", engine, "BiWFA"], timings(task, dual))?;
            }
        }
    }
    out.flush()
}
