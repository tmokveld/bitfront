//! Global comparisons for CI. The heap worker sees the same inputs and engine
//! selection as the timer, but no allocator hooks enter the timed process.
use super::{Comparison, Engine, GLOBAL, Measurement, Mode, Pair, Samples, Template, heap, measure, median, pairs};
use std::{env, io::{self, Write}, process::Stdio, str::Lines};

// Keep an exact WFA2 traceback on dense cells without Singletrack's quadratic
// history. Use the same 500 planted-event threshold as the KSW2 harness.
const LOW_MEMORY: [Engine; 3] = [Engine::Bitfront, Engine::BiWfa, Engine::Ksw];

struct Report<'a> {
    probe: Option<&'a heap::Probe>,
    peaks: Lines<'a>,
    out: io::StdoutLock<'static>,
}

impl Report<'_> {
    fn workload(&mut self, length: usize, rate: u32, inputs: &[Pair]) -> io::Result<()> {
        let events = (length * rate as usize + 5000) / 10000;
        for (model, dual) in [("affine", false), ("dual", true)] {
            for (op, task) in [("score", Comparison::Score), ("path", Comparison::Path)] {
                let key = format!("{length},{rate},{},{model},{op}", inputs.len());
                if task == Comparison::Path && events > crate::ksw2::WAVEFRONT_EVENT_LIMIT {
                    self.row(&key, inputs, task, dual, LOW_MEMORY)?;
                } else {
                    self.row(&key, inputs, task, dual, GLOBAL)?;
                }
            }
        }
        Ok(())
    }

    fn row<const N: usize>(&mut self, key: &str, inputs: &[Pair], task: Comparison, dual: bool,
                          engines: [Engine; N]) -> io::Result<()> {
        match measure(engines, Mode::Global, task, dual, self.probe, inputs) {
            Measurement::Heap(bytes) => {
                for (engine, peak) in engines.into_iter().zip(bytes) {
                    writeln!(self.out, "{key},{}|{peak}", engine.name(task))?;
                }
            }
            Measurement::Time(rows) => {
                for (engine, row) in engines.into_iter().zip(rows) {
                    let (heap_key, peak) = self.peaks.next().expect("missing affine heap row").split_once('|').unwrap();
                    let id = format!("{key},{}", engine.name(task));
                    assert_eq!(heap_key, id, "affine heap and timing workloads differ");
                    write!(self.out, "{id},{},{peak}", median(row))?;
                    for ns in row { write!(self.out, ",{ns}")?; }
                    writeln!(self.out)?;
                }
            }
        }
        Ok(())
    }
}

pub(super) fn run(smoke: bool, probe: Option<&heap::Probe>) -> io::Result<()> {
    let mut out = io::stdout().lock();
    let mut peaks = String::new();
    if probe.is_none() {
        let worker = heap::worker()?.args(env::args_os().skip(1)).stderr(Stdio::inherit()).output()?;
        if !worker.status.success() {
            return Err(io::Error::other(format!("affine heap worker: {}", worker.status)));
        }
        peaks = String::from_utf8(worker.stdout).map_err(io::Error::other)?;
        write!(out, "target_bp,rate_bp,pairs,model,task,engine,median_ns,peak_bytes")?;
        for round in 1..=Samples::default().len() { write!(out, ",round_{round}_ns")?; }
        writeln!(out)?;
    }
    let mut report = Report { probe, peaks: peaks.lines(), out };
    for length in [128, 512, 1000, 5000, 10000] {
        for rate in [100, 500, 1000, 2000] {
            let inputs = pairs(Template::Global, length, rate, 0);
            let count = if smoke { 1 } else { inputs.len() };
            report.workload(length, rate, &inputs[..count])?;
        }
    }
    assert!(report.peaks.next().is_none(), "unexpected affine heap rows");
    report.out.flush()
}
