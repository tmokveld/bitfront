//! Paired global kernels and native minimap2 call replay. No mapper dependency
//! enters the library, and the timed process never loads allocator hooks.
mod engine;
mod inputs;
mod model;
mod native;
mod validate;

use crate::{
    heap,
    timing::{Samples, median, sample_into},
};
pub(super) use engine::WAVEFRONT_EVENT_LIMIT;
use engine::{Engine, Job, jobs};
use inputs::{Group, Pair};
use model::Scheme;
use native::{EXACT, Ksw, Params, SCORE};
use std::{
    env,
    fs::File,
    hint::black_box,
    io::{self, BufWriter, Write},
    path::Path,
    time::{Duration, Instant},
};

// The affine report starts all engines with ASCII, unlike mapper replay.
pub(super) struct Global {
    engine: Ksw,
    scheme: Scheme,
    params: Params,
    encoded: Vec<u8>,
}

impl Global {
    pub fn admit(q: &[u8], t: &[u8], path: bool) -> Result<(), &'static str> {
        if let Some(reason) = EXACT.limit(q.len(), t.len(), path) {
            return Err(reason);
        }
        if !q.iter().chain(t).all(|b| b"ACGT".contains(b)) {
            return Err("KSW2 global comparisons require canonical DNA");
        }
        Ok(())
    }

    pub fn new(two_piece: bool, path: bool) -> Self {
        // With a zero match reward the fixed-end similarity is exactly -cost.
        let scheme = if two_piece { Scheme([0, 4, 6, 2, 24, 1, 1]) } else { Scheme([0, 2, 5, 1, 5, 1, 1]) };
        let params = Params { flags: if path { 0 } else { SCORE }, ..EXACT };
        Self { engine: Ksw::new(scheme, true), scheme, params, encoded: Vec::new() }
    }

    pub fn run(&mut self, q: &[u8], t: &[u8]) -> i32 {
        Pair::encode(q, t, &mut self.encoded);
        let (query, target) = self.encoded.split_at(q.len());
        self.engine.run_encoded(query, target, self.params)
    }

    pub fn check(&mut self, q: &[u8], t: &[u8], expected: usize) {
        let score = self.run(q, t);
        let result = self.engine.result();
        assert_eq!(result.fields[1], 0, "KSW2 dropped before the global endpoint");
        assert_eq!(usize::try_from(-score).unwrap(), expected, "KSW2 global cost");
        if self.params.flags & SCORE == 0 {
            assert_eq!(self.scheme.replay(q, t, result.cigar.iter().copied()), Some(score), "KSW2 CIGAR");
        } else {
            assert!(result.cigar.is_empty());
        }
    }
}

#[test]
fn zero_reward_global_paths_cross_the_gap_breakpoint() {
    for path in [false, true] {
        let mut single = Global::new(false, path);
        let mut dual = Global::new(true, path);
        for n in [17, 18, 19] {
            let long = [b"AC".as_slice(), &vec![b'G'; n], b"TA"].concat();
            for (q, t) in [(&long[..], &b"ACTA"[..]), (b"ACTA", &long)] {
                single.check(q, t, 5 + n);
                dual.check(q, t, (6 + 2 * n).min(24 + n));
            }
        }
        dual.check(b"AC", b"AC", 0);
        dual.check(b"AG", b"AC", 4);
    }
}

const KEY: &str = "panel,kind,bin,length,rate_bp,seed,events,model,task";

fn sweep(engine: &mut Engine, job: Job, path: bool, g: &Group) {
    for p in &g.inputs {
        black_box(engine.run::<false>(job, path, p));
    }
}

fn measure_heap(
    out: &mut impl Write,
    probe: &heap::Probe,
    g: &Group,
    path: bool,
    active: &[Job],
) -> io::Result<()> {
    for &job in active {
        let ksw = matches!(job, Job::Native(..) | Job::Captured);
        for pooled in [true, false] {
            if !pooled && !ksw {
                continue;
            }
            probe.begin();
            let mut e = job.engine(g, path, pooled);
            sweep(&mut e, job, path, g);
            let retained = probe.live();
            probe.reset();
            sweep(&mut e, job, path, g);
            let (count, bytes) = probe.totals();
            drop(e);
            let peak = probe.end();
            if ksw || matches!(job, Job::Wfa) {
                assert!(peak > 0, "native allocation missed");
            }
            let allocation = if pooled { "default" } else { "no-arena" };
            writeln!(
                out,
                "{},{},{allocation},{},{peak},{retained},{count},{bytes}",
                g.id(path),
                job.key(),
                g.inputs.len()
            )?;
        }
    }
    Ok(())
}

fn measure_time(
    out: &mut impl Write,
    checks: &mut impl Write,
    g: &Group,
    path: bool,
    active: &[Job],
) -> io::Result<()> {
    let mut engines: Vec<_> = active.iter().map(|job| job.engine(g, path, true)).collect();
    validate::validate(checks, g, path, active, &mut engines)?;
    let units = g.inputs.len();
    let bases: usize = g.inputs.iter().map(|p| p.target.len()).sum();
    let mut rows = vec![Samples::default(); active.len()];
    let mut counts = vec![1; active.len()];
    let minimum = Duration::from_micros(if g.real() { 500 } else { 75 });
    sample_into(
        units,
        |i| sweep(&mut engines[i], active[i], path, g),
        Duration::ZERO,
        minimum,
        &mut counts,
        &mut rows,
    );
    for (i, &job) in active.iter().enumerate() {
        let samples = rows[i];
        let ns = median(samples);
        let mad = median(samples.map(|x| x.abs_diff(ns)));
        // Distinguish tails of individual calls (include a clock read) from
        // fluctuations in calibrated round means. Keep all rounds in the CSV.
        let mut calls = Vec::with_capacity(units.max(21));
        if units == 1 && counts[i] == 1 {
            calls.extend(samples.map(|r| r as u128));
        } else {
            for _ in 0..21_usize.div_ceil(units) {
                for p in &g.inputs {
                    let clock = Instant::now();
                    black_box(engines[i].run::<false>(job, path, p));
                    calls.push(clock.elapsed().as_nanos());
                }
            }
        }
        calls.sort_unstable();
        let p95 = calls[(calls.len() * 95).div_ceil(100) - 1];
        let aps = 1e9 / ns as f64;
        write!(
            out,
            "{},{},{units},{bases},{},{ns},{mad},{p95},{aps:.2},{:.2}",
            g.id(path),
            job.key(),
            counts[i],
            aps * bases as f64 / units as f64
        )?;
        for r in samples {
            write!(out, ",{r}")?;
        }
        writeln!(out)?;
    }
    Ok(())
}

fn profile(name: &str, rate: u32) {
    let (q, t) = crate::workload::Case::seeded(crate::Mode::Global, 256, rate, 0, None).pair(0);
    let p = Pair::new(q, t, model::DUAL);
    let job = match name {
        "bf" => Job::Bitfront,
        "mapper" => Job::Native("mapper", inputs::mapper(30001)),
        _ => panic!("expected bf or mapper"),
    };
    let g = Group {
        label: "synth".into(),
        kind: "mixed".into(),
        bin: "grid".into(),
        length: 256,
        rate,
        seed: 0,
        events: 0,
        inputs: vec![p],
    };
    let mut engine = job.engine(&g, true, true);
    let opt = g.scheme().oracle(&g.inputs[0].query, &g.inputs[0].target);
    assert_eq!(engine.run::<true>(job, true, &g.inputs[0]), opt.global);
    let start = Instant::now();
    while start.elapsed() < Duration::from_secs(3) {
        for _ in 0..256 {
            sweep(&mut engine, job, true, &g);
        }
    }
}

pub fn run_ksw2() -> io::Result<()> {
    let args: Vec<_> = env::args().skip(1).filter(|s| s != "--bench").collect();
    let [mode, output, key] = args.as_slice() else {
        return Err(io::Error::other("use ksw2/run.py"));
    };
    if mode == "profile" {
        profile(output, key.parse().unwrap());
        return Ok(());
    }
    let dir = Path::new(output).canonicalize()?;
    let worker = heap::in_worker();
    let probe = worker.then(heap::Probe::load).transpose()?;
    let csv = |suffix: &str, header: &str| -> io::Result<_> {
        let mut f = BufWriter::new(File::create(dir.join(format!("raw/{key}-{suffix}.csv")))?);
        writeln!(f, "{KEY},{header}")?;
        Ok(f)
    };
    let mut out = if worker {
        csv("heap", "engine,band,allocation,calls,peak_bytes,retained_bytes,allocations,allocated_bytes")?
    } else {
        csv(
            "time",
            "engine,band,calls,bases,iterations,median_ns,mad_ns,call_p95_ns,alignments_s,bases_s,r1,r2,r3,r4,r5,r6,r7,r8,r9",
        )?
    };
    let mut checks = (!worker).then(|| csv("checks", validate::HEADER)).transpose()?;
    let mut limits = (!worker).then(|| csv("limits", "engine,band,calls,reason")).transpose()?;
    let mut emit = |g: Group| -> io::Result<()> {
        for path in [false, true] {
            if g.real() && path == g.local() {
                continue;
            }
            let mut active = Vec::new();
            for job in jobs(&g, path) {
                if let Some(reason) = job.limit(&g, path) {
                    if let Some(f) = &mut limits {
                        writeln!(f, "{},{},{},{reason}", g.id(path), job.key(), g.inputs.len())?;
                    }
                } else {
                    active.push(job);
                }
            }
            if active.is_empty() {
                continue;
            }
            if let Some(probe) = &probe {
                measure_heap(&mut out, probe, &g, path, &active)?;
            } else {
                measure_time(&mut out, checks.as_mut().unwrap(), &g, path, &active)?;
            }
        }
        Ok(())
    };
    match mode.as_str() {
        "synth" => inputs::synthetic(key.parse().unwrap(), emit)?,
        "replay" => {
            for g in inputs::read_calls(&dir.join(format!("{key}.tsv")), key)? {
                emit(g)?;
            }
        }
        _ => return Err(io::Error::other("expected synth or replay")),
    }
    out.flush()?;
    if !worker {
        checks.unwrap().flush()?;
        limits.unwrap().flush()?;
        let status = heap::worker()?.arg(mode).arg(dir).arg(key).status()?;
        if !status.success() {
            return Err(io::Error::other(format!("heap child: {status}")));
        }
    }
    Ok(())
}
