//! Per-input sibling of the KSW2 group sweeps. Built by ksw2/paired.py
//! against any number of source trees, including a frozen release.
#![allow(dead_code)]
mod engine;
#[path = "../heap.rs"]
mod heap;
mod inputs;
mod model;
#[path = "../../../../src/affine/tests/oracle.rs"]
mod oracle;
mod native;
#[path = "../samples.rs"]
mod samples;
#[path = "../workload.rs"]
mod workload;

use bitfront::{AlignmentSteps, Op, Step, affine};
use engine::{Engine, Job};
use inputs::{Group, Pair};
use model::Scheme;
use samples::{Samples, median, sample_into};
use std::{
    env,
    fs::File,
    hint::black_box,
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::Path,
    time::{Duration, Instant},
};

#[derive(Clone, Copy)]
struct Tariff {
    x: usize,
    gaps: [(usize, usize); 2],
}

impl Tariff {
    fn new([x, a, b, c, d]: [usize; 5]) -> Self {
        Self { x, gaps: [(a, b), (c, d)] }
    }
    fn dual(self) -> bool {
        self.gaps[0] != self.gaps[1]
    }
    fn gap(self, n: usize) -> usize {
        self.gaps.iter().map(|&(o, e)| o + n * e).min().unwrap()
    }

    fn optimum(self, p: &Pair) -> usize {
        let costs = oracle::Costs { mismatch: self.x, gaps: &self.gaps[..1 + usize::from(self.dual())] };
        oracle::global_score(&p.query, &p.target, costs)
    }

    fn replay(self, p: &Pair, runs: impl Iterator<Item = (u8, usize)>) -> (usize, usize) {
        let mut q = &p.query[..];
        let mut t = &p.target[..];
        let (mut matches, mut cost, mut last) = (0, 0, 255);
        for (op, len) in runs {
            assert!(len > 0 && op != last);
            last = op;
            match op {
                0 => {
                    assert_eq!(&q[..len], &t[..len]);
                    matches += len;
                }
                1 => {
                    assert!(q[..len].iter().zip(&t[..len]).all(|(a, b)| a != b));
                    cost += len * self.x;
                }
                2 | 3 => cost += self.gap(len),
                _ => unreachable!(),
            }
            if op != 3 {
                q = &q[len..];
            }
            if op != 2 {
                t = &t[len..];
            }
        }
        assert!(q.is_empty() && t.is_empty());
        (cost, matches)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Output {
    Score,
    Path,
    Summary,
    Locate,
}

#[derive(Clone, Copy)]
struct Request<'a> {
    p: &'a Pair,
    tariff: Tariff,
    output: Output,
    bound: Option<usize>,
}

macro_rules! workers {
    ($($label:ident => $lib:ident),+) => {
        #[allow(non_camel_case_types, clippy::large_enum_variant)]
        enum Worker { $($label($lib::affine::Aligner),)+ External(Engine, Job) }

        impl Worker {
            fn new(name: &str, group: &Group, tariff: Tariff, path: bool, pooled: bool) -> Self {
                match name {
                    $(stringify!($label) => {
                        use $lib::affine::{Aligner, Gap};
                        let [(open,extend),(o,e)] = tariff.gaps;
                        let a = if tariff.dual() {
                            Aligner::two_piece(tariff.x, Gap {open,extend}, Gap {open:o,extend:e})
                        } else {
                            Aligner::new(tariff.x, open, extend)
                        };
                        Self::$label(a.unwrap())
                    })+
                    _ => {
                        let job = external(name, group).unwrap_or_else(|| panic!("unknown engine {name}"));
                        Self::External(job.engine(group, path, pooled), job)
                    }
                }
            }

            // No validation or path inspection in the timed operation.
            fn run<const CHECK: bool>(&mut self, req: Request<'_>) -> Option<usize> {
                let p = black_box(req.p);
                let (q,t) = (p.query.as_slice(),p.target.as_slice());
                match self {
                    $(Self::$label(a) => {
                        use $lib::{Op, affine::Mode::Global};
                        macro_rules! call {
                            ($plain:ident, $bounded:ident) => {{
                                match req.bound {
                                    None => Some(black_box(a.$plain(q,t,Global).unwrap())),
                                    Some(k) => black_box(a.$bounded(q,t,Global,k).unwrap()),
                                }
                            }};
                        }
                        match req.output {
                            Output::Score => call!(score, score_at_most),
                            Output::Locate => {
                                let x = call!(locate, locate_at_most)?;
                                if CHECK { assert_eq!((x.query,x.target), (0..q.len(),0..t.len())); }
                                Some(x.score)
                            }
                            Output::Summary => {
                                let x = call!(summary, summary_at_most)?;
                                if CHECK {
                                    assert_eq!((x.query,x.target), (0..q.len(),0..t.len()));
                                    let path = call!(align, align_at_most).unwrap();
                                    assert_eq!(x.score, path.score);
                                    assert_eq!(x.matches, path.runs.iter().filter(|r| r.op == Op::Match)
                                        .map(|r| r.len).sum::<usize>());
                                }
                                Some(x.score)
                            }
                            Output::Path => {
                                let x = call!(align, align_at_most)?;
                                if CHECK {
                                    assert_eq!((x.query.clone(),x.target.clone()),(0..q.len(),0..t.len()));
                                    let runs = x.runs.iter().map(|r| (match r.op {
                                        Op::Match=>0, Op::Mismatch=>1, Op::Insert=>2, Op::Delete=>3
                                    }, r.len));
                                    assert_eq!(req.tariff.replay(p,runs).0,x.score);
                                    if req.bound.is_some() {
                                        assert_eq!(x,a.align(q,t,Global).unwrap(), "cutoff changed the path");
                                    }
                                }
                                Some(x.score)
                            }
                        }
                    })+
                    Self::External(e, job) => {
                        let path = req.output == Output::Path;
                        let s = e.run::<CHECK>(*job, path, p);
                        if CHECK {
                            if let Engine::Ksw(a) = e {
                                let v = a.result();
                                let cfg = job.params(p,path);
                                if v.endpoint(p,cfg) != (q.len(),t.len(),s) { return None; }
                                if path && v.replay(p,cfg) != Some(s) { return None; }
                            }
                            Some(p.scheme.cost(p.total(),s) as usize)
                        } else { Some(s as usize) }
                    }
                }
            }
        }
    }
}

include!(concat!(env!("CARGO_MANIFEST_DIR"), "/workers.rs"));

fn external(name: &str, group: &Group) -> Option<Job> {
    match name {
        "ksw" => Some(Job::Native("ksw", native::EXACT)),
        "mapper" if group.real() => Some(Job::Captured),
        "mapper" => Some(Job::Native("mapper", inputs::mapper(30001))),
        "wfa" => Some(Job::Wfa),
        "bridge" => Some(Job::Bridge),
        _ => None,
    }
}

struct Panel {
    csv: BufWriter<File>,
    limits: BufWriter<File>,
    engines: Vec<String>,
    large: Vec<String>,
    tasks: Vec<String>,
    min: Duration,
    measure: String,
    heap: Option<heap::Probe>,
}

impl Panel {
    fn group(&mut self, g: Group, custom: Option<Tariff>) -> io::Result<()> {
        if g.inputs.is_empty() {
            return Ok(());
        }
        let tariff = custom.unwrap_or_else(|| Tariff::new(g.scheme().costs().map(|v| v as usize)));
        for task in &self.tasks {
            let (op, cutoff) = task.split_once('-').unwrap_or((task.as_str(), ""));
            let output = match op {
                "score" => Output::Score,
                "path" => Output::Path,
                "summary" => Output::Summary,
                "locate" => Output::Locate,
                _ => panic!("unknown operation {task}"),
            };
            let path = output == Output::Path;
            let mut active = Vec::new();
            for name in &self.engines {
                let reason = match external(name, &g) {
                    Some(_)
                        if custom.is_some()
                            || !cutoff.is_empty()
                            || !matches!(output, Output::Path | Output::Score) =>
                    {
                        Some("operation")
                    }
                    Some(Job::Captured | Job::Bridge) if !path => Some("path-only"),
                    // A named opt-in on a 64-bit host. A full 50k x 50k
                    // KSW traceback alone can allocate over 5 GB.
                    Some(Job::Native(_, _) | Job::Wfa)
                        if cfg!(target_pointer_width = "64")
                            && self.large.contains(name)
                            && g.inputs.iter().all(|p| {
                                p.total() <= 110_000 && p.cells() <= 3_000_000_000 && !p.ambiguous()
                            }) =>
                    {
                        None
                    }
                    Some(job) => job.limit(&g, path),
                    None if g.length > 10000 && g.events > 1600 && !self.large.contains(name) => {
                        Some("wavefront-budget")
                    }
                    _ => None,
                };
                if let Some(why) = reason {
                    writeln!(self.limits, "{},{name},{task},{},{why}", g.id(path), g.inputs.len())?;
                } else {
                    active.push(name.as_str());
                }
            }
            if active.is_empty() {
                continue;
            }
            let make = |name| Worker::new(name, &g, tariff, path, true);
            let mut workers: Vec<_> = active.iter().copied().map(make).collect();
            for (index, p) in g.inputs.iter().enumerate() {
                let key = p.capture.as_ref().map_or(index, |c| c.id);
                let [(a, b), (c, d)] = tariff.gaps;
                let fields = format!(
                    "{},{task},{key},{},{},{},{a},{b},{c},{d}",
                    g.id(path),
                    p.query.len(),
                    p.target.len(),
                    tariff.x
                );
                assert!(p.cells() <= 3_000_000_000, "paired validation cell limit");
                let mut req = Request { p, tariff, output, bound: None };
                // Use an independent exact score even for solitary, reversed
                // or all-heuristic panels. Validation is outside both probes.
                let optimum = if custom.is_some() {
                    tariff.optimum(p)
                } else if p.cells() <= 1_048_576 {
                    p.scheme.cost(p.total(), p.scheme.oracle(&p.query, &p.target).global) as usize
                } else {
                    assert!(p.cells() <= 3_000_000_000 && !p.ambiguous());
                    Worker::new("ksw", &g, tariff, false, true)
                        .run::<true>(Request { output: Output::Score, ..req })
                        .expect("exact KSW2 score")
                };
                if !cutoff.is_empty() {
                    let k = optimum;
                    req.bound = match cutoff {
                        "miss" if k == 0 => {
                            writeln!(self.limits, "{},all,{task},1,zero-optimum", g.id(path))?;
                            continue;
                        }
                        "miss" => Some(k - 1),
                        "at" => Some(k),
                        "loose" => Some(k + 1),
                        "half" => Some(k / 2),
                        "wide" => Some(k.saturating_mul(2)),
                        _ => Some(cutoff.parse().expect("unknown cutoff")),
                    };
                }
                if self.measure == "check" {
                    eprintln!("REQUEST {fields}");
                }
                let expected = Some(optimum).filter(|&v| req.bound.is_none_or(|k| v <= k));
                let mut results = Vec::new();
                let mut selected = Vec::new();
                for (i, &name) in active.iter().enumerate() {
                    let result = make(name).run::<true>(req);
                    if name == "mapper" {
                        if result.is_none() || result != expected {
                            writeln!(self.limits, "{},{name},{task},1,heuristic-{key}", g.id(path))?;
                            continue;
                        }
                    } else {
                        assert_eq!(result, expected, "{fields} {name}");
                    }
                    // Instrumented aliases can log three samples of a reused
                    // workspace in this untimed pass.
                    if self.measure == "check" && name.ends_with("log") {
                        for _ in 0..3 {
                            black_box(workers[i].run::<false>(req));
                        }
                    }
                    selected.push(i);
                    results.push(result);
                }
                if selected.is_empty() {
                    continue;
                }
                if let Some(probe) = &self.heap {
                    let short = (self.measure == "tail").then(|| {
                        let q = b"ACGT".repeat(48);
                        let mut t = q.clone();
                        t[97] = b'T';
                        Pair::new(q, t, p.scheme)
                    });
                    for &i in &selected {
                        let name = active[i];
                        for pooled in [true, false] {
                            if !pooled && !matches!(name, "ksw" | "mapper") {
                                continue;
                            }
                            probe.begin();
                            let mut w = Worker::new(name, &g, tariff, path, pooled);
                            black_box(w.run::<false>(req));
                            let retained = probe.live();
                            let (fresh_count, fresh_bytes) = probe.totals();
                            // Keep the peak across both calls, including cold growth.
                            // reset() would discard transient first-call allocations.
                            if let Some(p) = &short {
                                for _ in 0..1024 {
                                    black_box(w.run::<false>(Request { p, bound: None, ..req }));
                                }
                            } else {
                                black_box(w.run::<false>(req));
                            }
                            let after = probe.live();
                            let (all_count, all_bytes) = probe.totals();
                            let (count, bytes) = (all_count - fresh_count, all_bytes - fresh_bytes);
                            drop(w);
                            let peak = probe.end();
                            writeln!(
                                self.csv,
                                "{fields},{name},{pooled},{peak},{retained},{fresh_count},{fresh_bytes},{count},{bytes},{after}"
                            )?;
                        }
                    }
                    continue;
                }
                if self.measure == "check" {
                    writeln!(self.csv, "{fields},{},{}", selected.len(), optimum)?;
                    continue;
                }
                let mut first = Vec::new();
                let mut run = |i: usize| {
                    let k = selected[i];
                    if self.measure == "fresh" {
                        black_box(make(active[k]).run::<false>(req));
                    } else {
                        black_box(workers[k].run::<false>(req));
                    }
                };
                if self.measure == "profile" {
                    let mut calls = 0u64;
                    let start = Instant::now();
                    while start.elapsed() < Duration::from_secs(5) {
                        for _ in 0..64 {
                            run(0);
                        }
                        calls += 64;
                    }
                    let ns = start.elapsed().as_nanos();
                    eprintln!("PROFILE {} {calls} {ns} {fields}", active[selected[0]]);
                    return Ok(());
                }
                for i in 0..selected.len() {
                    let start = Instant::now();
                    run(i);
                    first.push(start.elapsed().as_nanos());
                }
                let mut rows = vec![Samples::default(); selected.len()];
                let mut counts = vec![1; selected.len()];
                sample_into(1, run, Duration::ZERO, self.min, &mut counts, &mut rows);
                for (i, &j) in selected.iter().enumerate() {
                    let ns = median(rows[i]);
                    let mad = median(rows[i].map(|x| x.abs_diff(ns)));
                    let mut sorted = rows[i];
                    sorted.sort_unstable();
                    let aps = 1e9 / ns as f64;
                    let cost = results[i].map_or(-1, |x| x as i64);
                    write!(
                        self.csv,
                        "{fields},{},{cost},{},{},{ns},{mad},{},{},{aps:.3},{:.3}",
                        active[j],
                        first[i],
                        counts[i],
                        sorted[0],
                        sorted[8],
                        aps * p.target.len() as f64
                    )?;
                    for r in rows[i] {
                        write!(self.csv, ",{r}")?;
                    }
                    writeln!(self.csv)?;
                }
            }
        }
        Ok(())
    }
}

fn decode(hex: &str) -> Vec<u8> {
    assert!(hex.len().is_multiple_of(2));
    hex.as_bytes()
        .chunks_exact(2)
        .map(|b| u8::from_str_radix(std::str::from_utf8(b).unwrap(), 16).unwrap())
        .collect()
}

fn main() -> io::Result<()> {
    let args: Vec<_> = env::args().skip(1).collect();
    let [mode, out, key, source, names, tasks, us, order, measure, large, rates, seeds] = args.as_slice() else {
        return Err(io::Error::other("use ksw2/paired.py"));
    };
    if (measure == "heap" || measure == "tail") && !heap::in_worker() {
        if !heap::worker()?.args(&args).status()?.success() {
            return Err(io::Error::other("heap worker failed"));
        }
        return Ok(());
    }
    let mut engines: Vec<_> = names.split(',').map(String::from).collect();
    if order == "reverse" {
        engines.reverse();
    }
    let mut panel = Panel {
        csv: BufWriter::new(File::create(Path::new(out).join(format!("{key}.csv")))?),
        limits: BufWriter::new(File::create(Path::new(out).join(format!("{key}-limits.csv")))?),
        engines,
        large: large.split(',').map(String::from).collect(),
        tasks: tasks.split(',').map(String::from).collect(),
        min: Duration::from_micros(us.parse().unwrap()),
        measure: measure.clone(),
        heap: heap::in_worker().then(heap::Probe::load).transpose()?,
    };
    let fields = "panel,kind,bin,length,rate_bp,seed,events,model,request";
    let values = match measure.as_str() {
        "heap" | "tail" => {
            "engine,pooled,peak_bytes,retained_bytes,fresh_allocations,fresh_bytes,allocations,allocated_bytes,after_bytes"
        }
        "check" => "engines,cost",
        _ => {
            "engine,cost,first_ns,iterations,median_ns,mad_ns,min_ns,max_ns,alignments_s,bases_s,r1,r2,r3,r4,r5,r6,r7,r8,r9"
        }
    };
    writeln!(panel.csv, "{fields},task,id,n,m,x,o1,e1,o2,e2,{values}")?;
    writeln!(panel.limits, "{fields},engine,task,calls,reason")?;
    match mode.as_str() {
        "synth" => inputs::synthetic(key.parse().unwrap(), |g| {
            let include = |list: &str, x: usize| {
                list.is_empty() || list.split(',').any(|s| s.parse::<usize>().unwrap() == x)
            };
            if include(rates, g.rate as usize) && include(seeds, g.seed) {
                panel.group(g, None)?;
                // Keep completed requests available even at a resource limit.
                panel.csv.flush()?;
                panel.limits.flush()?;
            }
            Ok(())
        })?,
        "replay" => {
            for mut g in inputs::read_calls(Path::new(source), key)? {
                let id = g.id(true);
                let count = g.inputs.len();
                g.inputs.retain(|p| {
                    let c = p.capture.as_ref().unwrap();
                    g.kind == "fill"
                        && !p.ambiguous()
                        && c.cfg.flags == native::APPROX
                        && c.fields[1] == 0
                        && c.cigar != "*"
                });
                if count > g.inputs.len() {
                    writeln!(panel.limits, "{id},all,path,{},not-comparable", count - g.inputs.len())?;
                }
                panel.group(g, None)?;
            }
        }
        "panel" => {
            for (index, line) in BufReader::new(File::open(source)?).lines().enumerate() {
                let line = line?;
                if line.starts_with('#') || line.is_empty() {
                    continue;
                }
                let f: Vec<_> = line.split('\t').collect();
                let [kind, seed, rate, tariff, q, t] = f.as_slice() else { panic!("panel row {}", index + 1) };
                let q = decode(q);
                let t = decode(t);
                let length = q.len().max(t.len());
                let rate: u32 = rate.parse().unwrap();
                let (p, costs) = match *tariff {
                    "ont" => (Pair::new(q, t, model::DUAL), None),
                    "affine" => (Pair::new(q, t, model::SINGLE), None),
                    "sr" => (Pair::new(q, t, Scheme([2, 8, 12, 2, 24, 1, 1])), None),
                    "hifi" => (Pair::new(q, t, Scheme([1, 4, 6, 2, 26, 1, 1])), None),
                    _ => {
                        let costs = Tariff::new(
                            tariff.split(',').map(|x| x.parse().unwrap()).collect::<Vec<_>>().try_into().unwrap(),
                        );
                        let scheme = if costs.dual() { model::DUAL } else { model::SINGLE };
                        (Pair { query: q, target: t, encoded: Vec::new(), scheme, capture: None }, Some(costs))
                    }
                };
                if let Some(x) = costs {
                    let safe = usize::MAX / (2 * (p.query.len() + p.target.len()) + 4);
                    assert!(
                        x.x <= safe && x.gaps.iter().all(|&(o, e)| o <= safe && e <= safe),
                        "custom tariff exceeds benchmark oracle headroom"
                    );
                }
                assert!(!p.ambiguous(), "use a literal tariff for ambiguous symbols");
                let g = Group {
                    label: "synth".into(),
                    kind: (*kind).into(),
                    bin: key.clone(),
                    length,
                    rate,
                    seed: seed.parse().unwrap(),
                    events: (length * rate as usize + 5000) / 10000,
                    inputs: vec![p],
                };
                panel.group(g, costs)?;
                if measure == "profile" {
                    break;
                }
            }
        }
        _ => return Err(io::Error::other("unknown panel")),
    }
    panel.csv.flush()?;
    panel.limits.flush()
}
