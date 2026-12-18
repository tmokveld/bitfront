// Built by revisions.py in a temporary Cargo workspace. Both revisions see
// identical slices, CPU features and compiler settings. Each keeps its own
// rust-edlib requirement, so backend changes are part of the comparison.
#[allow(dead_code)] // The cross-library comparisons use additional heap and workload helpers.
#[path = "src/heap.rs"]
mod heap;
#[allow(dead_code)]
#[path = "src/workload.rs"]
mod workload;
#[path = "src/samples.rs"]
mod samples;
#[allow(dead_code)]
#[path = "../../src/tests/local/oracle.rs"]
mod oracle;
#[path = "src/revision_panel.rs"]
mod panel;

use bitfront::Op;
use samples::{median, sample};
use std::{env, hint::black_box, io, process::Stdio, str::Lines, time::Duration};
use workload::Mode;

const BASELINE: &str = env!("BITFRONT_BASELINE");

mod release {
    use previous as bf;
    include!("src/revision_engine.rs");
}
mod tree {
    use bitfront as bf;
    include!("src/revision_engine.rs");
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Model { Edit(Mode), Affine(Mode), Dual(Mode), Fixed, Local, LocalDual }

impl Model {
    fn local(self) -> bool { matches!(self, Self::Fixed | Self::Local | Self::LocalDual) }

    fn placement(self) -> Option<Mode> {
        match self {
            Self::Edit(m) | Self::Affine(m) | Self::Dual(m) => Some(m),
            _ => None,
        }
    }

    fn costs(self) -> [usize; 6] {
        match self {
            Self::Edit(_) => [0, 1, 0, 1, 0, 1],
            Self::Affine(_) => [0, 2, 5, 1, 5, 1],
            Self::Dual(_) => [0, 4, 6, 2, 24, 1],
            Self::Fixed => [2, 1, 0, 2, 0, 2],
            Self::Local => [2, 6, 5, 3, 5, 3],
            Self::LocalDual => [2, 6, 4, 2, 24, 1],
        }
    }
}

#[derive(Clone, Copy, Debug)]
enum Task { Score, Locate, Summary, Path }

struct Pair {
    query: Vec<u8>,
    target: Vec<u8>,
    cutoff: Option<usize>,
}

impl Pair {
    fn inputs(&self) -> (&[u8], &[u8], Option<usize>) {
        (black_box(&self.query), black_box(&self.target), self.cutoff)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Phase { Direct, Compile, Cold, Steady, Batch }

struct Row<'a> {
    id: &'a str,
    calls: usize,
    target_bp: usize,
    search: bool,
}

// Warm each reusable engine with exactly one complete sweep before measuring.
// Constructing fresh engines for cold calls includes destruction in the time.
fn job<A>(phase: Phase, count: usize, make: impl Fn() -> A, run: impl Fn(&mut A, usize)) -> impl FnMut() {
    let reuse = matches!(phase, Phase::Direct | Phase::Steady | Phase::Batch);
    let mut engine = reuse.then(&make);
    let mut sweep = move || match phase {
        Phase::Compile => drop(black_box(make())),
        Phase::Cold => { for i in 0..count { run(&mut black_box(make()), i); } }
        Phase::Direct | Phase::Steady => { for i in 0..count { run(engine.as_mut().unwrap(), i); } }
        // One batch call returns all `count` results. Normalize time per pair as usual.
        Phase::Batch => run(engine.as_mut().unwrap(), 0),
    };
    if reuse { sweep(); }
    sweep
}

fn memory<A>(probe: &heap::Probe, phase: Phase, count: usize, make: impl Fn() -> A, run: impl Fn(&mut A, usize)) {
    probe.begin();
    let mut sweep = job(phase, count, make, run);
    let retained = probe.live();
    probe.reset();
    sweep();
    let (allocations, bytes) = probe.totals();
    drop(sweep);
    let peak = probe.end();
    println!("{peak},{retained},{allocations},{bytes}");
}

enum Pass<'a> {
    Heap(heap::Probe),
    Time { heaps: Lines<'a>, minimum: Duration },
}

impl Pass<'_> {
    fn compare<A, B>(
        &mut self, row: Row<'_>, phases: &[Phase],
        old: impl Fn() -> A, new: impl Fn() -> B,
        run_old: impl Fn(&mut A, usize), run_new: impl Fn(&mut B, usize),
    ) {
        let mut compile = [0; 2];
        let mut cold = [0; 2];
        for &phase in phases {
            let count = if phase == Phase::Compile { 1 } else { row.calls };
            let label = format!("{phase:?}").to_lowercase();
            let id = |version| format!("{},{},{version},{label}", env::consts::ARCH, row.id);
            let versions = [BASELINE, "working"];
            match self {
                Self::Heap(probe) => {
                    print!("{},", id(versions[0]));
                    memory(probe, phase, count, &old, &run_old);
                    print!("{},", id(versions[1]));
                    memory(probe, phase, count, &new, &run_new);
                }
                Self::Time { heaps, minimum } => {
                    let mut baseline = job(phase, count, &old, &run_old);
                    let mut candidate = job(phase, count, &new, &run_new);
                    let rounds = sample::<2>(count, |i| if i == 0 { baseline() } else { candidate() }, *minimum, *minimum);
                    for (i, times) in rounds.into_iter().enumerate() {
                        let key = id(versions[i]);
                        let totals = heaps.next().expect("missing heap row").strip_prefix(&format!("{key},"))
                            .expect("heap and timing workloads differ");
                        let ns = median(times);
                        assert!(ns > 0, "unmeasurable call: {key}");
                        let mad = median(times.map(|n| n.abs_diff(ns)));
                        let calls_per_s = 1e9 / ns as f64;
                        let mut amortize = String::new();
                        match phase {
                            Phase::Compile => compile[i] = ns,
                            Phase::Cold => cold[i] = ns,
                            Phase::Steady if cold[i] > ns => amortize = compile[i].div_ceil(cold[i] - ns).to_string(),
                            _ => (),
                        }
                        print!("{key},{count},{ns},{mad},{calls_per_s:.3},");
                        if phase != Phase::Compile && !row.search { print!("{calls_per_s:.3}"); }
                        print!(",");
                        if phase != Phase::Compile { print!("{:.3}", calls_per_s * row.target_bp as f64); }
                        print!(",{amortize},{totals}");
                        for ns in times { print!(",{ns}"); }
                        println!();
                    }
                }
            }
        }
    }
}

fn main() -> io::Result<()> {
    let smoke = env::args().any(|arg| arg == "--smoke");
    assert_eq!(env::var("RAYON_NUM_THREADS").as_deref(), Ok("1"));
    if heap::in_worker() {
        panel::run(&mut Pass::Heap(heap::Probe::load()?), smoke);
    } else {
        let child = heap::worker()?.args(env::args_os().skip(1)).stderr(Stdio::inherit()).output()?;
        if !child.status.success() { return Err(io::Error::other(format!("heap worker: {}", child.status))); }
        let output = String::from_utf8(child.stdout).map_err(io::Error::other)?;
        let minimum = if smoke { Duration::from_micros(500) } else { Duration::from_millis(5) };
        let mut pass = Pass::Time { heaps: output.lines(), minimum };
        println!("arch,case,model,mode,length,rate_bp,patterns,target_bp,inputs,bound,cutoffs,scores,task,revision,phase,\
            calls,median_ns,mad_ns,calls_per_s,alignments_per_s,bases_per_s,amortize_calls,\
            peak_bytes,retained_bytes,allocations,allocated_bytes,\
            round_1_ns,round_2_ns,round_3_ns,round_4_ns,round_5_ns,round_6_ns,round_7_ns,round_8_ns,round_9_ns");
        panel::run(&mut pass, smoke);
        if let Pass::Time { mut heaps, .. } = pass { assert!(heaps.next().is_none(), "unexpected heap rows"); }
    }
    Ok(())
}
