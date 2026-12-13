use crate::{Mode as Template, heap, workload::Case};
use bitfront::affine::{Aligner, Gap, Mode};
use std::{hint::black_box, io::{self, Write}, time::{Duration, Instant}};

#[derive(Clone, Copy)]
enum Task { Score, Locate, Summary, Align }

const TASKS: [Task; 4] = [Task::Score, Task::Locate, Task::Summary, Task::Align];
const ROUNDS: usize = 9;
type Model = fn() -> Aligner;

struct Pair {
    query: Vec<u8>,
    target: Vec<u8>,
    cutoff: Option<usize>,
}

fn pairs(template: Template, length: usize, rate: u32, flank: usize) -> [Pair; 4] {
    let case = Case::seeded(template, length, rate, flank, None);
    std::array::from_fn(|i| {
        let (query, target) = case.pair(i);
        Pair { query, target, cutoff: None }
    })
}

impl Task {
    fn call(self, a: &mut Aligner, mode: Mode, p: &Pair) -> Option<usize> {
        let (q, t) = (black_box(p.query.as_slice()), black_box(p.target.as_slice()));
        // Consume the complete result and drop any runs inside the measurement.
        match (self, p.cutoff) {
            (Self::Score, None) => Some(black_box(a.score(q, t, mode).unwrap())),
            (Self::Locate, None) => Some(black_box(a.locate(q, t, mode).unwrap()).score),
            (Self::Summary, None) => Some(black_box(a.summary(q, t, mode).unwrap()).score),
            (Self::Align, None) => Some(black_box(a.align(q, t, mode).unwrap()).score),
            (Self::Score, Some(k)) => black_box(a.score_at_most(q, t, mode, k).unwrap()),
            (Self::Locate, Some(k)) => black_box(a.locate_at_most(q, t, mode, k).unwrap()).map(|hit| hit.score),
            (Self::Summary, Some(k)) => black_box(a.summary_at_most(q, t, mode, k).unwrap()).map(|hit| hit.score),
            (Self::Align, Some(k)) => black_box(a.align_at_most(q, t, mode, k).unwrap()).map(|hit| hit.score),
        }
    }

    fn sweep(self, a: &mut Aligner, mode: Mode, inputs: &[Pair]) {
        for p in inputs { self.call(a, mode, p); }
    }
}

fn times(make: Model, mode: Mode, inputs: &[Pair]) -> [usize; TASKS.len()] {
    let mut aligners = TASKS.map(|_| make());
    let mut reference = make();
    for p in inputs {
        let score = reference.score(&p.query, &p.target, mode).unwrap();
        let expected = Some(score).filter(|&s| p.cutoff.is_none_or(|k| s <= k));
        for (task, a) in TASKS.into_iter().zip(&mut aligners) {
            assert_eq!(task.call(a, mode, p), expected);
        }
    }
    let mut time = |i: usize, count| {
        let start = Instant::now();
        for _ in 0..count { TASKS[i].sweep(&mut aligners[i], mode, inputs); }
        start.elapsed()
    };
    let mut counts = [1; TASKS.len()];
    for (i, count) in counts.iter_mut().enumerate() {
        while time(i, *count) < Duration::from_micros(500) { *count *= 2; }
    }
    let mut samples = [[0; ROUNDS]; TASKS.len()];
    for round in 0..ROUNDS {
        for order in 0..TASKS.len() {
            let i = (round + order) % TASKS.len();
            let elapsed = time(i, counts[i]).as_nanos() as usize;
            let calls = counts[i] * inputs.len();
            samples[i][round] = (elapsed + calls / 2) / calls;
        }
    }
    samples.map(|mut row| { row.sort_unstable(); row[ROUNDS / 2] })
}

fn peaks(probe: &heap::Probe, make: Model, mode: Mode, inputs: &[Pair]) -> [usize; TASKS.len()] {
    TASKS.map(|task| {
        // Include cold growth, reuse and owned results, never another task's buffers.
        probe.begin();
        let mut a = make();
        task.sweep(&mut a, mode, inputs);
        task.sweep(&mut a, mode, inputs);
        drop(a);
        probe.end()
    })
}

pub fn run_affine() -> io::Result<()> {
    let probe = heap::in_worker().then(heap::Probe::load).transpose()?;
    let unit = if probe.is_some() { "peak live heap (B)" } else { "median ns/pair" };
    println!("\n### Affine {unit}\n");
    println!("| Model | Workload | score | locate | summary | align |");
    println!("|---|---|---:|---:|---:|---:|");
    let affine: Model = || Aligner::new(2, 5, 1).unwrap();
    let dual: Model = || Aligner::two_piece(4, Gap { open: 6, extend: 2 }, Gap { open: 24, extend: 1 }).unwrap();
    let sparse: Model = || Aligner::new(64, 160, 32).unwrap();
    let sparse_dual: Model = || Aligner::two_piece(128, Gap { open: 192, extend: 64 }, Gap { open: 768, extend: 32 }).unwrap();
    for (model, make) in [
        ("Affine", affine), ("Two-piece", dual), ("Affine ×32", sparse), ("Two-piece ×32", sparse_dual),
    ] {
        let row = |name: &str, mode, inputs: &[Pair]| {
            let values = match &probe {
                Some(probe) => peaks(probe, make, mode, inputs),
                None => times(make, mode, inputs),
            };
            print!("| {model} | {name} |");
            for value in values { print!(" {value} |"); }
            println!();
        };
        for (name, rate) in [("Global exact", 0), ("Global 1%", 100), ("Global 20%", 2000)] {
            row(name, Mode::Global, &pairs(Template::Global, 512, rate, 0));
        }
        let mut gap = pairs(Template::Global, 512, 100, 0);
        for p in &mut gap { p.target.splice(256..256, b"CAG".repeat(32)); }
        row("Global 96 bp deletion", Mode::Global, &gap);
        for p in &mut gap { std::mem::swap(&mut p.query, &mut p.target); }
        row("Global 96 bp insertion", Mode::Global, &gap);
        row("Prefix 5%", Mode::Prefix, &pairs(Template::Prefix, 128, 500, 896));
        row("Suffix 5%", Mode::Suffix, &pairs(Template::Suffix, 128, 500, 896));
        row("Infix exact", Mode::Infix, &pairs(Template::Infix, 64, 0, 4032));
        row("Infix one edit", Mode::Infix, &pairs(Template::Infix, 64, 156, 4032));
        let free = Mode::EndsFree { query_prefix: 16, query_suffix: 16, target_prefix: 16, target_suffix: 16 };
        row("Four free ends 5%", free, &pairs(Template::Infix, 256, 500, 24));
        let mut repeats = pairs(Template::Global, 8, 0, 0);
        for p in &mut repeats {
            p.target = p.target.repeat(128);
            p.query = p.query.repeat(32);
            for i in (7..256).step_by(32) { p.query[i] = b'N'; }
        }
        row("Infix repeat", Mode::Infix, &repeats);
        let mut bounded = pairs(Template::Infix, 128, 500, 896);
        row("Infix 5%", Mode::Infix, &bounded);
        let mut a = make();
        for p in &mut bounded { p.cutoff = Some(a.score(&p.query, &p.target, Mode::Infix).unwrap()); }
        row("Infix at optimum", Mode::Infix, &bounded);
        for p in &mut bounded { p.cutoff = Some(p.cutoff.unwrap().checked_sub(1).unwrap()); }
        row("Infix below optimum", Mode::Infix, &bounded);
    }
    if probe.is_none() {
        io::stdout().flush()?;
        heap::append_tables(io::stdout())?;
    }
    Ok(())
}
