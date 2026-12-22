use crate::{Mode as Template, Task as Comparison, heap, native::decode_run, options::Options,
    timing::{Measurement, Samples, median, samples}, workload::{Case, RATE_PAIRS, Scenario}};
use bitfront::{Op, affine::{Aligner, Gap, Mode}};
use rust_wfa2::aligner::{AlignmentScope, AlignmentStatus, Heuristics, MemoryModel, WFAligner};
use std::{hint::black_box, io::{self, Write}};

#[cfg(feature = "ksw2")]
mod panel;

#[derive(Clone, Copy)]
enum Task { Score, Locate, Summary, Align }

const TASKS: [Task; 4] = [Task::Score, Task::Locate, Task::Summary, Task::Align];
type Model = fn() -> Aligner;
const AFFINE: Model = || Aligner::new(2, 5, 1).unwrap();
const TWO_PIECE: Model = || Aligner::two_piece(4, Gap { open: 6, extend: 2 }, Gap { open: 24, extend: 1 }).unwrap();

struct Pair {
    query: Vec<u8>,
    target: Vec<u8>,
    cutoff: Option<usize>,
}

fn pairs(template: Template, length: usize, rate: u32, flank: usize) -> [Pair; 4] {
    seeded(template, length, rate, flank)
}

fn seeded<const N: usize>(template: Template, length: usize, rate: u32, flank: usize) -> [Pair; N] {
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
    samples(inputs.len(), |i| TASKS[i].sweep(&mut aligners[i], mode, inputs)).map(median)
}

// [prefix, suffix] limits for the query and target, respectively.
fn free_ends(mode: Mode, target_len: usize) -> ([usize; 2], [usize; 2]) {
    match mode {
        Mode::Global => ([0, 0], [0, 0]),
        Mode::Prefix => ([0, 0], [0, target_len]),
        Mode::Suffix => ([0, 0], [target_len, 0]),
        Mode::Infix => ([0, 0], [target_len, target_len]),
        Mode::EndsFree { query_prefix, query_suffix, target_prefix, target_suffix } => {
            ([query_prefix, query_suffix], [target_prefix, target_suffix])
        }
    }
}

fn replay(
    query: &[u8], target: &[u8], padding: Mode, two_piece: bool,
    runs: impl ExactSizeIterator<Item = (Op, usize)>,
) -> usize {
    let (query_ends, target_ends) = free_ends(padding, target.len());
    let mismatch = if two_piece { 4 } else { 2 };
    let (mut i, mut j, mut cost) = (0, 0, 0);
    let mut previous = None;
    let count = runs.len();
    for (index, (op, n)) in runs.enumerate() {
        assert!(n > 0 && previous != Some(op), "empty or unmerged run");
        previous = Some(op);
        // WFA2 pads to both input lengths. Only the outermost run at
        // each end can be free, and it may also contain a paid gap.
        let gap = |[prefix, suffix]: [usize; 2]| {
            let mut paid = n;
            if index == 0 { paid = paid.saturating_sub(prefix); }
            if index + 1 == count { paid = paid.saturating_sub(suffix); }
            match paid {
                0 => 0,
                n if two_piece => (6 + 2 * n).min(24 + n),
                n => 5 + n,
            }
        };
        match op {
            Op::Match | Op::Mismatch => {
                let columns = query[i..i+n].iter().zip(&target[j..j+n]);
                for (q, t) in columns { assert_eq!(q == t, op == Op::Match); }
                if op == Op::Mismatch { cost += mismatch * n; }
                i += n;
                j += n;
            }
            Op::Insert => { i += n; cost += gap(query_ends); }
            Op::Delete => { j += n; cost += gap(target_ends); }
        }
    }
    assert_eq!((i, j), (query.len(), target.len()));
    cost
}

#[test]
fn replay_charges_only_the_unpadded_part_of_terminal_gaps() {
    let mode = Mode::EndsFree { query_prefix: 2, query_suffix: 2, target_prefix: 2, target_suffix: 2 };
    let runs = [(Op::Insert, 3), (Op::Match, 1), (Op::Delete, 4)];
    assert_eq!(replay(b"AAAC", b"CTTTT", mode, false, runs.into_iter()), 6 + 7);
    assert_eq!(replay(b"AAAC", b"CTTTT", mode, true, runs.into_iter()), 8 + 10);
    // One run can touch both ends, with no charged bytes left.
    assert_eq!(replay(b"", b"AC", Mode::Infix, false, [(Op::Delete, 2)].into_iter()), 0);
}

#[derive(Clone, Copy, PartialEq)]
enum Engine {
    Bitfront, Wfa, BiWfa,
    #[cfg(feature = "ksw2")]
    Ksw,
}

const STANDARD: [Engine; 3] = [Engine::Bitfront, Engine::Wfa, Engine::BiWfa];
#[cfg(not(feature = "ksw2"))]
const GLOBAL: [Engine; 3] = STANDARD;
#[cfg(feature = "ksw2")]
const GLOBAL: [Engine; 4] = [Engine::Bitfront, Engine::Wfa, Engine::BiWfa, Engine::Ksw];

impl Engine {
    fn name(self, task: Comparison) -> &'static str {
        match self {
            Self::Bitfront => "Bitfront",
            Self::Wfa if task == Comparison::Score => "WFA2 High",
            Self::Wfa => "WFA2 Singletrack",
            Self::BiWfa => "BiWFA",
            #[cfg(feature = "ksw2")]
            Self::Ksw => "KSW2",
        }
    }
}

fn measure<const N: usize>(
    engines: [Engine; N], mode: Mode, task: Comparison, two_piece: bool, probe: Option<&heap::Probe>, inputs: &[Pair],
) -> Measurement<N> {
    #[cfg(feature = "ksw2")]
    if engines.contains(&Engine::Ksw) {
        for p in inputs {
            crate::ksw2::Global::admit(&p.query, &p.target, task == Comparison::Path)
                .expect("KSW2 cannot run this global case; omit --features ksw2 for WFA2-only comparisons");
        }
    }
    let (operation, scope, model) = match task {
        Comparison::Score => (Task::Score, AlignmentScope::Score, MemoryModel::MemoryHigh),
        Comparison::Path => (Task::Align, AlignmentScope::Alignment, MemoryModel::MemorySingletrack),
    };
    let bitfront = if two_piece { TWO_PIECE } else { AFFINE };
    let native = |memory| {
        let builder = WFAligner::builder(scope, memory)
            .with_heuristics(Heuristics::none()).with_max_num_threads(1);
        let builder = if two_piece { builder.affine2p(4, 6, 2, 24, 1) } else { builder.affine(2, 5, 1) };
        builder.build().unwrap()
    };
    let score = |a: &mut WFAligner, p: &Pair| {
        let (q, t) = (black_box(p.query.as_slice()), black_box(p.target.as_slice()));
        let result = if mode == Mode::Global {
            a.align_end_to_end(q, t)
        } else {
            let ([qp, qs], [tp, ts]) = free_ends(mode, t.len());
            a.align_ends_free(q, qp as i32, qs as i32, t, tp as i32, ts as i32)
        };
        assert_eq!(result.status, AlignmentStatus::StatusAlgCompleted);
        // BiWFA's final score is on the CIGAR, not the wavefront snapshot.
        usize::try_from(-a.score()).unwrap()
    };
    let bf_sweep = |a: &mut Aligner| operation.sweep(a, mode, inputs);
    let native_sweep = |a: &mut WFAligner| {
        for p in inputs {
            black_box(score(a, p));
            // SAM runs use query=pattern and target=text, like Bitfront.
            if task == Comparison::Path { black_box(a.sam_packed_cigar(true)); }
        }
    };
    #[cfg(feature = "ksw2")]
    let ksw = || crate::ksw2::Global::new(two_piece, task == Comparison::Path);
    #[cfg(feature = "ksw2")]
    let ksw_sweep = |a: &mut crate::ksw2::Global| {
        for p in inputs {
            black_box(a.run(black_box(&p.query), black_box(&p.target)));
        }
    };
    if let Some(probe) = probe {
        return Measurement::Heap(engines.map(|engine| {
            let bytes = match engine {
                Engine::Bitfront => return probe.peak(bitfront, bf_sweep),
                Engine::Wfa => probe.peak(|| native(model), native_sweep),
                Engine::BiWfa => probe.peak(|| native(MemoryModel::MemoryUltraLow), native_sweep),
                #[cfg(feature = "ksw2")]
                Engine::Ksw => probe.peak(ksw, ksw_sweep),
            };
            assert!(bytes > 0, "heap sampler did not observe {}", engine.name(task));
            bytes
        }));
    }
    let mut b = bitfront();
    let mut wfa = engines.contains(&Engine::Wfa).then(|| native(model));
    let mut bi = native(MemoryModel::MemoryUltraLow);
    #[cfg(feature = "ksw2")]
    let mut k = engines.contains(&Engine::Ksw).then(ksw);
    for p in inputs {
        let expected = b.score(&p.query, &p.target, mode).unwrap();
        #[cfg(feature = "ksw2")]
        if let Some(a) = &mut k { a.check(&p.query, &p.target, expected); }
        if task == Comparison::Path {
            let hit = b.align(&p.query, &p.target, mode).unwrap();
            assert_eq!(hit.score, expected);
            let ([qp, qs], [tp, ts]) = free_ends(mode, p.target.len());
            assert!(hit.query.start <= qp && hit.query.end >= p.query.len() - qs);
            assert!(hit.target.start <= tp && hit.target.end >= p.target.len() - ts);
            assert!(hit.query.start == 0 || hit.target.start == 0);
            assert!(hit.query.end == p.query.len() || hit.target.end == p.target.len());
            // Bitfront's spans already exclude free overhangs. Charge every run.
            let runs = hit.runs.into_iter().map(|r| (r.op, r.len));
            assert_eq!(replay(&p.query[hit.query], &p.target[hit.target], Mode::Global, two_piece, runs), expected);
        }
        for a in wfa.iter_mut().chain([&mut bi]) {
            assert_eq!(score(a, p), expected);
            if task == Comparison::Path {
                let runs = a.sam_packed_cigar(true).into_iter().map(decode_run);
                assert_eq!(replay(&p.query, &p.target, mode, two_piece, runs), expected);
            }
        }
    }
    Measurement::Time(samples(inputs.len(), |i| match engines[i] {
        Engine::Bitfront => bf_sweep(&mut b),
        Engine::Wfa => native_sweep(wfa.as_mut().unwrap()),
        Engine::BiWfa => native_sweep(&mut bi),
        #[cfg(feature = "ksw2")]
        Engine::Ksw => ksw_sweep(k.as_mut().unwrap()),
    }))
}

// Keep one set of inputs for both tasks and both gap models.
pub(super) fn global_timings(bp: usize, rate: u32) -> impl Fn(Comparison, bool) -> [(&'static str, Samples); GLOBAL.len()] {
    let inputs: [Pair; RATE_PAIRS] = seeded(Template::Global, bp, rate, 0);
    move |task, two_piece| {
        let Measurement::Time(rows) = measure(GLOBAL, Mode::Global, task, two_piece, None, &inputs) else { unreachable!() };
        std::array::from_fn(|i| (GLOBAL[i].name(task), rows[i]))
    }
}

#[cfg(feature = "figures")]
pub(super) fn global_paths(bp: usize, probe: Option<&heap::Probe>) -> Measurement<3> {
    let inputs = pairs(Template::Global, bp, 100, 0);
    measure(STANDARD, Mode::Global, Comparison::Path, false, probe, &inputs)
}

const USAGE: &str = "Usage: --bench affine -- [[--two-piece] [--task score|path] --case MODE TEMPLATE_BP RATE_BP [--flank BP] [--free-ends BP]]\n  \
    MODE: global, prefix, suffix or infix for score or path.\n  \
    --flank BP: total extra target bases for prefix, suffix or infix (default 3 × TEMPLATE_BP).\n  \
    --free-ends BP: use the infix inputs with this limit at each end of both sequences.\n  \
    --case defaults to score with mismatch 2 and gap 5 + n.\n  \
    --two-piece uses mismatch 4 and gap min(6 + 2n, 24 + n) for score or path.\n  \
    With --features ksw2, use --panel matrix [--smoke] for global comparison CSV.";

fn comparison(mut args: impl Iterator<Item = String>, probe: Option<&heap::Probe>, unit: &str) -> Result<(), &'static str> {
    let mut case = None;
    let mut task = None;
    let mut two_piece = false;
    let mut flank = None;
    let mut free_ends = None;
    while let Some(flag) = args.next() {
        match flag.as_str() {
            "--case" if case.is_none() => {
                // Share the seeded case parser, but don't accept a cutoff or named controls.
                let fields = std::iter::once(flag).chain(args.by_ref().take(3));
                let options = Options::parse(fields)?.ok_or(USAGE)?;
                case = Some(options.case.filter(|c| c.scenario == Scenario::Seeded(None)).ok_or(USAGE)?);
            }
            "--task" if task.is_none() => {
                task = Some(match args.next().as_deref() {
                    Some("score") => Comparison::Score,
                    Some("path") => Comparison::Path,
                    _ => return Err("expected --task score or path"),
                });
            }
            "--two-piece" if !two_piece => two_piece = true,
            "--flank" if flank.is_none() => {
                flank = Some(args.next().and_then(|s| s.parse::<usize>().ok()).ok_or("invalid flank length")?);
            }
            "--free-ends" if free_ends.is_none() => {
                free_ends = Some(args.next().and_then(|s| s.parse::<usize>().ok()).ok_or("invalid free-end limit")?);
            }
            _ => return Err(USAGE),
        }
    }
    let mut case = case.ok_or(USAGE)?;
    let task = task.unwrap_or(Comparison::Score);
    if let Some(bp) = flank {
        if case.mode == Template::Global { return Err("--flank requires prefix, suffix or infix"); }
        // The edited query may be twice the template length. Keep the sum below i32::MAX.
        if bp >= i32::MAX as usize - 3 * case.length { return Err("flank makes the input pair too long"); }
        case.flank = bp;
    }
    let mode = match (case.mode, free_ends) {
        (Template::Global, None) => Mode::Global,
        (Template::Prefix, None) => Mode::Prefix,
        (Template::Suffix, None) => Mode::Suffix,
        (Template::Infix, None) => Mode::Infix,
        (Template::Infix, Some(n)) => Mode::EndsFree { query_prefix: n, query_suffix: n, target_prefix: n, target_suffix: n },
        _ => return Err("--free-ends requires --case infix"),
    };
    let inputs = pairs(case.mode, case.length, case.rate_bp, case.flank);
    if let Some(n) = free_ends {
        if inputs.iter().any(|p| n > p.query.len() || n > p.target.len()) {
            return Err("--free-ends exceeds a generated query or target length");
        }
    }
    let scoring = if two_piece { "two-piece affine" } else { "affine" };
    let label = if task == Comparison::Score { "score" } else { "path" };
    match free_ends {
        Some(n) => println!("\n### Four free ends {scoring} {label} ({n} bp per end, {} bp total flank): {unit}\n", case.flank),
        None if mode == Mode::Global => println!("\n### Global {scoring} {label}: {unit}\n"),
        None => println!("\n### {mode:?} {scoring} {label} ({} bp total flank): {unit}\n", case.flank),
    }
    if mode == Mode::Global {
        table(&case, task, GLOBAL, measure(GLOBAL, mode, task, two_piece, probe, &inputs));
    } else {
        table(&case, task, STANDARD, measure(STANDARD, mode, task, two_piece, probe, &inputs));
    }
    Ok(())
}

fn table<const N: usize>(case: &Case, task: Comparison, engines: [Engine; N], result: Measurement<N>) {
    let values = match result {
        Measurement::Time(rows) => rows.map(median),
        Measurement::Heap(bytes) => bytes,
    };
    print!("| Template bp | Edits |");
    for engine in engines {
        let name = if engine == Engine::BiWfa { "WFA2 BiWFA" } else { engine.name(task) };
        print!(" {name} |");
    }
    println!();
    print!("|---:|---:|");
    for _ in engines { print!("---:|"); }
    println!();
    print!("| {} | {:.2}% |", case.length, case.rate_bp as f64 / 100.0);
    for value in values { print!(" {value} |"); }
    println!();
}

pub fn run_affine() -> io::Result<()> {
    let probe = heap::in_worker().then(heap::Probe::load).transpose()?;
    let unit = if probe.is_some() { "peak live heap (B)" } else { "median ns/pair" };
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    // Cargo appends this flag to harness-free benchmarks.
    if args.last().is_some_and(|s| s == "--bench") { args.pop(); }
    match args.as_slice() {
        [] => operations(probe.as_ref(), unit),
        #[cfg(feature = "ksw2")]
        [flag, name, rest @ ..] if flag == "--panel" && name == "matrix" => {
            let smoke = match rest {
                [] => false,
                [s] if s == "--smoke" => true,
                _ => return Err(io::Error::new(io::ErrorKind::InvalidInput, USAGE)),
            };
            return panel::run(smoke, probe.as_ref());
        }
        [flag] if flag == "--help" || flag == "-h" => {
            println!("{USAGE}");
            return Ok(());
        }
        _ => comparison(args.into_iter(), probe.as_ref(), unit)
            .map_err(|message| io::Error::new(io::ErrorKind::InvalidInput, message))?,
    }
    if probe.is_none() {
        io::stdout().flush()?;
        heap::append_tables(io::stdout())?;
    }
    Ok(())
}

fn operations(probe: Option<&heap::Probe>, unit: &str) {
    println!("\n### Affine {unit}\n");
    println!("| Model | Workload | score | locate | summary | align |");
    println!("|---|---|---:|---:|---:|---:|");
    let scaled: Model = || Aligner::new(64, 160, 32).unwrap();
    let scaled_dual: Model = || Aligner::two_piece(128, Gap { open: 192, extend: 64 }, Gap { open: 768, extend: 32 }).unwrap();
    for (model, make) in [
        ("Affine", AFFINE), ("Two-piece", TWO_PIECE), ("Affine ×32", scaled), ("Two-piece ×32", scaled_dual),
    ] {
        let row = |name: &str, mode, inputs: &[Pair]| {
            let values = match probe {
                Some(probe) => TASKS.map(|task| probe.peak(make, |a| task.sweep(a, mode, inputs))),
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
        // Each phase-aligned start agrees until the last byte. Transposing
        // the containment must not turn the same miss into a scan per start.
        for p in &mut repeats {
            p.query.copy_from_slice(&p.target[..256]);
            p.query[255] = b'N';
            p.cutoff = Some(0);
        }
        row("Infix repeat at zero", Mode::Infix, &repeats);
        for p in &mut repeats { std::mem::swap(&mut p.query, &mut p.target); }
        let n = repeats[0].query.len();
        let transposed = Mode::EndsFree { query_prefix: n, query_suffix: n, target_prefix: 0, target_suffix: 0 };
        row("Transposed repeat at zero", transposed, &repeats);
        let mut bounded = pairs(Template::Infix, 128, 500, 896);
        row("Infix 5%", Mode::Infix, &bounded);
        let mut a = make();
        for p in &mut bounded { p.cutoff = Some(a.score(&p.query, &p.target, Mode::Infix).unwrap()); }
        row("Infix at optimum", Mode::Infix, &bounded);
        for p in &mut bounded { p.cutoff = Some(p.cutoff.unwrap().checked_sub(1).unwrap()); }
        row("Infix below optimum", Mode::Infix, &bounded);
    }
}
