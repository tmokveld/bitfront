use crate::{heap, path::check_edits, timing::{Samples, median, samples}, write_bounds};
use bitfront::{Op, affine::Gap, local};
use crate::workload::RATE_PAIRS;
use std::{
    env, hash::{DefaultHasher, Hash, Hasher}, hint::black_box, io::{self, Write},
    process::Stdio, str::Lines, time::Instant,
};

mod panel;
use panel::Workload;

#[path = "../../../src/tests/local/oracle.rs"]
mod oracle;
use oracle::{affine_score, replay_two_piece, smith_waterman, two_piece_score};

#[cfg(feature = "lwfa")]
mod lwfa;
#[cfg(feature = "parasail")]
mod parasail;
#[cfg(any(feature = "seqan3", feature = "ssw"))]
mod sw;

// Template length, planted edits per 10,000, query and target padding per end.
type Template = (usize, u32, usize, usize);
const PANEL: &[Template] = &[
    (1000, 0, 0, 0), (1000, 100, 0, 0), (1000, 500, 0, 0),
    (1000, 1000, 0, 0), (1000, 1500, 0, 0), (1000, 2000, 0, 0),
    (1000, 2500, 0, 0), (1000, 3000, 0, 0), (1000, 6000, 0, 0),
    (1000, 0, 8, 8), (1000, 0, 32, 32), (1000, 0, 64, 64),
    (1000, 0, 128, 128), (1000, 0, 256, 256),
    (1000, 100, 32, 32), (1000, 500, 32, 32),
    (128, 0, 0, 960), (128, 78, 0, 960), (128, 1000, 0, 960),
    (4096, 100, 0, 0),
];
const USAGE: &str = "Usage: --bench local -- [--affine MATCH MISMATCH OPEN EXTEND | --two-piece MATCH MISMATCH OPEN1 EXTEND1 OPEN2 EXTEND2]\n  \
    [--case TEMPLATE_BP RATE_BP QUERY_CLIP TARGET_CLIP | --panel NAMES [--bitfront-only] [--version baseline|initial|previous|final]]\n  \
    --panel writes CSV. NAMES: all or distinct comma-separated rate,length,clip,extra,held,offset,validation,short.";

#[derive(Clone, Copy)]
enum Model { Fixed, Affine([usize; 4]), Dual([usize; 6]) }

impl Model {
    fn aligner(self) -> Option<local::Aligner> {
        match self {
            Self::Fixed => None,
            Self::Affine([r, b, o, e]) => Some(local::Aligner::new(r, b, o, e).unwrap()),
            Self::Dual([r, b, o, e, p, f]) => Some(local::Aligner::two_piece(
                r, b, Gap { open: o, extend: e }, Gap { open: p, extend: f },
            ).unwrap()),
        }
    }

    fn name(self) -> &'static str {
        match self { Self::Fixed => "fixed", Self::Affine(_) => "affine", Self::Dual(_) => "dual" }
    }

    fn penalties(self) -> [usize; 6] {
        match self {
            Self::Fixed => [2, 1, 0, 2, 0, 2],
            Self::Affine(c) => oracle::single_piece(c),
            Self::Dual(c) => c,
        }
    }

    fn reward(self) -> usize { self.penalties()[0] }

    fn scalar(self, q: &[u8], t: &[u8]) -> i128 {
        match self {
            Self::Fixed => smith_waterman(q, t) as i128,
            Self::Affine(c) => affine_score::<false>(q, t, c),
            Self::Dual(c) => two_piece_score::<false>(q, t, c),
        }
    }

    fn validate(self, a: Option<&mut local::Aligner>, pair: &Pair) {
        let Pair { q, t, score, minimum } = pair;
        let score = *score;
        let want = (score >= minimum.unwrap_or(0)).then_some(score);
        if let Some(a) = a {
            let (loc, path) = if let Some(&k) = minimum.as_ref() {
                assert_eq!(a.score_at_least(q, t, k).unwrap(), want);
                (a.locate_at_least(q, t, k).unwrap(), a.align_at_least(q, t, k).unwrap())
            } else {
                (Some(a.locate(q, t).unwrap()), Some(a.align(q, t).unwrap()))
            };
            assert_eq!(loc.as_ref().map(|h| h.score), want);
            assert_eq!(path.as_ref().map(|h| h.score), want);
            let (Some(loc), Some(path)) = (loc, path) else { return; };
            if score == 0 {
                assert_eq!((&loc.query, &loc.target), (&(0..0), &(0..0)));
                assert_eq!((&path.query, &path.target), (&(0..0), &(0..0)));
            }
            let costs = self.penalties();
            // Replay certifies the location as well when both operations
            // select the same ranges. Only a different tie needs a global DP.
            if loc.query != path.query || loc.target != path.target {
                let (x, y) = (&q[loc.query], &t[loc.target]);
                assert_eq!(two_piece_score::<true>(x, y, costs), score as i128);
            }
            let (x, y) = (&q[path.query], &t[path.target]);
            let runs = path.runs.iter().map(|r| (r.op, r.len));
            replay_two_piece(x, y, costs, score, runs);
        } else {
            let (loc, path) = if let Some(&k) = minimum.as_ref() {
                assert_eq!(local::score_at_least(q, t, k).unwrap(), want);
                (local::locate_at_least(q, t, k).unwrap(), local::align_at_least(q, t, k).unwrap())
            } else {
                (Some(local::locate(q, t).unwrap()), Some(local::align(q, t).unwrap()))
            };
            assert_eq!(loc.as_ref().map(|h| h.score), want);
            assert_eq!(path.as_ref().map(|h| h.score), want);
            let (Some(loc), Some(path)) = (loc, path) else { return; };
            assert_eq!(loc.query.len() + loc.target.len(), score + 3 * loc.edits);
            assert_eq!(bitfront::distance(&q[loc.query], &t[loc.target]).unwrap(), loc.edits);
            assert_eq!(path.query.len() + path.target.len(), score + 3 * path.edits);
            assert!(path.runs.windows(2).all(|w| w[0].op != w[1].op));
            let runs = path.runs.into_iter().map(|r| (r.op, r.len));
            check_edits(&q[path.query], &t[path.target], path.edits, runs);
        }
    }
}

struct Pair {
    q: Vec<u8>,
    t: Vec<u8>,
    score: usize,
    minimum: Option<usize>,
}

#[derive(Clone, Copy)]
enum Task {
    Score, Locate, Align, SmithWaterman,
    #[cfg(feature = "lwfa")]
    Wavefront(lwfa::Kernel),
    #[cfg(feature = "parasail")]
    Parasail(parasail::Kernel),
    #[cfg(any(feature = "seqan3", feature = "ssw"))]
    NativeSw(sw::Kernel, bool),
}

type Job = (&'static str, &'static str, Task);
const SCORE: Job = ("Bitfront", "score", Task::Score);
const LOCATE: Job = ("Bitfront", "locate", Task::Locate);
const ALIGN: Job = ("Bitfront", "align", Task::Align);
const SW: Job = ("SW", "score", Task::SmithWaterman);

enum Measurement {
    Time(usize, Samples),
    Heap(usize, [usize; 2]),
}

struct Report<'a> {
    model: Model,
    version: Option<&'a str>,
    probe: Option<heap::Probe>,
    peaks: Lines<'a>,
    #[cfg(feature = "parasail")]
    matrix: Option<parasail::Matrix>,
}

impl Report<'_> {
    fn header(&self, out: &mut impl Write, jobs: &[Job]) -> io::Result<()> {
        let unit = if self.probe.is_some() { "peak live heap (B)" } else { "median ns/pair" };
        match self.model {
            Model::Fixed => writeln!(out, "\n### Local {unit}\n")?,
            Model::Affine([r, b, o, e]) => writeln!(out, "\n### Local affine +{r}/-{b}, gap {o}+{e}n, {unit}\n")?,
            Model::Dual([r, b, o, e, p, f]) => {
                writeln!(out, "\n### Local two-piece +{r}/-{b}, gap min({o}+{e}n, {p}+{f}n), {unit}\n")?;
            }
        }
        write!(out, "| Template bp | Planted | Q clip | T clip | Penalty |")?;
        for &(engine, op, _) in jobs {
            if engine == "Bitfront" { write!(out, " {op} |")?; }
            else { write!(out, " {engine} {} |", if op == "align" { "path" } else { op })?; }
        }
        writeln!(out, "\n|{}", "---:|".repeat(5 + jobs.len()))
    }

    fn row<const N: usize>(
        &mut self, out: &mut impl Write, work: Workload, jobs: [Job; N], first: bool,
    ) -> io::Result<()> {
        if first && self.version.is_none() { self.header(out, &jobs)?; }
        let (length, rate, qp, tp) = work.template;
        let model = self.model;
        let mut reference = model.aligner();
        let mut penalty = (usize::MAX, 0);
        #[cfg(feature = "parasail")]
        let matrix = self.matrix.as_ref();
        let count = if work.panel == "rate" { RATE_PAIRS } else { 4 };
        let pairs: Vec<_> = (0..count).map(|i| {
            let (q, t) = work.pair(i);
            let score = match &mut reference {
                Some(a) => a.score(&q, &t).unwrap(),
                None => local::score(&q, &t).unwrap(),
            };
            let pair = Pair { q, t, score, minimum: work.minimum(score) };
            if self.probe.is_none() {
                let expected = if work.exact_core() {
                    assert_eq!(pair.q[qp..qp + length], pair.t[tp..tp + length]);
                    (model.reward() * length) as i128
                } else {
                    model.scalar(&pair.q, &pair.t)
                };
                assert_eq!(score as i128, expected, "{} on {:?}, pair {i}", work.label(), work.template);
                model.validate(reference.as_mut(), &pair);
                #[cfg(any(feature = "parasail", feature = "seqan3", feature = "ssw"))]
                for (_, _, task) in jobs {
                    match task {
                        #[cfg(feature = "parasail")]
                        Task::Parasail(k) => matrix.unwrap().run(k, &pair.q, &pair.t, Some(score)),
                        #[cfg(any(feature = "seqan3", feature = "ssw"))]
                        Task::NativeSw(k, trace) => k.run(&pair.q, &pair.t, model.penalties(), trace, Some(score)),
                        _ => {}
                    }
                }
            }
            if self.version.is_none() {
                let reward = model.reward();
                let cost = (reward * (pair.q.len() + pair.t.len()) - 2 * score) / if reward % 2 == 0 { 2 } else { 1 };
                penalty = (penalty.0.min(cost), penalty.1.max(cost));
            }
            pair
        }).collect();
        drop(reference);
        let make = |task| {
            let pairs = &pairs;
            let mut a = match task {
                Task::Score | Task::Locate | Task::Align => model.aligner(),
                _ => None,
            };
            #[cfg(feature = "lwfa")]
            let mut wavefront = if let Task::Wavefront(kernel) = task {
                let mut engine = lwfa::Aligner::new(kernel);
                if self.probe.is_none() {
                    for pair in pairs { engine.run(&pair.q, &pair.t, Some(pair.score)); }
                }
                Some(engine)
            } else { None };
            move || {
                for pair in pairs {
                    let (q, t) = (black_box(pair.q.as_slice()), black_box(pair.t.as_slice()));
                    match (task, a.as_mut(), pair.minimum) {
                        (Task::Score, Some(a), None) => { black_box(a.score(q, t).unwrap()); }
                        (Task::Locate, Some(a), None) => { black_box(a.locate(q, t).unwrap()); }
                        (Task::Align, Some(a), None) => { black_box(a.align(q, t).unwrap()); }
                        (Task::Score, None, None) => { black_box(local::score(q, t).unwrap()); }
                        (Task::Locate, None, None) => { black_box(local::locate(q, t).unwrap()); }
                        (Task::Align, None, None) => { black_box(local::align(q, t).unwrap()); }
                        (Task::Score, Some(a), Some(k)) => { black_box(a.score_at_least(q, t, k).unwrap()); }
                        (Task::Locate, Some(a), Some(k)) => { black_box(a.locate_at_least(q, t, k).unwrap()); }
                        (Task::Align, Some(a), Some(k)) => { black_box(a.align_at_least(q, t, k).unwrap()); }
                        (Task::Score, None, Some(k)) => { black_box(local::score_at_least(q, t, k).unwrap()); }
                        (Task::Locate, None, Some(k)) => { black_box(local::locate_at_least(q, t, k).unwrap()); }
                        (Task::Align, None, Some(k)) => { black_box(local::align_at_least(q, t, k).unwrap()); }
                        (Task::SmithWaterman, _, _) => { black_box(model.scalar(q, t)); }
                        #[cfg(feature = "lwfa")]
                        (Task::Wavefront(_), _, _) => wavefront.as_mut().unwrap().run(q, t, None),
                        #[cfg(feature = "parasail")]
                        (Task::Parasail(kernel), _, _) => matrix.unwrap().run(kernel, q, t, None),
                        #[cfg(any(feature = "seqan3", feature = "ssw"))]
                        (Task::NativeSw(k, trace), _, _) => k.run(q, t, model.penalties(), trace, None),
                    }
                }
            }
        };
        let values = match &self.probe {
            Some(probe) => jobs.map(|(_, _, task)| {
                let mut live = [0; 2];
                let mut after = live.iter_mut();
                let peak = probe.peak(|| make(task), |sweep| {
                    sweep();
                    *after.next().unwrap() = probe.live();
                });
                Measurement::Heap(peak, live)
            }),
            None => {
                let mut engines = jobs.map(|(_, _, task)| make(task));
                if self.version.is_some() {
                    let mut hash = DefaultHasher::new();
                    for pair in &pairs {
                        (&pair.q, &pair.t, pair.score, pair.minimum).hash(&mut hash);
                    }
                    eprintln!("validated {} {:?} {}: inputs and scores {:016x}",
                        work.panel, work.template, work.label(), hash.finish());
                }
                let first = engines.each_mut().map(|engine| {
                    let start = Instant::now();
                    engine();
                    (start.elapsed().as_nanos() as usize + pairs.len() / 2) / pairs.len()
                });
                let rows: [Samples; N] = samples(pairs.len(), |i| engines[i]());
                std::array::from_fn(|i| Measurement::Time(first[i], rows[i]))
            }
        };
        if let Some(version) = self.version {
            for ((engine, op, _), value) in jobs.into_iter().zip(values) {
                let key = format!("{version},{},{},{length},{rate},{qp},{tp},{},{op},{engine}",
                    model.name(), work.panel, work.label());
                match value {
                    Measurement::Heap(peak, [a, b]) => writeln!(out, "{key}|{peak},{a},{b}")?,
                    Measurement::Time(first, samples) => {
                        let row = self.peaks.next().expect("missing local heap row");
                        let (id, metrics) = row.split_once('|').unwrap();
                        assert_eq!(id, key, "heap and timing workloads differ");
                        let [a, b, o, e, p, f] = model.penalties();
                        write!(out, "{key},{},{metrics},{},{},{first}", median(samples), pairs.len(), samples.len())?;
                        for ns in samples { write!(out, ",{ns}")?; }
                        writeln!(out, ",{a},{b},{o},{e},{p},{f}")?;
                    }
                }
            }
        } else {
            write!(out, "| {length} | {:.2}% | {qp} | {tp} | ", f64::from(rate) / 100.)?;
            write_bounds(out, penalty)?;
            for value in values {
                let v = match value {
                    Measurement::Heap(peak, _) => peak,
                    Measurement::Time(_, samples) => median(samples),
                };
                write!(out, " | {v}")?;
            }
            writeln!(out, " |")?;
        }
        Ok(())
    }
}

pub fn run_local() -> io::Result<()> {
    let mut args: Vec<_> = env::args().skip(1).collect();
    if args.last().is_some_and(|s| s == "--bench") { args.pop(); }
    let invalid = || io::Error::new(io::ErrorKind::InvalidInput, USAGE);
    let costs = |r: &str, b: &str, o: &str, e: &str| {
        let number = |s: &str| s.parse::<u16>().map(usize::from).map_err(|_| invalid());
        let (r, b, o, e) = (number(r)?, number(b)?, number(o)?, number(e)?);
        if r == 0 || b == 0 || e == 0 || r.max(b).max(o + e) > i16::MAX as usize { return Err(invalid()); }
        Ok([r, b, o, e])
    };
    let (model, args) = match args.as_slice() {
        [flag, r, b, o, e, rest @ ..] if flag == "--affine" => (Model::Affine(costs(r, b, o, e)?), rest),
        [flag, r, b, o, e, p, f, rest @ ..] if flag == "--two-piece" => {
            let [_, _, p, f] = costs(r, b, p, f)?;
            let [r, b, o, e] = costs(r, b, o, e)?;
            (Model::Dual([r, b, o, e, p, f]), rest)
        }
        args => (Model::Fixed, args),
    };
    #[cfg(feature = "lwfa")]
    let model = match model {
        Model::Fixed | Model::Affine(lwfa::COSTS) => Model::Affine(lwfa::COSTS),
        Model::Dual(_) => model,
        _ => return Err(io::Error::new(io::ErrorKind::InvalidInput, "lwfa requires --affine 2 6 5 3")),
    };
    let (mut version, mut only) = (None, false);
    let cases = match args {
        [] => PANEL.iter().map(|&spec| Workload::seeded("", spec)).collect(),
        [flag] if flag == "--help" || flag == "-h" => { println!("{USAGE}"); return Ok(()); }
        [flag, len, rate, q, t] if flag == "--case" => {
            let number = |s: &str| s.parse::<u32>().map_err(|_| invalid());
            let (n, rate, q, t) = (number(len)?, number(rate)?, number(q)?, number(t)?);
            // Up to two query bytes per template byte after planted edits.
            let max = 3 * u64::from(n) + 2 * (u64::from(q) + u64::from(t));
            if n == 0 || rate > 10_000 || max >= i32::MAX as u64 { return Err(invalid()); }
            vec![Workload::seeded("", (n as usize, rate, q as usize, t as usize))]
        }
        [flag, names, rest @ ..] if flag == "--panel" => {
            let mut options = rest.iter();
            while let Some(flag) = options.next() {
                match flag.as_str() {
                    "--bitfront-only" if !only => only = true,
                    "--version" if version.is_none() => {
                        let label = options.next().ok_or_else(invalid)?.as_str();
                        if !matches!(label, "baseline" | "initial" | "previous" | "final") { return Err(invalid()); }
                        version = Some(label);
                    }
                    _ => return Err(invalid()),
                }
            }
            version.get_or_insert("final");
            panel::select(names).ok_or_else(invalid)?
        }
        _ => return Err(invalid()),
    };

    let worker = heap::in_worker();
    let mut peaks = String::new();
    if version.is_some() && !worker {
        let output = heap::worker()?.args(env::args_os().skip(1)).stderr(Stdio::inherit()).output()?;
        if !output.status.success() {
            return Err(io::Error::other(format!("heap measurement failed: {}", output.status)));
        }
        peaks = String::from_utf8(output.stdout).map_err(io::Error::other)?;
        print!("version,model,panel,length,rate_bp,q_clip,t_clip,case,task,engine,median_ns,peak_bytes,live_first,live_second,pairs,rounds,first_ns");
        for round in 1..=Samples::default().len() { print!(",round_{round}_ns"); }
        println!(",reward,mismatch,open1,extend1,open2,extend2");
    }
    let native = |w: &Workload| !only && !matches!(model, Model::Dual(_)) && matches!(w.panel, "" | "rate" | "clip");
    let mut report = Report {
        model, version, peaks: peaks.lines(),
        probe: if worker { Some(heap::Probe::load()?) } else { None },
        #[cfg(feature = "parasail")]
        matrix: cases.iter().any(native).then(|| parasail::Matrix::new(match model {
            Model::Affine(c) => c, Model::Fixed => [2, 1, 0, 2], Model::Dual(_) => unreachable!(),
        })),
    };
    let mut out = io::stdout().lock();
    for (i, work) in cases.into_iter().enumerate() {
        if only || work.bounded() {
            report.row(&mut out, work, [SCORE, LOCATE, ALIGN], i == 0)?;
        } else if !native(&work) {
            report.row(&mut out, work, [SCORE, LOCATE, ALIGN, SW], i == 0)?;
        } else {
            #[cfg(feature = "parasail")]
            let simd = |name| Task::Parasail(parasail::Kernel::new(name));
            report.row(&mut out, work, [
                SCORE, LOCATE, ALIGN, SW,
                #[cfg(feature = "lwfa")]
                ("lWFA", "score", Task::Wavefront(lwfa::Kernel::Score)),
                #[cfg(feature = "lwfa")]
                ("lWFA", "align", Task::Wavefront(lwfa::Kernel::Path)),
                #[cfg(feature = "lwfa")]
                ("lBiWFA", "align", Task::Wavefront(lwfa::Kernel::Bidirectional)),
                #[cfg(feature = "parasail")]
                ("Striped", "score", simd(c"sw_striped_16")),
                #[cfg(feature = "parasail")]
                ("Scan", "score", simd(c"sw_scan_16")),
                #[cfg(feature = "parasail")]
                ("Diag", "score", simd(c"sw_diag_16")),
                #[cfg(feature = "parasail")]
                ("Striped", "align", simd(c"sw_trace_striped_16")),
                #[cfg(feature = "parasail")]
                ("Scan", "align", simd(c"sw_trace_scan_16")),
                #[cfg(feature = "parasail")]
                ("Diag", "align", simd(c"sw_trace_diag_16")),
                #[cfg(feature = "seqan3")]
                ("SeqAn3", "score", Task::NativeSw(sw::Kernel::SeqAn3, false)),
                #[cfg(feature = "seqan3")]
                ("SeqAn3", "align", Task::NativeSw(sw::Kernel::SeqAn3, true)),
                #[cfg(feature = "ssw")]
                ("SSW", "score", Task::NativeSw(sw::Kernel::Ssw, false)),
                #[cfg(feature = "ssw")]
                ("SSW", "align", Task::NativeSw(sw::Kernel::Ssw, true)),
            ], i == 0)?;
        }
    }
    assert!(report.peaks.next().is_none(), "unexpected extra local heap row");
    out.flush()?;
    drop(out);
    if worker || version.is_some() { Ok(()) } else { heap::append_tables(io::stdout()) }
}
