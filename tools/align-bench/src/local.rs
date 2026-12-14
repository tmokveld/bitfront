use crate::{Mode, heap, path::check_edits, timing::{median, samples}, workload::Case, write_bounds};
use bitfront::{Op, local};
use std::{hint::black_box, io::{self, Write}};

#[path = "../../../src/tests/local/oracle.rs"]
mod oracle;
use oracle::{affine_score, replay_affine, smith_waterman};

#[cfg(feature = "lwfa")]
mod lwfa;
#[cfg(feature = "parasail")]
mod parasail;

// Template length, planted edits per 10,000, query and target padding per end.
type Workload = (usize, u32, usize, usize);
const PANEL: &[Workload] = &[
    (1000, 0, 0, 0), (1000, 100, 0, 0), (1000, 500, 0, 0),
    (1000, 1000, 0, 0), (1000, 1500, 0, 0), (1000, 2000, 0, 0),
    (1000, 2500, 0, 0), (1000, 3000, 0, 0), (1000, 6000, 0, 0),
    (1000, 0, 8, 8), (1000, 0, 32, 32), (1000, 0, 64, 64),
    (1000, 0, 128, 128), (1000, 0, 256, 256),
    (1000, 100, 32, 32), (1000, 500, 32, 32),
    (128, 0, 0, 960), (128, 78, 0, 960), (128, 1000, 0, 960),
    (4096, 100, 0, 0),
];
const USAGE: &str = "Usage: --bench local -- [--affine MATCH MISMATCH OPEN EXTEND] [--case TEMPLATE_BP RATE_BP QUERY_CLIP TARGET_CLIP]";

fn pad(mut core: Vec<u8>, clip: usize, byte: u8) -> Vec<u8> {
    if clip > 0 {
        let n = core.len();
        core.resize(n + 2 * clip, byte);
        core.copy_within(..n, clip);
        core[..clip].fill(byte);
    }
    core
}

fn validate(q: &[u8], t: &[u8], score: usize) {
    assert_eq!(score, smith_waterman(q, t));
    let hit = local::locate(q, t).unwrap();
    assert_eq!(hit.score, score);
    assert_eq!(hit.query.len() + hit.target.len(), score + 3 * hit.edits);
    assert_eq!(bitfront::distance(&q[hit.query], &t[hit.target]).unwrap(), hit.edits);
    let path = local::align(q, t).unwrap();
    assert_eq!(path.score, score);
    assert_eq!(path.query.len() + path.target.len(), score + 3 * path.edits);
    let runs = path.runs.into_iter().map(|r| (r.op, r.len));
    check_edits(&q[path.query], &t[path.target], path.edits, runs);
}

#[derive(Clone, Copy)]
enum Task {
    Score, Locate, Align, SmithWaterman,
    #[cfg(feature = "lwfa")]
    Wavefront(lwfa::Kernel),
    #[cfg(feature = "parasail")]
    Parasail(parasail::Kernel),
}

fn report(cases: &[Workload], costs: Option<[usize; 4]>, probe: Option<&heap::Probe>) -> io::Result<()> {
    let affine = || costs.map(|[r, b, o, e]| local::Aligner::new(r, b, o, e).unwrap());
    #[cfg(feature = "parasail")]
    let matrix = parasail::Matrix::new(costs.unwrap_or([2, 1, 0, 2]));
    #[cfg(feature = "parasail")]
    let native = |name| Task::Parasail(parasail::Kernel::new(name));
    let tasks = [
        ("score", Task::Score), ("locate", Task::Locate), ("align", Task::Align),
        ("SW score", Task::SmithWaterman),
        #[cfg(feature = "lwfa")]
        ("lWFA score", Task::Wavefront(lwfa::Kernel::Score)),
        #[cfg(feature = "lwfa")]
        ("lWFA path", Task::Wavefront(lwfa::Kernel::Path)),
        #[cfg(feature = "lwfa")]
        ("lBiWFA path", Task::Wavefront(lwfa::Kernel::Bidirectional)),
        #[cfg(feature = "parasail")]
        ("Striped score", native(c"sw_striped_16")),
        #[cfg(feature = "parasail")]
        ("Scan score", native(c"sw_scan_16")),
        #[cfg(feature = "parasail")]
        ("Diag score", native(c"sw_diag_16")),
        #[cfg(feature = "parasail")]
        ("Striped path", native(c"sw_trace_striped_16")),
        #[cfg(feature = "parasail")]
        ("Scan path", native(c"sw_trace_scan_16")),
        #[cfg(feature = "parasail")]
        ("Diag path", native(c"sw_trace_diag_16")),
    ];
    let mut out = io::stdout().lock();
    let unit = if probe.is_some() { "peak live heap (B)" } else { "median ns/pair" };
    match costs {
        Some([r, b, o, e]) => writeln!(out, "\n### Local affine +{r}/-{b}, gap {o}+{e}n, {unit}\n")?,
        None => writeln!(out, "\n### Local {unit}\n")?,
    }
    write!(out, "| Template bp | Planted | Q clip | T clip | Penalty |")?;
    for (name, _) in tasks { write!(out, " {name} |")?; }
    writeln!(out, "\n|{}", "---:|".repeat(5 + tasks.len()))?;
    for &(length, rate, qp, tp) in cases {
        let core = Case::seeded(Mode::Global, length, rate, 0, None);
        let mut penalty = (usize::MAX, 0);
        let mut reference = affine();
        let pairs: [_; 4] = std::array::from_fn(|i| {
            let (q, t) = core.pair(i);
            // Neither padding byte occurs in the other input or the DNA core.
            let (q, t) = (pad(q, qp, b'X'), pad(t, tp, b'Y'));
            let score = match &mut reference {
                Some(a) => a.score(&q, &t).unwrap(),
                None => local::score(&q, &t).unwrap(),
            };
            if probe.is_none() {
                if let (Some(a), Some(c)) = (&mut reference, costs) {
                    assert_eq!(score as i128, affine_score::<false>(&q, &t, c));
                    let loc = a.locate(&q, &t).unwrap();
                    assert_eq!(loc.score, score);
                    assert_eq!(affine_score::<true>(&q[loc.query], &t[loc.target], c), score as i128);
                    let hit = a.align(&q, &t).unwrap();
                    assert_eq!(hit.score, score);
                    replay_affine(&q[hit.query], &t[hit.target], c, score, hit.runs.iter().map(|r| (r.op, r.len)));
                } else {
                    validate(&q, &t, score);
                }
                #[cfg(feature = "parasail")]
                for (_, task) in tasks {
                    if let Task::Parasail(kernel) = task {
                        matrix.run(kernel, &q, &t, Some(score));
                    }
                }
            }
            let reward = costs.map_or(2, |c| c[0]);
            let cost = (reward * (q.len() + t.len()) - 2 * score) / if reward % 2 == 0 { 2 } else { 1 };
            penalty = (penalty.0.min(cost), penalty.1.max(cost));
            (q, t, score)
        });
        let make = |task| {
            let pairs = &pairs;
            let mut a = match task {
                Task::Score | Task::Locate | Task::Align => affine(),
                _ => None,
            };
            #[cfg(feature = "parasail")]
            let matrix = &matrix;
            #[cfg(feature = "lwfa")]
            let mut wavefront = if let Task::Wavefront(kernel) = task {
                let mut engine = lwfa::Aligner::new(kernel);
                if probe.is_none() {
                    for (q, t, score) in pairs { engine.run(q, t, Some(*score)); }
                }
                Some(engine)
            } else { None };
            move || {
                for (q, t, _) in pairs {
                    let (q, t) = (black_box(q.as_slice()), black_box(t.as_slice()));
                    match (task, a.as_mut()) {
                        (Task::Score, Some(a)) => { black_box(a.score(q, t).unwrap()); }
                        (Task::Locate, Some(a)) => { black_box(a.locate(q, t).unwrap()); }
                        (Task::Align, Some(a)) => { black_box(a.align(q, t).unwrap()); }
                        (Task::Score, None) => { black_box(local::score(q, t).unwrap()); }
                        (Task::Locate, None) => { black_box(local::locate(q, t).unwrap()); }
                        (Task::Align, None) => { black_box(local::align(q, t).unwrap()); }
                        (Task::SmithWaterman, _) => match costs {
                            Some(c) => { black_box(affine_score::<false>(q, t, c)); }
                            None => { black_box(smith_waterman(q, t)); }
                        },
                        #[cfg(feature = "lwfa")]
                        (Task::Wavefront(_), _) => wavefront.as_mut().unwrap().run(q, t, None),
                        #[cfg(feature = "parasail")]
                        (Task::Parasail(kernel), _) => matrix.run(kernel, q, t, None),
                    }
                }
            }
        };
        let values = match probe {
            Some(p) => tasks.map(|(_, task)| p.peak(|| make(task), |sweep| sweep())),
            None => {
                let mut engines = tasks.map(|(_, task)| make(task));
                samples(pairs.len(), |i| engines[i]()).map(median)
            }
        };
        write!(out, "| {length} | {:.2}% | {qp} | {tp} | ", f64::from(rate) / 100.)?;
        write_bounds(&mut out, penalty)?;
        for v in values { write!(out, " | {v}")?; }
        writeln!(out, " |")?;
    }
    out.flush()
}

pub fn run_local() -> io::Result<()> {
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    if args.last().is_some_and(|s| s == "--bench") { args.pop(); }
    let invalid = || io::Error::new(io::ErrorKind::InvalidInput, USAGE);
    let (costs, args) = match args.as_slice() {
        [flag, r, b, o, e, rest @ ..] if flag == "--affine" => {
            let number = |s: &str| s.parse::<u16>().map(usize::from).map_err(|_| invalid());
            let (r, b, o, e) = (number(r)?, number(b)?, number(o)?, number(e)?);
            if r == 0 || b == 0 || e == 0 || r.max(b).max(o + e) > i16::MAX as usize { return Err(invalid()); }
            (Some([r, b, o, e]), rest)
        }
        args => (None, args),
    };
    let single;
    let cases = match args {
        [] => PANEL,
        [flag] if flag == "--help" || flag == "-h" => { println!("{USAGE}"); return Ok(()); }
        [flag, len, rate, q, t] if flag == "--case" => {
            let number = |s: &str| s.parse::<u32>().map_err(|_| invalid());
            let (n, rate, q, t) = (number(len)?, number(rate)?, number(q)?, number(t)?);
            // Up to two query bytes per template byte after planted edits.
            let max = 3 * u64::from(n) + 2 * (u64::from(q) + u64::from(t));
            if n == 0 || rate > 10_000 || max >= i32::MAX as u64 { return Err(invalid()); }
            single = [(n as usize, rate, q as usize, t as usize)];
            &single
        }
        _ => return Err(invalid()),
    };
    #[cfg(feature = "lwfa")]
    let costs = match costs {
        None | Some(lwfa::COSTS) => Some(lwfa::COSTS),
        _ => return Err(io::Error::new(io::ErrorKind::InvalidInput, "lwfa requires --affine 2 6 5 3")),
    };
    if heap::in_worker() { return report(cases, costs, Some(&heap::Probe::load()?)); }
    report(cases, costs, None)?;
    heap::append_tables(io::stdout())
}
