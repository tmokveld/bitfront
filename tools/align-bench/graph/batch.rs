//! One immutable DAG per workload. Only the worker and the pool vary.
//! graph.py builds this twice so allocator instrumentation never affects timing.
#![allow(unexpected_cfgs, dead_code)]

mod cases;
mod heap;
mod input;
#[path = "../../cli/src/line.rs"]
mod line;
mod oracle;
#[path = "../../cli/src/graph/output.rs"]
mod output;

use bitfront::{
    Op,
    graph::{
        Aligner, Dag, Placement, SOURCE,
        batch::{self, Request},
        io::Target,
    },
};
use cases::{Input, Rng};
use input::{Format, Record, Records};
use oracle::{Fees, Hit, Mode, Reference};
use output::{Answer, Output};
use rayon::{ThreadPool, ThreadPoolBuilder};
use std::{
    cell::Cell,
    hint::black_box,
    io::{self, BufWriter, Write},
    path::Path,
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
    time::{Duration, Instant},
};

fn codec_error(e: bitfront::graph::io::Error) -> io::Error {
    io::Error::other(e)
}

type Read<'a> = Request<&'a [u8]>;

fn workload(name: &str, n: usize, count: usize) -> (Input, Vec<Record>, Vec<Option<usize>>) {
    let (input, truth) = cases::graph(if n < 96 { "fork" } else { "ladder" }, n, 42);
    let (reads, bounds) = (0..count)
        .map(|i| {
            let (edits, k) = match name {
                "tiny" | "few" | "short" => ("exact", None),
                "skew" if i == 0 => ("mix900", None),
                "skew" => ("len31", Some(1)),
                "noisy" => ("mix600", None),
                "uneven" if i % 16 == 0 => ("mix900", None),
                "uneven" if i % 8 == 0 => ("exact", Some(0)),
                "uneven" => ("len31", Some(1)),
                "cutoff" if i % 16 == 0 => ("exact", Some(0)),
                "cutoff" => ("apart", Some(0)),
                _ => unreachable!(),
            };
            let data = cases::query(truth.clone(), edits, 31 + i as u64);
            (Record { id: format!("q{i}"), data, ..Record::default() }, k)
        })
        .unzip();
    (input, reads, bounds)
}

fn scalar_score(a: &mut Aligner, dag: &Dag, r: Read) -> Option<usize> {
    match r.bound {
        Some(k) => a.score_at_most(r.query, dag, k).unwrap(),
        None => Some(a.score(r.query, dag).unwrap()),
    }
}

fn scalar_path(a: &mut Aligner, dag: &Dag, r: Read) -> Option<Placement> {
    let p = match r.bound {
        Some(k) => a.align_at_most(r.query, dag, k).unwrap()?,
        None => a.align(r.query, dag).unwrap(),
    };
    Some(Placement { start: SOURCE, end: p.walk.last().copied().unwrap_or(SOURCE), alignment: p })
}

fn plain(p: &Placement) -> Hit {
    let a = &p.alignment;
    let runs = a
        .runs
        .iter()
        .map(|r| {
            (
                match r.op {
                    Op::Match => b'=',
                    Op::Mismatch => b'X',
                    Op::Insert => b'I',
                    Op::Delete => b'D',
                },
                r.len,
            )
        })
        .collect();
    Hit {
        score: a.score as u64,
        query: (a.query.start, a.query.end),
        start: p.start,
        end: p.end,
        walk: a.walk.clone(),
        runs,
    }
}

struct Answers {
    scores: Vec<Option<usize>>,
    paths: Vec<Option<Placement>>,
}

fn reference(input: &Input, dag: &Dag, reads: &[Read]) -> Answers {
    let mut scalar = Aligner::new(2, 5, 1).unwrap();
    let table = Reference::new(input);
    let prices = Fees { mismatch: 2, gaps: &[(5, 1)] };
    let mut scores = Vec::new();
    let mut paths = Vec::new();
    for (i, &r) in reads.iter().enumerate() {
        let score = scalar_score(&mut scalar, dag, r);
        let path = scalar_path(&mut scalar, dag, r);
        assert_eq!(score, path.as_ref().map(|p| p.alignment.score));
        let got = path.as_ref().map(plain);
        if let Some(h) = &got {
            table.replay(r.query, Mode::Global, &prices, h).unwrap();
        }
        // Independent wide rows for a noisy query, a miss and an exact
        // query where applicable. All other hits still have to replay.
        if matches!(i, 0 | 1 | 8) {
            let best = table.solve(r.query, Mode::Global, &prices);
            let pass = r.bound.is_none_or(|k| best.score <= k as u64);
            assert_eq!(got, pass.then_some(best));
        }
        scores.push(score);
        paths.push(path);
    }
    Answers { scores, paths }
}

// The slice API requests a view just before each native computation.
// Probe it separately so counter contention cannot affect the time samples.
struct Probe<'a>(Read<'a>, &'a [AtomicUsize]);

impl batch::Query for Probe<'_> {
    fn request(&self, _: Option<usize>) -> (&[u8], Option<usize>) {
        self.1[rayon::current_thread_index().unwrap()].fetch_add(1, Relaxed);
        (self.0.query, self.0.bound)
    }
}

fn verify(name: &str, dag: &Dag, reads: &[Read], expected: &Answers) {
    let mut a = batch::Aligner::new(batch::Scoring::default()).unwrap();
    let threads = rayon::current_num_threads();
    let counts: Vec<_> = (0..threads).map(|_| AtomicUsize::new(0)).collect();
    let probes: Vec<_> = reads.iter().map(|&r| Probe(r, &counts)).collect();
    let caller = std::thread::current().id();
    for op in ["score", "trace"] {
        let pulled = Cell::new(0);
        let stream = reads.iter().inspect(|_| {
            assert_eq!(caller, std::thread::current().id());
            pulled.set(pulled.get() + 1);
        });
        let (mut end, mut records, mut bytes) = (0, 0, 0);
        let mut check = |i: usize| {
            if i == end {
                let mut size = 0;
                while end < reads.len() && end - i < 1024 && size < 1 << 20 {
                    size += reads[end].query.len();
                    end += 1;
                }
                records = records.max(end - i);
                bytes = bytes.max(size);
            }
            assert_eq!(pulled.get(), end, "ahead of chunk at {i}");
        };
        if op == "score" {
            assert!(
                a.score_batch(&probes, dag)
                    .into_iter()
                    .map(Result::unwrap)
                    .eq(expected.scores.iter().copied())
            );
            let mut it = a.scores_against(stream, dag);
            for (i, want) in expected.scores.iter().enumerate() {
                assert_eq!(it.next().unwrap().unwrap(), *want);
                check(i);
            }
            assert!(it.next().is_none());
        } else {
            assert!(a.align_batch(&probes, dag).iter().map(|p| p.as_ref().unwrap()).eq(&expected.paths));
            let mut it = a.alignments_against(stream, dag);
            for (i, want) in expected.paths.iter().enumerate() {
                assert_eq!(it.next().unwrap().unwrap(), *want);
                check(i);
            }
            assert!(it.next().is_none());
        }
        let jobs: Vec<_> = counts.iter().map(|n| n.swap(0, Relaxed)).collect();
        assert_eq!(jobs.iter().sum::<usize>(), reads.len());
        if !cfg!(heap) {
            println!("probe\t{name}\t{op}\t{threads}\t{records}\t{bytes}\t{jobs:?}");
        }
    }
}

enum Worker {
    Scalar(Aligner),
    Batch(batch::Aligner),
}

impl Worker {
    fn new(arm: &str) -> Self {
        match arm {
            "scalar" => Self::Scalar(Aligner::new(2, 5, 1).unwrap()),
            _ => Self::Batch(batch::Aligner::new(batch::Scoring::default()).unwrap()),
        }
    }

    fn pass(&mut self, op: &str, dag: &Dag, reads: &[Read]) {
        match (self, op) {
            (Self::Scalar(a), "score") => {
                for &r in reads {
                    black_box(scalar_score(a, dag, r));
                }
            }
            (Self::Scalar(a), _) => {
                for &r in reads {
                    black_box(scalar_path(a, dag, r));
                }
            }
            (Self::Batch(a), "score") => {
                for s in a.scores_against(reads, dag) {
                    black_box(s.unwrap());
                }
            }
            (Self::Batch(a), _) => {
                for p in a.alignments_against(reads, dag) {
                    black_box(p.unwrap());
                }
            }
        }
    }
}

fn sample(goal: Duration, mut run: impl FnMut()) -> (usize, u128) {
    let start = Instant::now();
    let mut passes = 0;
    loop {
        for _ in 0..(passes + 1).min(64) {
            run();
            passes += 1;
        }
        let elapsed = start.elapsed();
        if elapsed >= goal {
            return (passes, elapsed.as_nanos());
        }
    }
}

struct Plan {
    single: ThreadPool,
    multi: ThreadPool,
    rounds: usize,
    goal: Duration,
    rng: Rng,
}

impl Plan {
    fn measure(&mut self, name: &str, dag: &Dag, reads: &[Read]) {
        let mut arms = vec![];
        for op in ["score", "trace"] {
            for (arm, pool) in [("scalar", &self.single), ("serial", &self.single), ("parallel", &self.multi)]
            {
                if cfg!(heap) {
                    pool.install(|| {
                        let floor = heap::live();
                        heap::reset();
                        let mut w = Worker::new(arm);
                        w.pass(op, dag, reads);
                        let first = heap::read(floor);
                        heap::reset();
                        w.pass(op, dag, reads);
                        let warm = heap::read(floor);
                        drop(w);
                        let left = heap::live() - floor;
                        println!(
                            "heap\t{name}\t{op}\t{arm}\t{}\t{}\t{}\t{}\t{}\t{}\t{left}",
                            first.peak,
                            first.live,
                            warm.peak,
                            warm.live - left,
                            warm.traffic,
                            warm.requests
                        );
                    });
                } else {
                    for phase in ["first", "reuse"] {
                        arms.push((op, arm, pool, phase));
                    }
                }
            }
        }
        if cfg!(heap) {
            return;
        }
        for round in 0..self.rounds {
            for i in (1..arms.len()).rev() {
                arms.swap(i, self.rng.below(i + 1));
            }
            for &(op, arm, pool, phase) in &arms {
                let (passes, ns) = pool.install(|| {
                    if phase == "first" {
                        sample(self.goal, || Worker::new(arm).pass(op, dag, reads))
                    } else {
                        let mut w = Worker::new(arm);
                        w.pass(op, dag, reads);
                        sample(self.goal, || w.pass(op, dag, reads))
                    }
                });
                println!("time\t{name}\t{op}\t{phase}\t{arm}\t{round}\t{passes}\t{ns}");
            }
        }
    }

    fn io(&self, name: &str, stage: &str, size: usize, mut run: impl FnMut()) {
        run();
        for round in 0..self.rounds {
            let (passes, ns) = sample(self.goal, &mut run);
            println!("io\t{name}\t{stage}\t{size}\t{round}\t{passes}\t{ns}");
        }
    }
}

// Stage output to a buffered sink. Charge serialization, not disk or
// terminal speed. Count bytes after buffering, including any header.
#[derive(Default)]
struct Sink(usize);

impl Write for Sink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0 += black_box(buf).len();
        Ok(buf.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

fn stages(plan: &Plan, name: &str, input: &Input, target: &Target, records: &[Record], expected: Answers) {
    let dag = target.dag();
    plan.io(name, "prepare", 0, || {
        black_box(Dag::new(&input.nodes, &input.edges).unwrap());
    });
    for stage in ["gfa", "snapshot"] {
        let mut bytes = vec![];
        if stage == "gfa" {
            target.write_gfa(&mut bytes).unwrap();
        } else {
            target.write_snapshot(&mut bytes).unwrap();
        }
        let decoded = Target::read(&bytes[..]).unwrap();
        assert!(decoded.dag().nodes().eq(dag.nodes()));
        assert!(decoded.dag().edges().eq(dag.edges()));
        plan.io(name, &format!("read-{stage}"), bytes.len(), || {
            black_box(Target::read(&bytes[..]).unwrap());
        });
        plan.io(name, &format!("write-{stage}"), bytes.len(), || {
            let mut out = BufWriter::new(Sink::default());
            if stage == "gfa" {
                target.write_gfa(&mut out).unwrap();
            } else {
                target.write_snapshot(&mut out).unwrap();
            }
            out.flush().unwrap();
            black_box(out.get_ref().0);
        });
    }
    for stage in ["fasta", "fastq"] {
        let mut bytes = vec![];
        let fastq = stage == "fastq";
        for r in records {
            writeln!(bytes, "{}{}", if fastq { '@' } else { '>' }, r.id).unwrap();
            bytes.extend(&r.data);
            bytes.push(b'\n');
            if fastq {
                bytes.extend(b"+\n");
                bytes.extend(std::iter::repeat_n(b'I', r.data.len()));
                bytes.push(b'\n');
            }
        }
        let path = Path::new(stage);
        std::fs::File::create_new(path).unwrap().write_all(&bytes).unwrap();
        let mut reader = Records::open(path, Format::Auto).unwrap();
        let mut r = Record::default();
        for want in records {
            assert!(reader.next(&mut r, false).unwrap());
            assert_eq!((&r.id, &r.data), (&want.id, &want.data));
        }
        assert!(!reader.next(&mut r, false).unwrap());
        drop(reader);
        plan.io(name, stage, bytes.len(), || {
            let mut reader = Records::open(path, Format::Auto).unwrap();
            let mut r = Record::default();
            while reader.next(&mut r, false).unwrap() {
                black_box(&r);
            }
        });
        std::fs::remove_file(path).unwrap();
    }
    let scores: Vec<_> = expected.scores.into_iter().map(Answer::Score).collect();
    let paths: Vec<_> = expected.paths.into_iter().map(Answer::Path).collect();
    for (stage, format, results, trace) in [
        ("score-tsv", Output::Tsv, &scores, false),
        ("score-jsonl", Output::Jsonl, &scores, false),
        ("trace-tsv", Output::Tsv, &paths, true),
        ("trace-jsonl", Output::Jsonl, &paths, true),
        ("trace-gaf", Output::Gaf, &paths, true),
    ] {
        let emit = || {
            let mut out = BufWriter::new(Sink::default());
            format.header(&mut out, trace, false).unwrap();
            for (i, (r, answer)) in records.iter().zip(results).enumerate() {
                format.row(&mut out, batch::Mode::Global, target, i as u64, r, answer).unwrap();
            }
            out.flush().unwrap();
            out.get_ref().0
        };
        plan.io(name, stage, emit(), || {
            black_box(emit());
        });
    }
}

fn pool(n: usize) -> ThreadPool {
    let pool = ThreadPoolBuilder::new().num_threads(n).build().unwrap();
    pool.broadcast(|_| ());
    pool
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut plan = Plan {
        single: pool(1),
        multi: pool(args[1].parse().unwrap()),
        rounds: args[2].parse().unwrap(),
        goal: Duration::from_nanos(args[3].parse().unwrap()),
        rng: Rng::new(args[4].parse().unwrap(), "order"),
    };
    for (name, n, count) in [
        ("tiny", 8, 2),
        ("few", 32, 4),
        ("skew", 768, 32),
        ("short", 32, 4096),
        ("noisy", 1024, 64),
        ("uneven", 768, 256),
        ("cutoff", 1536, 1024),
    ] {
        let (input, records, bounds) = workload(name, n, count);
        let target = Target::from(Dag::new(&input.nodes, &input.edges).unwrap());
        let dag = target.dag();
        let reads: Vec<_> =
            records.iter().zip(bounds).map(|(r, k)| Request::new(r.data.as_slice(), k)).collect();
        let expected = reference(&input, dag, &reads);
        for pool in [&plan.single, &plan.multi] {
            pool.install(|| verify(name, dag, &reads, &expected));
        }
        if !cfg!(heap) {
            let mut sizes: Vec<_> = reads.iter().map(|r| r.query.len()).collect();
            sizes.sort_unstable();
            println!(
                "case\t{name}\t{count}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                sizes.iter().sum::<usize>(),
                sizes[0],
                sizes[count / 2],
                sizes[count - 1],
                input.nodes.len(),
                input.edges.len(),
                expected.scores.iter().filter(|s| s.is_none()).count()
            );
        }
        plan.measure(name, dag, &reads);
        if !cfg!(heap) {
            stages(&plan, name, &input, &target, &records, expected);
        }
    }
}
