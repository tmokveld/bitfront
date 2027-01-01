//! One fixed target per panel. Compare the same both-strand operations
//! before adding evidence, then measure checked and integrated counting.
#![allow(unexpected_cfgs, dead_code)]

mod cases;
mod heap;
mod strand_cases;

use bitfront::graph::{
    Dag, SINK, SOURCE, StrandOutcome,
    StrandPolicy::{Both, Forward, Reverse},
    WalkResult,
    batch::{Aligner, Request, Scoring},
    io::Target,
    support::{
        Filter::{self, *},
        Support,
    },
};
use cases::Rng;
use rayon::ThreadPoolBuilder;
use std::{
    hint::black_box,
    time::{Duration, Instant},
};
use strand_cases::Read;

const CASES: &[(&str, usize, usize)] = &[
    ("tiny", 8, 2),
    ("short", 32, 1024),
    ("long-exact", 4096, 32),
    ("bubble-64", 64, 64),
    ("bubble-256", 256, 16),
    ("bubble-1024", 1024, 4),
    ("merges", 256, 12),
    ("repeat", 192, 32),
    ("ties", 128, 32),
    ("palindrome", 64, 256),
    ("misses", 256, 256),
    ("divergent", 384, 8),
    ("infix", 128, 32),
    ("two-piece", 128, 32),
    ("local", 96, 32),
];

fn workload(name: &str, n: usize, count: usize) -> (Target, Scoring, Vec<Request<Vec<u8>>>) {
    if name.starts_with("bubble-") {
        // Same single SNP and one substitution, on different graph sizes.
        return strand_cases::workload("few", n, count);
    }
    if !matches!(name, "ties" | "merges") {
        return strand_cases::workload(name, n, count);
    }
    // Repeated splits and merges, with either identical labels or an
    // actual substitution. There are 2^(n/2) complete paths in each.
    let (_, text) = cases::graph("chain", n, 42);
    let (mut nodes, mut edges) = (vec![], vec![]);
    let mut prev = vec![SOURCE];
    for (i, &b) in text.iter().enumerate() {
        let mut next = vec![];
        for j in 0..if i % 2 == 0 { 2 } else { 1 } {
            let id = if j == 0 { i + 1 } else { SINK - i - 1 };
            let label = if j == 0 || name == "ties" {
                b
            } else if b == b'A' {
                b'C'
            } else {
                b'A'
            };
            nodes.push((id, label));
            edges.extend(prev.iter().map(|&p| (p, id)));
            next.push(id);
        }
        prev = next;
    }
    edges.extend(prev.iter().map(|&p| (p, SINK)));
    let reads = (0..count)
        .map(|i| {
            let mut q = text.clone();
            if i % 2 == 1 {
                strand_cases::reverse(&text, &mut q);
            }
            Request::new(q, None)
        })
        .collect();
    (
        Target::from(Dag::new(&nodes, &edges).unwrap()),
        Scoring::default(),
        reads,
    )
}

const FILTERS: [(&str, Filter); 4] = [
    ("canonical", Canonical),
    ("strand", ExcludeStrandTies),
    ("walk", ExcludeWalkTies),
    ("either", ExcludeTies),
];

struct Panel<'a> {
    target: &'a Target,
    reads: &'a [Read<'a>],
    scoring: Scoring,
    results: Vec<WalkResult>,
    counted: Support<&'a Dag>,
}

impl<'a> Panel<'a> {
    fn new(target: &'a Target, reads: &'a [Read], scoring: Scoring) -> Self {
        let d = target.dag();
        let mut a = Aligner::new(scoring).unwrap();
        let mut counted = Support::new(d, Both, Canonical).unwrap();
        let mut results = vec![];
        for &q in reads {
            let mut score = |p| {
                a.strands(p)
                    .score(q, d)
                    .unwrap()
                    .map_or(StrandOutcome::Miss, |h| StrandOutcome::Score(h.score))
            };
            let (f, r) = (score(Forward), score(Reverse));
            let primary = a.strands(Both).align(q, d).unwrap();
            let pair = a
                .strands(Both)
                .evidence()
                .alternatives()
                .align(q, d)
                .unwrap();
            let evidence = pair.strands().unwrap();
            assert_eq!((evidence.forward(), evidence.reverse()), (f, r));
            assert_eq!(pair.winner(), primary.as_ref());
            if let Some(h) = pair.winner() {
                target.replay_stranded(q.query, h).unwrap();
            }
            if let Some(alt) = pair.alternative() {
                let hit = pair.winner().unwrap();
                target.replay_stranded(q.query, alt).unwrap();
                assert_ne!(hit.oriented.alignment.walk, alt.oriented.alignment.walk);
                assert_eq!(
                    pair.walks().margin(),
                    Some(hit.score().abs_diff(alt.score()))
                );
            }
            counted.observe(q.query, primary.as_ref(), None).unwrap();
            results.push(pair);
        }
        Self {
            target,
            reads,
            scoring,
            results,
            counted,
        }
    }

    fn verify(&self) {
        let mut a = Aligner::new(self.scoring).unwrap();
        let d = self.target.dag();
        // Compare each timed stream before opening the clock.
        let scores = a.strands(Both).scores_against(self.reads, d);
        assert!(
            scores
                .map(Result::unwrap)
                .eq(self.results.iter().map(|r| r.walks().winner()))
        );
        let hits = a.strands(Both).alignments_against(self.reads, d);
        let mut hits = hits.map(Result::unwrap);
        for pair in &self.results {
            assert_eq!(hits.next().unwrap().as_ref(), pair.winner());
        }
        assert!(hits.next().is_none());
        drop(hits);
        let mut scores = a.strands(Both).evidence().scores_against(self.reads, d);
        for pair in &self.results {
            let s = scores.next().unwrap().unwrap();
            assert_eq!(s.winner().copied(), pair.walks().winner());
            assert_eq!(Some(s.evidence()), pair.strands());
        }
        assert!(scores.next().is_none());
        drop(scores);
        let mut hits = a.strands(Both).evidence().alignments_against(self.reads, d);
        for pair in &self.results {
            let h = hits.next().unwrap().unwrap();
            assert_eq!(h.winner(), pair.winner());
            assert_eq!(Some(h.evidence()), pair.strands());
        }
        assert!(hits.next().is_none());
        drop(hits);
        let mut paths = a
            .strands(Both)
            .alternatives()
            .alignments_against(self.reads, d);
        for pair in &self.results {
            let got = paths.next().unwrap().unwrap();
            assert_eq!(got.winner(), pair.winner());
            assert_eq!(got.alternative(), pair.alternative());
            assert_eq!(got.walks(), pair.walks());
            assert_eq!(got.strands(), None);
        }
        assert!(paths.next().is_none());
        drop(paths);
        let mut combined = a
            .strands(Both)
            .evidence()
            .alternatives()
            .alignments_against(self.reads, d);
        for pair in &self.results {
            assert_eq!(&combined.next().unwrap().unwrap(), pair);
        }
        assert!(combined.next().is_none());
        drop(combined);
        for (_, filter) in FILTERS {
            let mut observed = Support::new(d, Both, filter).unwrap();
            let mut direct = Support::new(d, Both, filter).unwrap();
            self.observe(&mut observed);
            direct.align_stream(&mut a, self.reads).unwrap();
            assert_eq!(observed.totals(), direct.totals());
            assert!(observed.vertices().eq(direct.vertices()));
            assert!(observed.edges().eq(direct.edges()));
            if filter == Canonical {
                direct.clear();
                direct.merge(&self.counted).unwrap();
                assert_eq!(observed.totals(), direct.totals());
                assert!(observed.vertices().eq(direct.vertices()));
                assert!(observed.edges().eq(direct.edges()));
            }
        }
    }

    fn observe(&self, table: &mut Support<&Dag>) {
        let filter = table.filter();
        for (q, pair) in self.reads.iter().zip(&self.results) {
            if filter.needs_walks() {
                table.observe_walks(q.query, pair).unwrap();
            } else {
                let evidence = if filter.needs_strands() {
                    pair.strands()
                } else {
                    None
                };
                table.observe(q.query, pair.winner(), evidence).unwrap();
            }
        }
    }
}

#[derive(Clone, Copy)]
struct Trial {
    op: &'static str,
    arm: &'static str,
    first: bool,
    filter: Option<Filter>,
}

fn trials(threads: usize) -> Vec<Trial> {
    let mut list = vec![];
    for op in ["score", "trace"] {
        for arm in ["both", "strands", "walks", "combined"] {
            if op == "score" && matches!(arm, "walks" | "combined") {
                continue;
            }
            for first in [false, true] {
                list.push(Trial {
                    op,
                    arm,
                    first,
                    filter: None,
                });
            }
        }
    }
    for (arm, filter) in FILTERS {
        list.push(Trial {
            op: "support",
            arm,
            first: false,
            filter: Some(filter),
        });
        if threads == 1 {
            list.push(Trial {
                op: "observe",
                arm,
                first: false,
                filter: Some(filter),
            });
        }
    }
    if threads == 1 {
        for arm in ["build", "merge", "export"] {
            let filter = (arm == "merge").then_some(Canonical);
            list.push(Trial {
                op: "table",
                arm,
                first: false,
                filter,
            });
        }
    }
    list
}

struct Worker<'a> {
    a: Aligner,
    table: Option<Support<&'a Dag>>,
}

impl<'a> Worker<'a> {
    fn new(p: &Panel<'a>, t: Trial) -> Self {
        Self {
            a: Aligner::new(p.scoring).unwrap(),
            table: t
                .filter
                .map(|f| Support::new(p.target.dag(), Both, f).unwrap()),
        }
    }

    fn pass(&mut self, p: &Panel, t: Trial) -> Duration {
        let d = p.target.dag();
        let reads = black_box(p.reads);
        let a = &mut self.a;
        if let Some(table) = &mut self.table {
            table.clear();
        }
        let start = Instant::now();
        macro_rules! consume {
            ($iter:expr) => {{
                let mut it = $iter;
                if t.first {
                    let head = it.next().unwrap().unwrap();
                    let dt = start.elapsed();
                    black_box(head);
                    return dt; // Cancel after the first delivery, outside its latency.
                }
                for row in it {
                    black_box(row.unwrap());
                }
            }};
        }
        match (t.op, t.arm) {
            ("score", "both") => consume!(a.strands(Both).scores_against(reads, d)),
            ("score", "strands") => consume!(a.strands(Both).evidence().scores_against(reads, d)),
            ("trace", "both") => consume!(a.strands(Both).alignments_against(reads, d)),
            ("trace", "strands") => {
                consume!(a.strands(Both).evidence().alignments_against(reads, d))
            }
            ("trace", "walks") => {
                consume!(a.strands(Both).alternatives().alignments_against(reads, d))
            }
            ("trace", "combined") => {
                consume!(
                    a.strands(Both)
                        .evidence()
                        .alternatives()
                        .alignments_against(reads, d)
                )
            }
            ("observe", _) => p.observe(self.table.as_mut().unwrap()),
            ("support", _) => self.table.as_mut().unwrap().align_stream(a, reads).unwrap(),
            ("table", "build") => {
                black_box(Support::new(d, Both, Canonical).unwrap());
            }
            ("table", "merge") => self
                .table
                .as_mut()
                .unwrap()
                .merge(black_box(&p.counted))
                .unwrap(),
            ("table", "export") => {
                black_box(p.counted.totals());
                for v in p.counted.vertices() {
                    black_box(v);
                }
                for e in p.counted.edges() {
                    black_box(e);
                }
            }
            _ => unreachable!(),
        }
        black_box(&self.table);
        start.elapsed()
    }
}

fn measure(p: &Panel, name: &str, n: usize, rounds: usize, goal: Duration, rng: &mut Rng) {
    let mut trials = trials(n);
    if cfg!(heap) {
        for t in trials.into_iter().filter(|t| !t.first) {
            let floor = heap::live();
            heap::reset();
            let mut w = Worker::new(p, t);
            w.pass(p, t);
            let cold = heap::read(floor);
            heap::reset();
            w.pass(p, t);
            let warm = heap::read(floor);
            drop(w);
            let left = heap::live() - floor;
            println!(
                "heap\t{name}\t{}\t{}\t{n}\t{}\t{}\t{}\t{}\t{}\t{}\t{left}",
                t.op,
                t.arm,
                cold.peak,
                cold.live,
                warm.peak,
                warm.live - left,
                warm.traffic,
                warm.requests
            );
        }
        return;
    }
    for round in 0..rounds {
        for i in (1..trials.len()).rev() {
            trials.swap(i, rng.below(i + 1));
        }
        for &t in &trials {
            let mut w = Worker::new(p, t);
            w.pass(p, t);
            let mut ns = Duration::ZERO;
            let mut passes = 0u64;
            while ns < goal {
                ns += w.pass(p, t);
                passes += 1;
            }
            let phase = if t.first { "first" } else { "all" };
            println!(
                "time\t{name}\t{}\t{}\t{n}\t{phase}\t{round}\t{passes}\t{}",
                t.op,
                t.arm,
                ns.as_nanos()
            );
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let threads = args[1].parse().unwrap();
    let rounds = args[2].parse().unwrap();
    let goal = Duration::from_nanos(args[3].parse().unwrap());
    let mut rng = Rng::new(args[4].parse().unwrap(), "evidence-order");
    #[cfg(heap)]
    let counts = [threads];
    #[cfg(not(heap))]
    let counts = [1, threads];
    let pools = counts.map(|n| {
        let pool = ThreadPoolBuilder::new().num_threads(n).build().unwrap();
        pool.broadcast(|_| ());
        (n, pool)
    });
    for &(name, n, count) in CASES {
        let (target, scoring, data) = workload(name, n, count);
        let reads: Vec<_> = data
            .iter()
            .map(|r| Request::new(&r.query[..], r.bound))
            .collect();
        let p = Panel::new(&target, &reads, scoring);
        if !cfg!(heap) {
            let bytes: usize = reads.iter().map(|r| r.query.len()).sum();
            let strands = p
                .results
                .iter()
                .filter(|x| x.strands().unwrap().tied() == Some(true))
                .count();
            let alternatives = p
                .results
                .iter()
                .filter(|x| x.alternative().is_some())
                .count();
            let ties = p
                .results
                .iter()
                .filter(|x| x.walks().tied() == Some(true))
                .count();
            if name == "ties" {
                assert_eq!(ties, count);
            }
            if name == "palindrome" {
                assert_eq!(strands, count);
            }
            println!(
                "case\t{name}\t{count}\t{bytes}\t{}\t{}\t{}\t{strands}\t{alternatives}\t{ties}",
                p.counted.vertices().len(),
                p.counted.edges().len(),
                p.counted.totals().misses
            );
        }
        for (n, pool) in &pools {
            pool.install(|| {
                p.verify();
                measure(&p, name, *n, rounds, goal, &mut rng);
            });
        }
    }
}
