//! One fixed DAG per workload. graph.py builds this separately for timing
//! and allocation accounting. Reads, graphs and GAF inputs are prepared once.
#![allow(unexpected_cfgs, dead_code)]

mod cases;
mod heap;
mod strand_cases;

use bitfront::graph::{
    self, Dag, Placement, Strand, StrandPlacement, StrandPolicy, StrandScore,
    batch::{Aligner, Mode, Request, Scoring},
    io::Target,
};
use cases::Rng;
use rayon::{ThreadPool, ThreadPoolBuilder};
use std::{
    hint::black_box,
    time::{Duration, Instant},
};
use strand_cases::{PANEL, Read, Scalar, reverse, workload};

struct Reference {
    scalar: Scalar,
    local: bool,
    rc: Vec<u8>,
}

impl Reference {
    fn new(s: Scoring) -> Self {
        Self { scalar: Scalar::new(s), local: matches!(s.mode, Mode::Local { .. }), rc: vec![] }
    }

    fn choose(&self, f: Option<usize>, r: Option<usize>) -> Option<StrandScore> {
        let rev = match (f, r) {
            (None, _) => true,
            (_, None) => false,
            (Some(x), Some(y)) => {
                if self.local {
                    y > x
                } else {
                    y < x
                }
            }
        };
        if rev {
            r.map(|score| StrandScore { score, strand: Strand::Reverse })
        } else {
            f.map(|score| StrandScore { score, strand: Strand::Forward })
        }
    }

    fn score(&mut self, d: &Dag, q: Read) -> Option<StrandScore> {
        reverse(q.query, &mut self.rc);
        let f = self.scalar.score(d, q, false);
        let r = self.scalar.score(d, Request::new(&self.rc, q.bound), true);
        self.choose(f, r)
    }

    fn trace(&mut self, d: &Dag, q: Read, score_first: bool) -> Option<StrandPlacement> {
        let (strand, oriented) = if score_first {
            let winner = self.score(d, q)?;
            let rev = winner.strand == Strand::Reverse;
            let read = if rev { Request::new(&self.rc[..], q.bound) } else { q };
            (winner.strand, self.scalar.trace(d, read, rev).unwrap())
        } else {
            reverse(q.query, &mut self.rc);
            let f = self.scalar.trace(d, q, false);
            let r = self.scalar.trace(d, Request::new(&self.rc, q.bound), true);
            let score = |h: &Placement| h.alignment.score;
            let winner = self.choose(f.as_ref().map(score), r.as_ref().map(score))?;
            (winner.strand, if winner.strand == Strand::Forward { f? } else { r? })
        };
        let span = &oriented.alignment.query;
        let query = match strand {
            Strand::Forward => span.clone(),
            Strand::Reverse => q.query.len() - span.end..q.query.len() - span.start,
        };
        Some(StrandPlacement { strand, query, oriented })
    }
}

struct Panel<'a> {
    target: &'a Target,
    reads: &'a [Read<'a>],
    scoring: Scoring,
    forward: Vec<Option<Placement>>,
    hits: Vec<Option<StrandPlacement>>,
}

fn check<'a>(target: &'a Target, reads: &'a [Read], s: Scoring) -> Panel<'a> {
    let mut a = Aligner::new(s).unwrap();
    let d = target.dag();
    let mut reference = Reference::new(s);
    let mut hits = Vec::new();
    let mut forward = Vec::new();
    let mut both = a.strands(StrandPolicy::Both);
    for &q in reads {
        let score = reference.score(d, q);
        let h = reference.trace(d, q, false);
        assert_eq!(h, reference.trace(d, q, true));
        assert_eq!(score, h.as_ref().map(|p| StrandScore { strand: p.strand, score: p.score() }));
        assert_eq!(score, both.score(q, d).unwrap());
        assert_eq!(h, both.align(q, d).unwrap());
        if let Some(p) = &h {
            target.replay_stranded(q.query, p).unwrap();
        }
        hits.push(h);
        forward.push(reference.scalar.trace(d, q, false));
    }
    Panel { target, reads, scoring: s, forward, hits }
}

impl Panel<'_> {
    fn check_streams(&self) {
        let d = self.target.dag();
        let mut a = Aligner::new(self.scoring).unwrap();
        let mut reference = Reference::new(self.scoring);
        let forward = self.forward.iter().map(|h| h.as_ref().map(|p| p.alignment.score));
        assert!(a.scores_against(self.reads, d).map(Result::unwrap).eq(forward));
        {
            let mut paths = a.alignments_against(self.reads, d);
            for want in &self.forward {
                assert_eq!(paths.next().unwrap().unwrap().as_ref(), want.as_ref());
            }
            assert!(paths.next().is_none());
        }
        for policy in [StrandPolicy::Forward, StrandPolicy::Reverse, StrandPolicy::Both] {
            let mut scores = a
                .strands(policy)
                .scores_against(self.reads, d)
                .map(Result::unwrap)
                .collect::<Vec<_>>()
                .into_iter();
            let mut paths = a.strands(policy).alignments_against(self.reads, d);
            for (i, &read) in self.reads.iter().enumerate() {
                let got = paths.next().unwrap().unwrap();
                let score = scores.next().unwrap();
                assert_eq!(score, got.as_ref().map(|p| StrandScore { score: p.score(), strand: p.strand }));
                let reverse_hit;
                let (sign, expected) = match policy {
                    StrandPolicy::Both => {
                        assert_eq!(got, self.hits[i]);
                        continue;
                    }
                    StrandPolicy::Forward => (Strand::Forward, self.forward[i].as_ref()),
                    StrandPolicy::Reverse => {
                        reverse(read.query, &mut reference.rc);
                        let r = Request::new(&reference.rc[..], read.bound);
                        reverse_hit = reference.scalar.trace(d, r, true);
                        (Strand::Reverse, reverse_hit.as_ref())
                    }
                };
                assert_eq!(got.as_ref().map(|h| (h.strand, &h.oriented)), expected.map(|h| (sign, h)));
                if let Some(h) = got {
                    self.target.replay_stranded(read.query, &h).unwrap();
                }
            }
            assert!(paths.next().is_none() && scores.next().is_none());
        }
    }
}

struct Worker {
    reference: Reference,
    a: Aligner,
    out: Vec<u8>,
}

impl Worker {
    fn new(s: Scoring) -> Self {
        Self { reference: Reference::new(s), a: Aligner::new(s).unwrap(), out: Vec::new() }
    }

    fn pass(&mut self, p: &Panel, op: &str, arm: &str, first: bool) -> Duration {
        let d = p.target.dag();
        let reads = black_box(p.reads);
        let a = &mut self.a;
        let r = &mut self.reference;
        let start = Instant::now();
        macro_rules! consume {
            ($iter:expr) => {{
                let mut it = $iter;
                if first {
                    let head = it.next().unwrap().unwrap();
                    let latency = start.elapsed();
                    black_box(head);
                    return latency; // Drop and cancellation happen after the clock.
                }
                for item in it {
                    black_box(item.unwrap());
                }
            }};
        }
        let policy = match arm {
            "forward" => StrandPolicy::Forward,
            "reverse" => StrandPolicy::Reverse,
            _ => StrandPolicy::Both,
        };
        match (op, arm) {
            ("score", "ordinary") => {
                for &q in reads {
                    black_box(r.scalar.score(d, q, false));
                }
            }
            ("trace", "ordinary") => {
                for &q in reads {
                    black_box(r.scalar.trace(d, q, false));
                }
            }
            ("score", "dual") => {
                for &q in reads {
                    black_box(r.score(d, q));
                }
            }
            ("trace", "dual" | "score-first") => {
                for &q in reads {
                    black_box(r.trace(d, q, arm == "score-first"));
                }
            }
            ("score", "scalar") => {
                let mut both = a.strands(policy);
                for &q in reads {
                    black_box(both.score(q, d).unwrap());
                }
            }
            ("trace", "scalar") => {
                let mut both = a.strands(policy);
                for &q in reads {
                    black_box(both.align(q, d).unwrap());
                }
            }
            ("score", "legacy") => consume!(a.scores_against(reads, d)),
            ("trace", "legacy") => consume!(a.alignments_against(reads, d)),
            ("score", _) => consume!(a.strands(policy).scores_against(reads, d)),
            ("trace", _) => consume!(a.strands(policy).alignments_against(reads, d)),
            ("gaf", _) => {
                self.out.clear();
                for (i, q) in reads.iter().enumerate() {
                    if arm == "legacy" {
                        p.target.write_gaf(&mut self.out, "query", q.query, p.forward[i].as_ref()).unwrap();
                    } else {
                        p.target
                            .write_stranded_gaf(&mut self.out, "query", q.query, p.hits[i].as_ref())
                            .unwrap();
                    }
                }
                black_box(&self.out);
            }
            _ => unreachable!(),
        }
        start.elapsed()
    }
}

type Trial = (&'static str, &'static str, bool);

fn measure(
    p: &Panel,
    name: &str,
    threads: usize,
    trials: &mut [Trial],
    rng: &mut Rng,
    rounds: usize,
    goal: Duration,
) {
    if cfg!(heap) {
        for &(op, arm, first) in trials.iter() {
            if first {
                continue;
            }
            let floor = heap::live();
            heap::reset();
            let mut w = Worker::new(p.scoring);
            w.pass(p, op, arm, false);
            let cold = heap::read(floor);
            heap::reset();
            w.pass(p, op, arm, false);
            let warm = heap::read(floor);
            drop(w);
            let left = heap::live() - floor;
            println!(
                "heap\t{name}\t{op}\t{arm}\t{threads}\t{}\t{}\t{}\t{}\t{}\t{}\t{left}",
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
    for &(op, arm, _) in trials.iter() {
        if op == "gaf" {
            let mut w = Worker::new(p.scoring);
            w.pass(p, op, arm, false);
            let rows = w.out.iter().filter(|&&b| b == b'\n').count();
            println!("gaf\t{name}\t{arm}\t{rows}\t{}", w.out.len());
        }
    }
    for round in 0..rounds {
        for i in (1..trials.len()).rev() {
            trials.swap(i, rng.below(i + 1));
        }
        for &(op, arm, first) in trials.iter() {
            let mut w = Worker::new(p.scoring);
            w.pass(p, op, arm, first);
            let mut ns = Duration::ZERO;
            let mut passes = 0u64;
            while ns < goal {
                ns += w.pass(p, op, arm, first);
                passes += 1;
            }
            let phase = if first { "first" } else { "all" };
            println!("time\t{name}\t{op}\t{arm}\t{threads}\t{phase}\t{round}\t{passes}\t{}", ns.as_nanos());
        }
    }
}

// An empty graph and a zero cutoff isolate the cost of preparing a single
// reverse read. Show live bytes after a spill and after returning to a short read.
fn buffers() {
    let d = Dag::new(&[], &[(graph::SOURCE, graph::SINK)]).unwrap();
    let mut a = Aligner::new(Scoring { bound: Some(0), ..Scoring::default() }).unwrap();
    let q = vec![b'A'; 1 << 20];
    // Warm the ordinary score scratch and keep printing outside the probe.
    assert_eq!(a.strands(StrandPolicy::Forward).score(&q[..32], &d), Ok(None));
    let base = heap::live();
    let uses = [32, 1024, 65536, 65537, q.len(), 32].map(|n| {
        heap::reset();
        assert_eq!(a.strands(StrandPolicy::Reverse).score(&q[..n], &d), Ok(None));
        (n, heap::read(base))
    });
    for (n, usage) in uses {
        println!("buffer\t{n}\t{}\t{}\t{}", usage.peak, usage.live, usage.traffic);
    }
}

fn pool(n: usize) -> ThreadPool {
    let p = ThreadPoolBuilder::new().num_threads(n).build().unwrap();
    p.broadcast(|_| ());
    p
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let threads = args[1].parse().unwrap();
    let rounds = args[2].parse().unwrap();
    let goal = Duration::from_nanos(args[3].parse().unwrap());
    let mut rng = Rng::new(args[4].parse().unwrap(), "strand-order");
    if cfg!(heap) && threads == 1 {
        // The allocator sees the entire process. Even after a broadcast,
        // a worker can still allocate while the scalar probe is running.
        buffers();
    }
    #[cfg(heap)]
    let pools = [(threads, pool(threads))];
    #[cfg(not(heap))]
    let pools = [(1, pool(1)), (threads, pool(threads))];
    for &(name, n, count) in PANEL {
        let (target, scoring, data) = workload(name, n, count);
        let reads: Vec<_> = data.iter().map(|r| Request::new(&r.query[..], r.bound)).collect();
        let p = check(&target, &reads, scoring);
        if !cfg!(heap) {
            let rev = p.hits.iter().flatten().filter(|p| p.strand == Strand::Reverse).count();
            let miss = p.hits.iter().filter(|p| p.is_none()).count();
            let bytes: usize = reads.iter().map(|q| q.query.len()).sum();
            println!("case\t{name}\t{count}\t{bytes}\t{rev}\t{miss}");
        }
        for &(n, ref pool) in &pools {
            let mut trials = vec![];
            for op in ["score", "trace"] {
                if n == 1 {
                    for arm in ["ordinary", "dual", "scalar"] {
                        trials.push((op, arm, false));
                    }
                    if op == "trace" {
                        trials.push((op, "score-first", false));
                    }
                }
                for arm in ["legacy", "forward", "reverse", "both"] {
                    trials.push((op, arm, false));
                    if arm == "legacy" || arm == "both" {
                        trials.push((op, arm, true));
                    }
                }
            }
            if n == 1 && matches!(name, "short" | "near" | "long" | "long-exact" | "asymmetric" | "local") {
                trials.extend([("gaf", "legacy", false), ("gaf", "both", false)]);
            }
            pool.install(|| {
                p.check_streams();
                measure(&p, name, n, &mut trials, &mut rng, rounds, goal);
            });
        }
    }
}
