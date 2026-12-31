//! One revision's worker for graph.py. It reads a command per line,
//! derives the whole case from its ID and prints one tab-separated reply.
//! It uses only the public API, so the same source builds against the
//! released v0.7.0. See README.md for the ID fields.
#![allow(unexpected_cfgs, dead_code)]

mod cases;
mod heap;
mod model;
mod oracle;

use bitfront::affine::Gap;
use bitfront::graph::{Aligner, Alignment, Dag, Placement, SOURCE, TwoPieceAligner};
use bitfront::{Op, poa::Graph};
use cases::Input;
use model::{Model, View};
use oracle::{Fees, Hit, Mode, Reference};
use std::fmt::Write as _;
use std::hint::black_box;
use std::io::{BufRead, Write as _};
use std::time::{Duration, Instant};

fn digest(text: &str) -> u64 {
    text.bytes().fold(0xcbf2_9ce4_8422_2325, |h, b| (h ^ u64::from(b)).wrapping_mul(0x100_0000_01b3))
}

struct Case {
    op: String,
    kind: String,
    phase: String,
    shape: String,
    n: usize,
    edits: String,
    seed: u64,
    fees: String,
    limit: String,
}

impl Case {
    fn parse(id: &str) -> Self {
        let f: Vec<_> = id.split('.').collect();
        assert_eq!(f.len(), 9, "expected nine fields in {id}");
        let s = |i: usize| f[i].to_string();
        Self {
            op: s(0), kind: s(1), phase: s(2), shape: s(3), n: f[4].parse().unwrap(), edits: s(5),
            seed: f[6][1..].parse().unwrap(), fees: s(7), limit: s(8),
        }
    }

    fn trace(&self) -> bool { self.kind == "trace" }

    fn mode(&self) -> Mode {
        match &*self.op {
            "prefix" | "prefix2" => Mode::Prefix,
            "infix" | "infix2" => Mode::Infix,
            "local" | "local2" => Mode::Local(match self.fees.as_str() {
                "wide" => 80_000, "high" | "coprime" => 700, "cross" => 4, _ => 2,
            }),
            "overlap" | "overlap2" => {
                let k = self.n / 5;
                let free = if self.edits.starts_with("left") { [k, 0, 0, k] }
                    else if self.edits.starts_with("right") { [0, k, k, 0] }
                    else { [k, k, k, k] };
                Mode::Overlap(free)
            }
            _ => Mode::Global,
        }
    }

    fn fees(&self) -> (u64, Vec<(u64, u64)>) {
        let two = self.op == "two" || self.op.ends_with('2');
        let (x, gaps): (_, &[_]) = match (&*self.fees, two) {
            ("usual", false) if self.op == "local" => (1, &[(0, 2)]),
            ("coprime", false) => (301, &[(300, 150)]),
            ("coprime", true) => (301, &[(300, 150), (900, 70)]),
            ("high", false) => (300, &[(300, 150)]),
            ("high", true) => (300, &[(300, 150), (900, 70)]),
            ("usual", false) => (2, &[(5, 1)]),
            ("unit", false) => (1, &[(0, 1)]),
            ("steep", false) => (4, &[(6, 2)]),
            ("tie", false) => (2, &[(0, 1)]),
            ("word", false) => (40, &[(60, 9)]),
            ("wide", false) => (70_000, &[(90_000, 30_000)]),
            ("usual", true) => (4, &[(4, 2), (24, 1)]),
            ("cross", true) => (6, &[(0, 3), (4, 1)]),
            ("tie", true) => (2, &[(5, 1), (5, 1)]),
            ("word", true) => (40, &[(60, 9), (90, 2)]),
            ("wide", true) => (70_000, &[(90_000, 30_000), (400_000, 9_000)]),
            _ => panic!("unknown fees {}", self.fees),
        };
        (x, gaps.to_vec())
    }

    // Resolve a limit written relative to the optimum.
    fn cutoff(&self, best: u64) -> usize {
        let best = best as usize;
        match &*self.limit {
            "max" if self.mode().reward() != 0 => 0,
            "max" => usize::MAX,
            "below" => best.saturating_sub(1),
            "at" => best,
            "above" => best + 1,
            "half" => best / 2,
            k => k.strip_prefix('k').and_then(|k| k.parse().ok()).expect("unknown limit"),
        }
    }

    fn reads(&self) -> Vec<Vec<u8>> {
        if let Some(name) = self.shape.strip_prefix("file:") {
            let path = std::env::var("GRAPH_READS").expect("GRAPH_READS names the read file");
            let text = std::fs::read(path).unwrap();
            let line = text.split(|&b| b == b'\n').find(|l| l.split(|&b| b == b'\t').next() == Some(name.as_bytes()));
            return line.expect("stream not found").split(|&b| b == b'\t').skip(1).map(<[u8]>::to_vec).collect();
        }
        // The limit field holds the number of additions, as in x8.
        let copies = if self.op == "poa" { self.limit[1..].parse().unwrap() } else { 5 };
        let shape = self.shape.strip_prefix("pile:").unwrap_or(&self.shape);
        cases::reads(shape, self.n, &self.edits, copies, self.seed)
    }

    fn problem(&self) -> (Input, Vec<u8>) {
        if self.shape.starts_with("pile:") || self.shape.starts_with("file:") {
            // Align the last read to the progressive graph of the others.
            let mut reads = self.reads();
            let query = reads.pop().unwrap();
            let g = Graph::from_reads(&reads, &mut self.one()).unwrap();
            return (Input { nodes: g.dag().nodes().collect(), edges: g.dag().edges().collect() }, query);
        }
        let (input, truth) = cases::graph(&self.shape, self.n, self.seed);
        (input, cases::query(truth, &self.edits, self.seed))
    }

    fn one(&self) -> Aligner {
        let (x, g) = self.fees();
        Aligner::new(x as usize, g[0].0 as usize, g[0].1 as usize).unwrap()
    }

    fn engine(&self) -> Engine {
        let (x, g) = self.fees();
        let gap = |i: usize| Gap { open: g[i].0 as usize, extend: g[i].1 as usize };
        #[cfg(graph_modes)]
        if let Mode::Local(r) = self.mode() {
            use bitfront::graph::LocalAligner;
            let a = if g.len() == 2 { LocalAligner::two_piece(r as usize, x as usize, gap(0), gap(1)) }
                else { LocalAligner::new(r as usize, x as usize, gap(0).open, gap(0).extend) };
            return Engine::Local(a.unwrap());
        }
        if g.len() == 2 {
            Engine::Two(TwoPieceAligner::new(x as usize, gap(0), gap(1)).unwrap(), self.mode())
        } else { Engine::One(self.one(), self.mode()) }
    }

    // Prices of the largest cases follow from the construction. A chain
    // of random bytes against itself, itself with one other byte, or a
    // disjoint alphabet of the same length has one optimum.
    fn known(&self, q: &[u8], input: &Input) -> Option<Hit> {
        if q.len() as u64 * (input.nodes.len() as u64) < 600_000_000 { return None; }
        assert!(self.shape == "chain" && self.op == "global" && self.fees == "usual", "no known answer");
        let n = q.len();
        let runs = match &*self.edits {
            "exact" => vec![(oracle::MATCH, n)],
            "one" => { let i = 2 * n / 3; vec![(oracle::MATCH, i), (oracle::MISMATCH, 1), (oracle::MATCH, n - i - 1)] }
            "apart" => vec![(oracle::MISMATCH, n)],
            _ => panic!("no known answer"),
        };
        let score = runs.iter().filter(|r| r.0 == oracle::MISMATCH).map(|r| 2 * r.1 as u64).sum();
        // Follow the only path in the original edge list.
        let next: std::collections::HashMap<_, _> = input.edges.iter().copied().collect();
        let mut walk = vec![];
        let mut v = next[&SOURCE];
        while v != bitfront::graph::SINK { walk.push(v); v = next[&v]; }
        Some(Hit { score, query: (0, n), start: SOURCE, end: *walk.last().unwrap(), walk, runs })
    }
}

enum Engine {
    One(Aligner, Mode),
    Two(TwoPieceAligner, Mode),
    #[cfg(graph_modes)]
    Local(bitfront::graph::LocalAligner),
}

#[cfg(graph_modes)]
fn free([query_prefix, query_suffix, graph_prefix, graph_suffix]: [usize; 4]) -> bitfront::graph::FreeEnds {
    bitfront::graph::FreeEnds { query_prefix, query_suffix, graph_prefix, graph_suffix }
}

// Owned output of one call. Nothing is formatted while the clock runs.
enum Output { Score(Option<usize>), Whole(Option<Placement>), Count(usize) }

impl Engine {
    fn run(&mut self, trace: bool, q: &[u8], g: &Dag, k: usize) -> Output {
        let whole = |a: Alignment| {
            let end = a.walk.last().copied().unwrap_or(SOURCE);
            Placement { start: SOURCE, end, alignment: a }
        };
        match (self, trace) {
            (Self::One(a, Mode::Global), false) => Output::Score(a.score_at_most(q, g, k).unwrap()),
            (Self::One(a, Mode::Prefix), false) => Output::Score(a.score_prefix_at_most(q, g, k).unwrap()),
            (Self::One(a, Mode::Infix), false) => Output::Score(a.score_infix_at_most(q, g, k).unwrap()),
            (Self::Two(a, Mode::Global), false) => Output::Score(a.score_at_most(q, g, k).unwrap()),
            (Self::One(a, Mode::Global), true) => Output::Whole(a.align_at_most(q, g, k).unwrap().map(whole)),
            (Self::One(a, Mode::Prefix), true) => Output::Whole(a.align_prefix_at_most(q, g, k).unwrap()),
            (Self::One(a, Mode::Infix), true) => Output::Whole(a.align_infix_at_most(q, g, k).unwrap()),
            (Self::Two(a, Mode::Global), true) => Output::Whole(a.align_at_most(q, g, k).unwrap().map(whole)),
            #[cfg(graph_modes)]
            (Self::Two(a, Mode::Prefix), false) => Output::Score(a.score_prefix_at_most(q, g, k).unwrap()),
            #[cfg(graph_modes)]
            (Self::Two(a, Mode::Prefix), true) => Output::Whole(a.align_prefix_at_most(q, g, k).unwrap()),
            #[cfg(graph_modes)]
            (Self::Two(a, Mode::Infix), false) => Output::Score(a.score_infix_at_most(q, g, k).unwrap()),
            #[cfg(graph_modes)]
            (Self::Two(a, Mode::Infix), true) => Output::Whole(a.align_infix_at_most(q, g, k).unwrap()),
            #[cfg(graph_modes)]
            (Self::One(a, Mode::Overlap(l)), false) => Output::Score(a.score_overlap_at_most(q, g, free(*l), k).unwrap()),
            #[cfg(graph_modes)]
            (Self::One(a, Mode::Overlap(l)), true) => Output::Whole(a.align_overlap_at_most(q, g, free(*l), k).unwrap()),
            #[cfg(graph_modes)]
            (Self::Two(a, Mode::Overlap(l)), false) => Output::Score(a.score_overlap_at_most(q, g, free(*l), k).unwrap()),
            #[cfg(graph_modes)]
            (Self::Two(a, Mode::Overlap(l)), true) => Output::Whole(a.align_overlap_at_most(q, g, free(*l), k).unwrap()),
            #[cfg(graph_modes)]
            (Self::Local(a), false) => Output::Score(a.score_at_least(q, g, k).unwrap()),
            #[cfg(graph_modes)]
            (Self::Local(a), true) => Output::Whole(a.align_at_least(q, g, k).unwrap()),
            _ => panic!("this revision lacks the requested graph operation"),
        }
    }

    #[cfg(routes)]
    fn route(&self) -> String {
        match self {
            Self::One(a, mode) => a.observed_route(matches!(mode, Mode::Overlap(_))),
            Self::Two(a, mode) => a.observed_route(matches!(mode, Mode::Overlap(_))),
            #[cfg(graph_modes)]
            Self::Local(a) => a.observed_route(true),
        }
    }
}

fn plain(p: &Placement) -> Hit {
    let runs = p.alignment.runs.iter().map(|r| {
        (match r.op { Op::Match => b'=', Op::Mismatch => b'X', Op::Insert => b'I', Op::Delete => b'D' }, r.len)
    }).collect();
    let query = (p.alignment.query.start, p.alignment.query.end);
    Hit { score: p.alignment.score as u64, query, start: p.start, end: p.end, walk: p.alignment.walk.clone(), runs }
}

fn text(hit: Option<&Hit>, trace: bool) -> String {
    let Some(h) = hit else { return "none".into() };
    let mut s = h.score.to_string();
    if trace {
        write!(s, " {:?} {} {} {:?} ", h.query, h.start, h.end, h.walk).unwrap();
        for &(op, n) in &h.runs { write!(s, "{n}{}", char::from(op)).unwrap(); }
    }
    s
}

impl Output {
    fn text(&self) -> String {
        match self {
            Self::Score(s) => s.map_or("none".into(), |s| s.to_string()),
            Self::Whole(p) => text(p.as_ref().map(plain).as_ref(), true),
            Self::Count(n) => format!("count {n}"),
        }
    }
}

// Everything that one sample needs, built before the clock starts.
struct Job {
    case: Case,
    input: Input,
    query: Vec<u8>,
    dag: Dag,
    small: (Dag, Vec<u8>),
    cutoff: usize,
    reads: Vec<Vec<u8>>,
    engine: Engine,
    aligner: Aligner,
    done: Option<Graph>,
}

impl Job {
    fn new(id: &str, best: u64) -> Self {
        let case = Case::parse(id);
        let poa = case.op == "poa";
        let (input, query) = if poa { (Input { nodes: vec![], edges: vec![] }, vec![]) } else { case.problem() };
        let edges = if poa { &[(SOURCE, bitfront::graph::SINK)][..] } else { &input.edges };
        let dag = Dag::new(&input.nodes, edges).unwrap();
        let (chain, truth) = cases::graph("chain", 64, 1);
        let small = (Dag::new(&chain.nodes, &chain.edges).unwrap(), cases::query(truth, "one", 1));
        let reads = if poa { case.reads() } else { vec![] };
        let (engine, aligner) = (case.engine(), case.one());
        let done = matches!(&*case.kind, "msa" | "cons").then(|| Graph::from_reads(&reads, &mut case.one()).unwrap());
        let cutoff = if poa || case.op == "prep" { 0 } else { case.cutoff(best) };
        Self { case, input, query, dag, small, cutoff, reads, engine, aligner, done }
    }

    // One unit of work. The duration excludes work that only restores
    // the state before an addition.
    fn once(&mut self) -> (Duration, Unit) {
        let clock = Instant::now();
        let trace = self.case.trace();
        let unit = match (&*self.case.op, &*self.case.kind) {
            ("prep", _) => {
                let g = Dag::new(black_box(&self.input.nodes), black_box(&self.input.edges)).unwrap();
                Unit::One(Output::Count(g.nodes().len()))
            }
            ("poa", "build") => {
                if self.case.phase == "first" { self.aligner = self.case.one(); }
                Unit::Graph(Graph::from_reads(black_box(&self.reads), &mut self.aligner).unwrap())
            }
            ("poa", "add") => {
                let (last, prefix) = self.reads.split_last().unwrap();
                let mut g = Graph::from_reads(prefix, &mut self.aligner).unwrap();
                let clock = Instant::now();
                black_box(g.add(&mut self.aligner, black_box(last)).unwrap());
                let time = clock.elapsed();
                return (time, Unit::Graph(g));
            }
            ("poa", "msa") => {
                let mut h = 0usize;
                for row in black_box(self.done.as_ref().unwrap()).msa() {
                    for cell in row { h = h.wrapping_mul(31).wrapping_add(cell.map_or(256, usize::from)); }
                }
                Unit::One(Output::Count(h))
            }
            ("poa", "cons") => {
                let c = black_box(self.done.as_ref().unwrap()).consensus().unwrap();
                Unit::One(Output::Count(c.sequence.iter().chain(&[1]).fold(c.edge_support.len(), |h, &b| {
                    h.wrapping_mul(31).wrapping_add(usize::from(b))
                })))
            }
            _ => {
                if self.case.phase == "first" { self.engine = self.case.engine(); }
                if self.case.phase == "swing" {
                    black_box(self.engine.run(trace, black_box(&self.small.1), &self.small.0, usize::MAX));
                }
                Unit::One(self.engine.run(trace, black_box(&self.query), black_box(&self.dag), self.cutoff))
            }
        };
        (clock.elapsed(), unit)
    }

    // Compare with a known count for the operations that return no alignment.
    fn expected_count(&self, view: &View) -> usize {
        match &*self.case.kind {
            "msa" => view.rows.iter().flatten()
                .fold(0usize, |h, c| h.wrapping_mul(31).wrapping_add(c.map_or(256, usize::from))),
            _ => view.sequence.iter().chain(&[1])
                .fold(view.edge_support.len(), |h, &b| h.wrapping_mul(31).wrapping_add(usize::from(b))),
        }
    }
}

enum Unit { One(Output), Graph(Graph) }

impl Unit {
    fn digest(&self) -> u64 {
        match self {
            Self::One(o) => digest(&o.text()),
            Self::Graph(g) => digest(&format!("{:?}", View::of(g))),
        }
    }
}

// The independent answer: its price, the digest every revision has to
// reproduce, dimensions, paid edits and a digest of the inputs.
fn answer(id: &str) -> String {
    let case = Case::parse(id);
    let (x, gaps) = case.fees();
    let fees = Fees { mismatch: x, gaps: &gaps };
    if case.op == "poa" {
        let reads = case.reads();
        let mut m = Model::default();
        for read in &reads { m.add(read, &fees); }
        let view = m.view();
        let input = m.input();
        let job = Job::new(id, 0);
        let want = match &*case.kind {
            "msa" | "cons" => digest(&Output::Count(job.expected_count(&view)).text()),
            _ => digest(&format!("{view:?}")),
        };
        let longest = reads.iter().map(Vec::len).max().unwrap();
        return format!("0\t{want:016x}\t{longest}\t{}\t{}\t0\t{:08x}", input.nodes.len(), input.edges.len(),
            digest(&format!("{reads:?}")) >> 32);
    }
    let (input, q) = case.problem();
    let source = digest(&format!("{:?} {:?} {q:?}", input.nodes, input.edges)) >> 32;
    let size = format!("{}\t{}\t{}", q.len(), input.nodes.len(), input.edges.len());
    if case.op == "prep" {
        return format!("0\t{:016x}\t{size}\t0\t{source:08x}", digest(&Output::Count(input.nodes.len()).text()));
    }
    let reference = Reference::new(&input);
    let hit = case.known(&q, &input).unwrap_or_else(|| reference.solve(&q, case.mode(), &fees));
    reference.replay(&q, case.mode(), &fees, &hit).expect("reference answer");
    let k = case.cutoff(hit.score) as u64;
    let kept = if case.mode().reward() == 0 { hit.score <= k } else { hit.score >= k };
    let kept = kept.then_some(&hit);
    let paid: usize = hit.runs.iter().filter(|r| r.0 != oracle::MATCH).map(|r| r.1).sum();
    format!("{}\t{:016x}\t{size}\t{paid}\t{source:08x}", hit.score, digest(&text(kept, case.trace())))
}

// Compare every public property, including each intermediate graph.
fn check(id: &str, best: u64, want: &str) -> Result<(), String> {
    let mut job = Job::new(id, best);
    let (x, gaps) = job.case.fees();
    let fees = Fees { mismatch: x, gaps: &gaps };
    if job.case.op == "poa" {
        let mut m = Model::default();
        let mut a = job.case.one();
        let mut g = Graph::from_read(&job.reads[0]).unwrap();
        m.add(&job.reads[0], &fees);
        for (i, read) in job.reads.iter().enumerate().skip(1) {
            let before = m.input();
            let old = Reference::new(&before);
            let expected = m.add(read, &fees);
            let added = g.add_with_path(&mut a, read).unwrap();
            let end = added.alignment.walk.last().copied().unwrap_or(SOURCE);
            let path = added.read_path.to_vec();
            let got = plain(&Placement { start: SOURCE, end, alignment: added.alignment });
            old.replay(read, Mode::Global, &fees, &got).map_err(|e| format!("read {i}: {e}"))?;
            if Some(&got) != expected.as_ref() { return Err(format!("read {i}: another alignment")); }
            if g.paths().last() != Some(&path) { return Err(format!("read {i}: another path")); }
            if View::of(&g) != m.view() { return Err(format!("read {i}: another graph")); }
        }
    }
    if let (_, Unit::One(Output::Whole(Some(p)))) = job.once() {
        Reference::new(&job.input).replay(&job.query, job.case.mode(), &fees, &plain(&p))?;
    }
    // The first call left scratch behind. Its reuse has to agree too.
    for _ in 0..2 {
        let got = format!("{:016x}", job.once().1.digest());
        if got != want { return Err(format!("digest {got}, expected {want}")); }
    }
    Ok(())
}

fn time(id: &str, best: u64, count: usize, goal: u64) -> String {
    let mut job = Job::new(id, best);
    let first = job.once();
    let mut spent = Duration::ZERO;
    let mut total = 0;
    let mut last = first.1;
    // Double until one batch lasts long enough. A pilot has no count.
    let wall = Instant::now();
    let mut batch = count.max(1);
    let whole = job.case.kind != "add";
    loop {
        let mut time = Duration::ZERO;
        let clock = Instant::now();
        for _ in 0..batch {
            let (t, unit) = job.once();
            if !whole { time += t; }
            last = black_box(unit);
        }
        if whole { time = clock.elapsed(); }
        (spent, total) = if count == 0 { (time, batch) } else { (spent + time, total + batch) };
        if count != 0 || time.as_nanos() as u64 >= goal || wall.elapsed().as_nanos() as u64 >= 8 * goal { break; }
        batch *= 2;
    }
    format!("{total}\t{}\t{:016x}", spent.as_nanos(), last.digest())
}

// Two identical units on one worker. Live bytes at the start of the
// second are the retained scratch, and count toward its peak. Prepared
// graphs and queries are outside. A stream includes its own graph.
fn memory(id: &str, best: u64) -> String {
    let mut job = Job::new(id, best);
    let floor = heap::live();
    let mut sample = || {
        heap::reset();
        let (_, unit) = job.once();
        let u = heap::read(floor);
        let got = unit.digest();
        drop(unit);
        (u, heap::live() - floor, got)
    };
    // Formatting the first sample earlier would count its buffer as scratch
    // in both the peak and the retained bytes of the second call.
    let (a, first, _) = sample();
    let (b, kept, got) = sample();
    format!("{}\t{first}\t{}\t{}\t{}\t{kept}\t{}\t{}\t{got:016x}",
        a.peak, a.traffic, a.requests, b.peak, b.traffic, b.requests)
}

#[cfg(routes)]
fn route(id: &str, best: u64) -> String {
    let mut job = Job::new(id, best);
    match &*job.case.op {
        "prep" => "-".into(),
        "poa" => {
            let mut a = job.case.one();
            let mut g = Graph::from_read(&job.reads[0]).unwrap();
            let all: Vec<_> = job.reads[1..].iter().map(|read| {
                g.add(&mut a, read).unwrap();
                a.observed_route(false)
            }).collect();
            all.join(",")
        }
        _ => { black_box(job.once().1); job.engine.route() }
    }
}

// Damage a correct answer in every field and require a complaint.
fn selftest() -> Result<usize, String> {
    let mut count = 0;
    let ids = ["global.trace.warm.haplo.400.mix500.s3.usual.max", "infix.trace.warm.nested.500.inner20+mix300.s4.usual.max",
        "prefix.trace.warm.ports.500.front30+mix300.s5.usual.max", "two.trace.warm.arms.500.mix400+del40.s6.cross.max",
        #[cfg(graph_modes)] "local2.trace.warm.chain.400.island27.s7.cross.max",
        #[cfg(graph_modes)] "overlap.trace.warm.chain.400.left80+cross.s8.usual.max",
        #[cfg(graph_modes)] "prefix2.trace.warm.fork.400.front25+cross.s9.cross.max",
        #[cfg(graph_modes)] "infix2.trace.warm.fork.400.inner20+cross.s10.cross.max"];
    for id in ids {
        let case = Case::parse(id);
        let (x, gaps) = case.fees();
        let fees = Fees { mismatch: x, gaps: &gaps };
        let (input, q) = case.problem();
        let r = Reference::new(&input);
        let good = r.solve(&q, case.mode(), &fees);
        let again = plain(&match Job::new(id, good.score).once().1 {
            Unit::One(Output::Whole(Some(p))) => p,
            _ => return Err("no alignment".into()),
        });
        if again != good { return Err(format!("{id} differs from the reference")); }
        let copy = || Hit { walk: good.walk.clone(), runs: good.runs.clone(), ..good };
        let mut bad = vec![];
        let mut damage = |f: &dyn Fn(&mut Hit)| { let mut h = copy(); f(&mut h); bad.push(h); };
        damage(&|h| h.score += 1);
        if good.score != 0 { damage(&|h| h.score -= 1); }
        damage(&|h| h.query.0 += 1);
        damage(&|h| h.query.1 -= 1);
        damage(&|h| h.end = h.walk[0]);
        damage(&|h| h.start = h.walk[3]);
        damage(&|h| { h.walk.pop(); });
        damage(&|h| { h.walk.remove(5); });
        damage(&|h| h.walk.swap(5, 6));
        damage(&|h| h.walk[7] = usize::MAX - 1);
        damage(&|h| h.runs.push((oracle::INSERT, 1)));
        damage(&|h| h.runs[0].1 += 1);
        damage(&|h| h.runs[0].0 = oracle::MISMATCH);
        damage(&|h| h.runs[0].0 = b'?');
        damage(&|h| { h.runs[0].1 -= 1; h.runs.insert(0, (oracle::MATCH, 1)); });
        for (i, h) in bad.iter().enumerate() {
            if r.replay(&q, case.mode(), &fees, h).is_ok() { return Err(format!("{id} accepted damage {i}")); }
            if digest(&text(Some(h), true)) == digest(&text(Some(&good), true)) { return Err("equal digests".into()); }
            count += 1;
        }
    }
    let id = "global.score.warm.haplo.400.mix500.s3.usual.max";
    let a = answer(id);
    let best = a.split('\t').next().unwrap().parse().unwrap();
    check(id, best, a.split('\t').nth(1).unwrap())?;
    if check(id, best, "0123456789abcdef").is_ok() { return Err("accepted another digest".into()); }
    // A path that costs as much but breaks the documented tie order.
    let id = "poa.build.warm.pair.300.mix400.s2.usual.x5";
    let a = answer(id);
    check(id, 0, a.split('\t').nth(1).unwrap())?;
    if check("poa.build.warm.pair.300.mix400.s3.usual.x5", 0, a.split('\t').nth(1).unwrap()).is_ok() {
        return Err("accepted the graph of another stream".into());
    }
    Ok(count + 2)
}

fn main() {
    let mut out = std::io::stdout();
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        let f: Vec<_> = line.split('\t').collect();
        let n = |i: usize| f[i].parse::<u64>().unwrap();
        let reply = match f[0] {
            "answer" => answer(f[1]),
            "check" => check(f[1], n(2), f[3]).map_or_else(|e| e, |()| "ok".into()),
            "time" => time(f[1], n(2), n(3) as usize, n(4)),
            "memory" => memory(f[1], n(2)),
            #[cfg(routes)]
            "route" => route(f[1], n(2)),
            // One unit in a process that did nothing else. Linux reports the
            // peak here, since a parent's memory can count in its wait status.
            "once" => {
                let mut j = Job::new(f[1], n(2));
                if n(3) != 0 { black_box(j.once().1); }
                let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
                let peak = status.lines().find_map(|l| l.strip_prefix("VmHWM:")?.trim().strip_suffix(" kB"));
                peak.map_or(0, |kb| kb.parse::<usize>().unwrap() * 1024).to_string()
            }
            "selftest" => selftest().map_or_else(|e| format!("failed: {e}"), |n| format!("ok\t{n}")),
            other => panic!("unknown command {other}"),
        };
        writeln!(out, "{reply}").unwrap();
        out.flush().unwrap();
    }
}
