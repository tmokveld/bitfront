//! Reproducible DNA inputs and an ordinary scalar worker. None of the
//! generators or reference calls use the strand selection API.

use crate::cases;
use bitfront::{
    affine::Gap,
    graph::{
        self, Dag, FreeEnds, LocalAligner, Placement, TwoPieceAligner,
        batch::{Mode, Request, Scoring},
        io::Target,
    },
};

pub type Read<'a> = Request<&'a [u8]>;

pub fn reverse(q: &[u8], dst: &mut Vec<u8>) {
    dst.clear();
    dst.extend(q.iter().rev().map(|b| match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'N' => b'N',
        _ => panic!("unexpected synthetic base"),
    }));
}

pub const PANEL: &[(&str, usize, usize)] = &[
    ("tiny", 8, 2),
    ("few", 32, 6),
    ("short", 32, 4096),
    ("near", 512, 32),
    ("long", 2048, 8),
    ("long-exact", 4096, 320),
    ("divergent", 1024, 8),
    ("repeat", 192, 96),
    ("palindrome", 64, 512),
    ("asymmetric", 64, 512),
    ("misses", 512, 1024),
    ("prefix", 192, 64),
    ("infix", 128, 64),
    ("two-piece", 128, 64),
    ("local", 96, 128),
    ("local-divergent", 384, 12),
];

pub fn workload(name: &str, n: usize, count: usize) -> (Target, Scoring, Vec<Request<Vec<u8>>>) {
    let shape = match name {
        "repeat" => "repeat",
        "long" | "long-exact" | "palindrome" | "asymmetric" => "chain",
        "tiny" | "few" | "short" => "fork",
        _ => "ladder",
    };
    let (g, mut source) = cases::graph(shape, n, 42);
    let pal = matches!(name, "palindrome" | "asymmetric");
    if pal {
        let mut half = Vec::new();
        source.truncate(n / 2);
        reverse(&source, &mut half);
        source.extend(half);
    }
    let target = if shape == "chain" {
        let end = source.len() - usize::from(name == "asymmetric");
        let gfa = format!("S\tref\t{}\n", std::str::from_utf8(&source[..end]).unwrap());
        Target::read_gfa(gfa.as_bytes()).unwrap()
    } else {
        Target::from(Dag::new(&g.nodes, &g.edges).unwrap())
    };
    let mode = match name {
        "prefix" => Mode::Prefix,
        "infix" => Mode::Infix,
        "asymmetric" => Mode::Overlap(FreeEnds { query_prefix: 1, ..FreeEnds::default() }),
        "local" | "local-divergent" => Mode::Local { reward: 2 },
        _ => Mode::Global,
    };
    let mut scoring = Scoring { mode, ..Scoring::default() };
    if matches!(mode, Mode::Local { .. }) {
        scoring.mismatch = 1;
        scoring.gap = Gap { open: 0, extend: 2 };
    } else if name == "two-piece" {
        scoring.gap = Gap { open: 0, extend: 3 };
        scoring.second_gap = Some(Gap { open: 4, extend: 1 });
    }
    let reads = (0..count)
        .map(|i| {
            let edit = match name {
                "near" | "repeat" | "local" => "mix80",
                "long" | "few" => "one",
                "prefix" => "front25+one",
                "infix" => "inner20+one",
                "two-piece" => "ins19",
                "divergent" | "local-divergent" => "sub7500",
                _ => "exact",
            };
            let mut q = cases::query(source.clone(), edit, i as u64 + 17);
            let bound = match name {
                "misses" => {
                    if i % 16 != 0 {
                        q.fill(b'N');
                        q[0] = b'A';
                    }
                    Some(0)
                }
                "asymmetric" | "long-exact" => Some(0),
                "infix" if i % 4 == 0 => Some(0),
                "local" if i % 4 == 0 => Some(n * 2),
                _ => None,
            };
            let flip = if name == "misses" { i / 16 } else { i };
            if flip % 2 != 0 {
                let mut r = Vec::new();
                reverse(&q, &mut r);
                q = r;
            }
            Request::new(q, bound)
        })
        .collect();
    (target, scoring, reads)
}

pub struct Scalar {
    mode: Mode,
    cost: graph::Aligner,
    two: Option<TwoPieceAligner>,
    local: LocalAligner,
}

impl Scalar {
    pub fn new(s: Scoring) -> Self {
        let reward = if let Mode::Local { reward } = s.mode { reward } else { 2 };
        Self {
            mode: s.mode,
            cost: graph::Aligner::new(s.mismatch, s.gap.open, s.gap.extend).unwrap(),
            two: s.second_gap.map(|b| TwoPieceAligner::new(s.mismatch, s.gap, b).unwrap()),
            local: LocalAligner::new(reward, s.mismatch, s.gap.open, s.gap.extend).unwrap(),
        }
    }

    fn mode(&self, reverse: bool) -> Mode {
        if let Mode::Overlap(mut f) = self.mode
            && reverse
        {
            (f.query_prefix, f.query_suffix) = (f.query_suffix, f.query_prefix);
            Mode::Overlap(f)
        } else {
            self.mode
        }
    }

    // Every score in this panel is representable. No tighter second bound.
    pub fn score(&mut self, dag: &Dag, read: Read, reverse: bool) -> Option<usize> {
        let q = read.query;
        let k = read.bound.unwrap_or(usize::MAX);
        match self.mode(reverse) {
            Mode::Global => match &mut self.two {
                None => self.cost.score_at_most(q, dag, k).unwrap(),
                Some(a) => a.score_at_most(q, dag, k).unwrap(),
            },
            Mode::Prefix => self.cost.score_prefix_at_most(q, dag, k).unwrap(),
            Mode::Infix => self.cost.score_infix_at_most(q, dag, k).unwrap(),
            Mode::Overlap(f) => self.cost.score_overlap_at_most(q, dag, f, k).unwrap(),
            Mode::Local { .. } => self.local.score_at_least(q, dag, read.bound.unwrap_or(0)).unwrap(),
        }
    }

    pub fn trace(&mut self, dag: &Dag, read: Read, reverse: bool) -> Option<Placement> {
        let q = read.query;
        let k = read.bound.unwrap_or(usize::MAX);
        match self.mode(reverse) {
            Mode::Global => {
                let alignment = match &mut self.two {
                    None => self.cost.align_at_most(q, dag, k).unwrap()?,
                    Some(a) => a.align_at_most(q, dag, k).unwrap()?,
                };
                Some(Placement {
                    start: graph::SOURCE,
                    end: alignment.walk.last().copied().unwrap_or(graph::SOURCE),
                    alignment,
                })
            }
            Mode::Prefix => self.cost.align_prefix_at_most(q, dag, k).unwrap(),
            Mode::Infix => self.cost.align_infix_at_most(q, dag, k).unwrap(),
            Mode::Overlap(f) => self.cost.align_overlap_at_most(q, dag, f, k).unwrap(),
            Mode::Local { .. } => self.local.align_at_least(q, dag, read.bound.unwrap_or(0)).unwrap(),
        }
    }
}
