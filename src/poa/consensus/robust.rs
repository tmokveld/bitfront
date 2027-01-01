//! One unknown byte string, several noisy observations. Estimate a draft
//! before committing to a walk. Even a perfect draft may be unspellable.
//!
//! 1. Build a conservative baseline from the supported paths.
//! 2. Use the observed discrepancies to choose a more specific estimate.
//! 3. Project onto this DAG, resolve equal edit prices using support,
//!    then check repeat length and disagreement with the observations.
//!
//! A model can decline a change. Resource failures always propagate.

use super::{Consensus, ConsensusError, Graph};
use ConsensusError::{InputTooLong, RobustLimit};

// Optional models distinguish insufficient evidence (Ok(None)) from
// failed allocation or invalid dimensions (Err). Propagate either here.
macro_rules! require {
    ($value:expr) => {
        match $value {
            Some(value) => value,
            None => return Ok(None),
        }
    };
}

mod baseline;
mod changes;
mod choose;
mod emission;
mod equal;
mod estimate;
mod evidence;
mod fit;
mod local;
mod period;
mod pieces;
mod pileup;
mod project;
mod repeat;
mod runs;
mod segments;
mod signal;
mod splice;
mod template;
mod terminal;

pub use template::{TemplateEstimator, TemplateReads, estimate_template};

type Result<T> = std::result::Result<T, ConsensusError>;
type Reads = [Vec<u8>];

const MAX_READS: usize = 512;
const MAX_VOLUME: usize = 131_072;
const MAX_LENGTH: usize = 18_432;
const MAX_WORK: usize = 32_768;
const MAX_PRODUCT: usize = 300_000_000;

fn limit(size: usize, limit: usize, resource: &'static str) -> Result<()> {
    if size > limit { Err(RobustLimit { resource, limit }) } else { Ok(()) }
}

fn product(vertices: usize, rows: usize) -> Result<()> {
    limit(vertices.saturating_mul(rows), MAX_PRODUCT, "vertex × row pairs")
}

// Every branch has a supported baseline. A proposal can hold a supported
// answer different from its draft word, even if revision has stopped.
struct Draft {
    base: Consensus,
    proposal: Option<Proposal>,
}

struct Proposal {
    incoming: Consensus,
    seed: Estimate,
}

impl Draft {
    fn held(base: Consensus) -> Self {
        Self { base, proposal: None }
    }

    fn into_word(self) -> Vec<u8> {
        match self.proposal {
            None => self.base.sequence,
            Some(p) => p.seed.word,
        }
    }

    fn into_consensus(self, graph: &Graph, reads: &Reads) -> Result<Consensus> {
        match self.proposal {
            None => Ok(self.base),
            Some(p) => choose::finish(graph, reads, p.incoming, self.base, p.seed),
        }
    }
}

pub(super) fn select(g: &Graph) -> Result<Consensus> {
    TemplateEstimator::default().robust(g)
}

fn checked(g: &Graph) -> Result<(Consensus, usize)> {
    let n = g.paths().len();
    limit(n, MAX_READS, "reads")?;
    let mut bytes = 0;
    let mut longest = 0;
    for path in g.paths() {
        limit(path.len(), MAX_LENGTH, "bytes per read")?;
        bytes += path.len();
        longest = longest.max(path.len());
    }
    // Every byte node and column is visited, and E ≤ bytes + n.
    limit(bytes, MAX_VOLUME, "input bytes")?;
    let vertices = g.dag().nodes().len();
    limit(n * g.columns().len(), 32_000_000, "alignment cells")?;
    product(vertices, longest + 1)?;
    let incoming = g.consensus().map_err(|_| InputTooLong)?;
    longest = longest.max(incoming.sequence.len());
    limit(longest, MAX_LENGTH, "bytes in the incoming path")?;
    product(vertices, longest + 1)?;

    Ok((incoming, longest))
}

fn from_graph(g: &Graph, estimator: &TemplateEstimator) -> Result<(Draft, Vec<Vec<u8>>)> {
    let (incoming, longest) = checked(g)?;
    let mut reads = buffer(g.paths().len())?;
    for path in g.paths() {
        let mut word = buffer(path.len())?;
        for &id in path {
            word.push(g.node(id).unwrap().byte);
        }
        reads.push(word);
    }
    Ok((estimator.draft(g, incoming, longest, &reads)?, reads))
}

#[derive(Clone, Copy)]
struct Workers(usize);

impl Workers {
    // Scheduling choices only. The serial route runs the same fit.
    fn worthwhile(len: usize, depth: usize) -> bool {
        depth > 1 && len * depth >= 1500
    }

    fn count(self, len: usize, depth: usize, pitch: usize, radius: usize) -> usize {
        if self.0 <= 1 || !Self::worthwhile(len, depth) {
            return 1;
        }
        // Aim for 32 MiB across the large per-worker tables. Count
        // 64-bit values for the score and probability rows, padding,
        // normalization and deferred counts. Other buffers (including
        // read-sized suffix rows) and worker stacks are additional.
        let cells = (len + 1) * (pitch + 2 * radius + 16);
        self.0.min(depth).min(4 * 1024 * 1024 / cells).max(1)
    }
}

fn draft(
    g: &Graph,
    incoming: Consensus,
    longest: usize,
    reads: &Reads,
    workers: Workers,
) -> Result<Draft> {
    let vertices = g.dag().nodes().len();
    if reads.iter().all(|x| *x == incoming.sequence) {
        product(vertices, longest + 5)?;
        return Ok(Draft::held(incoming));
    }
    let base = baseline::build(g, &incoming, reads, workers)?;
    limit(base.nearest.sequence.len(), MAX_LENGTH, "bytes in the baseline")?;

    // A separate domain for the more expensive, small-alphabet models.
    // The baseline handles all 256 bytes including zero and literal dash.
    let mut present = [false; 256];
    for &b in reads.iter().flatten() {
        present[b as usize] = true;
    }
    if reads.len() > 128
        || longest > 16_384
        || vertices.saturating_mul(longest) > 160_000_000
        || present.into_iter().filter(|&x| x).count() > 8
    {
        product(vertices, base.nearest.sequence.len() + 5)?;
        return Ok(Draft::held(base.nearest));
    }

    let seed = estimate::estimate(g, &incoming, reads, &base, workers)?;
    limit(seed.word.len(), MAX_LENGTH, "bytes in the estimated word")?;
    product(vertices, seed.word.len() + 5)?;
    Ok(Draft { base: base.nearest, proposal: Some(Proposal { incoming, seed }) })
}

// Only distinctions that affect later choices. A stopped estimate can
// retain a supported answer different from the closest walk to its draft.
#[derive(Clone, Copy, Eq, PartialEq)]
enum Origin {
    Ordinary,
    Contained,
    Bridge,
    Balanced,
    Global,
    Regional,
    Revised,
}

struct Estimate {
    word: Vec<u8>,
    answer: Consensus,
    origin: Origin,
    stop: bool,
}

impl Estimate {
    fn new(word: Vec<u8>, answer: Consensus) -> Self {
        Self { word, answer, origin: Origin::Ordinary, stop: false }
    }

    fn projected(g: &Graph, word: Vec<u8>, first: &Consensus, second: &Consensus) -> Result<Self> {
        let answer = if word == first.sequence {
            duplicate(first)?
        } else if word == second.sequence {
            duplicate(second)?
        } else {
            project::nearest(g, &word)?
        };
        Ok(Self::new(word, answer))
    }

    fn duplicate(&self) -> Result<Self> {
        Ok(Self { word: copy(&self.word)?, answer: duplicate(&self.answer)?, ..*self })
    }

    fn held(c: &Consensus) -> Result<Self> {
        Ok(Self {
            word: copy(&c.sequence)?,
            answer: duplicate(c)?,
            origin: Origin::Ordinary,
            stop: true,
        })
    }

    fn with_origin(mut self, origin: Origin) -> Self {
        self.origin = origin;
        self
    }
}

fn duplicate(c: &Consensus) -> Result<Consensus> {
    Ok(Consensus {
        sequence: copy(&c.sequence)?,
        walk: copy(&c.walk)?,
        edge_support: copy(&c.edge_support)?,
        total_support: c.total_support,
    })
}

fn distance(a: &[u8], b: &[u8]) -> Result<usize> {
    crate::distance(a, b).map_err(|_| InputTooLong)
}

fn alignment(a: &[u8], b: &[u8]) -> Result<crate::Alignment> {
    crate::align(a, b).map_err(|_| InputTooLong)
}

// Keep the fallible allocation boundary explicit, including vectors of
// per-read scratch. No implicit deep clones of heap-backed values.
fn buffer<T>(capacity: usize) -> Result<Vec<T>> {
    crate::graph::reserved(capacity).map_err(|_| InputTooLong)
}

fn filled<T: Copy>(len: usize, value: T) -> Result<Vec<T>> {
    let mut v = buffer(len)?;
    v.resize(len, value);
    Ok(v)
}

fn copy<T: Copy>(s: &[T]) -> Result<Vec<T>> {
    let mut v = buffer(s.len())?;
    v.extend_from_slice(s);
    Ok(v)
}

fn join<T: Copy>(parts: &[&[T]]) -> Result<Vec<T>> {
    let n = parts.iter().try_fold(0usize, |n, p| n.checked_add(p.len())).ok_or(InputTooLong)?;
    let mut v = buffer(n)?;
    for p in parts {
        v.extend_from_slice(p);
    }
    Ok(v)
}

fn push<T>(v: &mut Vec<T>, item: T) -> Result<()> {
    v.try_reserve(1).map_err(|_| InputTooLong)?;
    v.push(item);
    Ok(())
}

fn collect<T>(items: impl IntoIterator<Item = T>) -> Result<Vec<T>> {
    let iter = items.into_iter();
    let mut out = buffer(iter.size_hint().0)?;
    for item in iter {
        push(&mut out, item)?;
    }
    Ok(out)
}

fn total(w: &[u8], reads: &Reads) -> Result<usize> {
    reads.iter().try_fold(0usize, |sum, r| sum.checked_add(distance(w, r)?).ok_or(InputTooLong))
}

fn alphabet(reads: &Reads) -> Result<Vec<u8>> {
    let mut seen = [false; 256];
    for &b in reads.iter().flatten() {
        seen[b as usize] = true;
    }
    collect((0..=255).filter(|&i| seen[i as usize]))
}

fn reset<T: Copy>(v: &mut Vec<T>, n: usize, init: T) -> Result<()> {
    v.clear();
    v.try_reserve_exact(n).map_err(|_| InputTooLong)?;
    v.resize(n, init);
    Ok(())
}
