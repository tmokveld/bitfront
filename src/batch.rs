//! Ordered pairwise alignment of independent byte strings.
//!
//! ```
//! use bitfront::{affine::Mode, batch::{Aligner, Scoring}};
//!
//! let mut a = Aligner::new(Scoring::Levenshtein {
//!     mode: Mode::Infix, max_distance: Some(1),
//! })?;
//! let reads = ["ACGT", "ZZZZ", "ACT"];
//! let scores = a.scores_against(reads, b"__ACGT__").collect::<Result<Vec<_>, _>>()?;
//! assert_eq!(scores, [Some(0), None, Some(1)]);
//!
//! for hit in a.alignments([("AC", "TAC"), ("AG", "TAG")]) {
//!     assert_eq!(hit?.unwrap().target, 1..3);
//! }
//! # Ok::<(), bitfront::batch::Error>(())
//! ```
//!
//! [`Aligner::scores`] and [`Aligner::alignments`] pull one bounded chunk at
//! a time on the calling thread. The current Rayon pool handles independent
//! pairs within that chunk. Use `rayon::ThreadPool::install` around consumption
//! or set `RAYON_NUM_THREADS` before first use. With one worker, pairs run
//! sequentially. There is no producer thread or queue of future chunks.
//!
//! Each pair gives one result, in order: `Ok(Some(value))`, `Ok(None)` for a
//! cutoff miss, or `Err` for that pair. Errors do not move subsequent slots.
//! Use `?` to stop at the first error. Dropping the iterator discards any
//! remaining results in the current chunk and drops the input iterator.

mod engine;

use crate::{
    AlignmentSteps, Cigar, CigarFormat, Run, Steps,
    affine::{self, Gap, Mode},
    local,
};
use engine::Engine;
use rayon::prelude::*;
use std::{fmt, num::NonZeroUsize, ops::Range, sync::Mutex};

/// Scoring for every pair in a stream. All bounds are inclusive. Matches
/// are free for cost models; local models instead maximize similarity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scoring {
    /// Count edits, consuming the whole query.
    Levenshtein {
        /// Global, prefix, suffix or infix. Arbitrary free ends require affine scoring.
        mode: Mode,
        /// Maximum edit count, or no cutoff.
        max_distance: Option<usize>,
    },
    /// Minimize affine or two-piece affine cost.
    Affine {
        /// Free-end limits are checked against each pair separately.
        mode: Mode,
        /// Positive substitution cost.
        mismatch: usize,
        /// Opening cost plus a positive extension cost per byte.
        gap: Gap,
        /// If supplied, pay the cheaper of the two costs for each whole gap.
        second_gap: Option<Gap>,
        /// Maximum cost, or no cutoff.
        max_score: Option<usize>,
    },
    /// Maximize fixed local similarity (+2 match, −1 mismatch, −2 per gap byte).
    Local {
        /// Minimum similarity, or zero for any optimum.
        min_score: usize,
    },
    /// Maximize local similarity with one or two affine gap costs.
    LocalAffine {
        /// Positive match reward.
        reward: usize,
        /// Positive substitution penalty.
        mismatch: usize,
        /// Opening cost plus a positive extension cost per byte.
        gap: Gap,
        /// If supplied, pay the cheaper of the two costs for each whole gap.
        second_gap: Option<Gap>,
        /// Minimum similarity, or zero for any optimum.
        min_score: usize,
    },
}

impl Default for Scoring {
    fn default() -> Self {
        Self::Levenshtein {
            mode: Mode::Global,
            max_distance: None,
        }
    }
}

/// Invalid configuration or a failure in the selected alignment engine.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// Arbitrary free ends were requested with Levenshtein scoring.
    InvalidMode,
    /// A Levenshtein or fixed local computation failed.
    Unit(crate::Error),
    /// Invalid penalties, free ends, dimensions or cost overflow.
    Affine(affine::Error),
    /// Invalid scoring, dimensions or similarity overflow.
    Local(local::AffineError),
}

impl From<crate::Error> for Error {
    fn from(e: crate::Error) -> Self {
        Self::Unit(e)
    }
}

impl From<affine::Error> for Error {
    fn from(e: affine::Error) -> Self {
        Self::Affine(e)
    }
}

impl From<local::AffineError> for Error {
    fn from(e: local::AffineError) -> Self {
        Self::Local(e)
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidMode => f.write_str("free-end limits require affine scoring"),
            Self::Unit(e) => e.fmt(f),
            Self::Affine(e) => e.fmt(f),
            Self::Local(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for Error {}

/// One optimal placement, without a path. Ranges exclude free overhangs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Location {
    /// Minimum cost or maximum local similarity.
    pub score: usize,
    /// Half-open byte range in the original query.
    pub query: Range<usize>,
    /// Half-open byte range in the original target.
    pub target: Range<usize>,
}

/// One optimal path. Use [`AlignmentSteps`] for statistics and mapping.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Alignment {
    /// Minimum cost or maximum local similarity, not necessarily the edit count.
    pub score: usize,
    /// Half-open byte range in the original query, excluding clips.
    pub query: Range<usize>,
    /// Half-open byte range in the original target, excluding clips.
    pub target: Range<usize>,
    /// Owned coalesced edit runs, in forward order.
    pub runs: Vec<Run>,
}

impl Alignment {
    /// Format the path without including clipped bytes.
    pub fn cigar(&self, format: CigarFormat) -> Cigar<'_> {
        Cigar::from_runs(&self.runs, format)
    }
}

impl AlignmentSteps for Alignment {
    fn steps(&self) -> Steps<'_> {
        Steps::from_runs(&self.runs, self.query.start, self.target.start)
    }
}

/// Validated scoring and reusable worker scratch. The default is unbounded
/// global Levenshtein distance. Scores and locations never request paths.
///
/// Streaming stops filling a chunk at 1,024 pairs or after reaching 1 MiB of
/// input sequence bytes, whichever comes first. One large pair can exceed
/// that target. The shared reference, caller's input allocations, collected
/// runs and per-worker engine storage are separate. Scratch can retain its
/// high-water capacity across chunks and calls; drop the aligner to free it.
/// For an already bounded slice, [`Self::score_batch`] and [`Self::align_batch`]
/// process the entire slice without applying the streaming limits.
pub struct Aligner {
    scoring: Scoring,
    first: Mutex<Engine>,
    others: Vec<Mutex<Engine>>,
    records: usize,
    bytes: usize,
}

impl Default for Aligner {
    fn default() -> Self {
        Self::new(Scoring::default()).expect("global Levenshtein scoring is valid")
    }
}

impl fmt::Debug for Aligner {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Aligner")
            .field("scoring", &self.scoring)
            .field("records", &self.records)
            .field("bytes", &self.bytes)
            .finish_non_exhaustive()
    }
}

type Operation<T> = fn(&mut Engine, &[u8], &[u8]) -> Result<Option<T>, Error>;

impl Aligner {
    /// Validate scoring immediately, even if the input will be empty.
    pub fn new(scoring: Scoring) -> Result<Self, Error> {
        Ok(Self {
            scoring,
            first: Mutex::new(Engine::new(scoring)?),
            others: Vec::new(),
            records: 1024,
            bytes: 1024 * 1024,
        })
    }

    /// Set the maximum pair count and approximate input byte target per
    /// streaming chunk. Use one record for no read-ahead.
    pub fn set_batch_limits(&mut self, records: NonZeroUsize, bytes: NonZeroUsize) {
        self.records = records.get();
        self.bytes = bytes.get();
    }

    /// Score one pair without traceback.
    pub fn score(&mut self, query: &[u8], target: &[u8]) -> Result<Option<usize>, Error> {
        self.first.get_mut().unwrap().score(query, target)
    }

    /// Locate one optimum without traceback. Starts can differ from [`Self::align`] on ties.
    pub fn locate(&mut self, query: &[u8], target: &[u8]) -> Result<Option<Location>, Error> {
        self.first.get_mut().unwrap().locate(query, target)
    }

    /// Recover one optimal path with the same tie rules as the selected engine.
    pub fn align(&mut self, query: &[u8], target: &[u8]) -> Result<Option<Alignment>, Error> {
        self.first.get_mut().unwrap().align(query, target)
    }

    /// Score an already bounded slice of pairs, preserving order and misses.
    pub fn score_batch(&mut self, pairs: &[(&[u8], &[u8])]) -> Vec<Result<Option<usize>, Error>> {
        self.compute(pairs, Engine::score)
    }

    /// Align an already bounded slice of pairs, preserving order and misses.
    pub fn align_batch(
        &mut self,
        pairs: &[(&[u8], &[u8])],
    ) -> Vec<Result<Option<Alignment>, Error>> {
        self.compute(pairs, Engine::align)
    }

    /// Lazily score `(query, target)` pairs. No paths are constructed.
    pub fn scores<Q, T>(
        &mut self,
        pairs: impl IntoIterator<Item = (Q, T)>,
    ) -> impl Iterator<Item = Result<Option<usize>, Error>>
    where
        Q: AsRef<[u8]> + Sync,
        T: AsRef<[u8]> + Sync,
    {
        self.stream(pairs, false, Engine::score)
    }

    /// Lazily recover one optimal path for each `(query, target)` pair within the cutoff.
    pub fn alignments<Q, T>(
        &mut self,
        pairs: impl IntoIterator<Item = (Q, T)>,
    ) -> impl Iterator<Item = Result<Option<Alignment>, Error>>
    where
        Q: AsRef<[u8]> + Sync,
        T: AsRef<[u8]> + Sync,
    {
        self.stream(pairs, false, Engine::align)
    }

    /// Score queries against one borrowed target. Only queries count toward the byte target.
    pub fn scores_against<Q: AsRef<[u8]> + Sync>(
        &mut self,
        queries: impl IntoIterator<Item = Q>,
        reference: &[u8],
    ) -> impl Iterator<Item = Result<Option<usize>, Error>> {
        self.stream(
            queries.into_iter().map(move |q| (q, reference)),
            true,
            Engine::score,
        )
    }

    /// Align queries against one borrowed target. Only queries count toward the byte target.
    pub fn alignments_against<Q: AsRef<[u8]> + Sync>(
        &mut self,
        queries: impl IntoIterator<Item = Q>,
        reference: &[u8],
    ) -> impl Iterator<Item = Result<Option<Alignment>, Error>> {
        self.stream(
            queries.into_iter().map(move |q| (q, reference)),
            true,
            Engine::align,
        )
    }

    fn stream<Q, T, R: Send>(
        &mut self,
        pairs: impl IntoIterator<Item = (Q, T)>,
        shared: bool,
        op: Operation<R>,
    ) -> impl Iterator<Item = Result<Option<R>, Error>>
    where
        Q: AsRef<[u8]> + Sync,
        T: AsRef<[u8]> + Sync,
    {
        let mut source = pairs.into_iter().fuse();
        let mut inputs = Vec::new();
        let mut results = Vec::new().into_iter();
        std::iter::from_fn(move || {
            if let Some(result) = results.next() {
                return Some(result);
            }
            let mut bytes = 0usize;
            for (q, t) in source.by_ref().take(self.records) {
                bytes = bytes.saturating_add(q.as_ref().len());
                if !shared {
                    bytes = bytes.saturating_add(t.as_ref().len());
                }
                inputs.push((q, t));
                if bytes >= self.bytes {
                    break;
                }
            }
            if inputs.is_empty() {
                return None;
            }
            results = self.compute(&inputs, op).into_iter();
            inputs.clear();
            results.next()
        })
    }

    fn compute<Q, T, R: Send>(
        &mut self,
        pairs: &[(Q, T)],
        op: Operation<R>,
    ) -> Vec<Result<Option<R>, Error>>
    where
        Q: AsRef<[u8]> + Sync,
        T: AsRef<[u8]> + Sync,
    {
        if pairs.len() <= 1 || rayon::current_num_threads() == 1 {
            let engine = self.first.get_mut().unwrap();
            return pairs
                .iter()
                .map(|(q, t)| op(engine, q.as_ref(), t.as_ref()))
                .collect();
        }
        // Index by worker, not by job: a stolen job can reuse that worker's
        // high-water scratch even in a different chunk. The mutex permits safe
        // mutable access without sharing a single lock across workers. Only
        // native single-pair computation runs inside it, never caller code.
        let extra = rayon::current_num_threads() - 1;
        if self.others.len() < extra {
            self.others.resize_with(extra, || {
                Mutex::new(Engine::new(self.scoring).expect("validated scoring"))
            });
        }
        pairs
            .par_iter()
            .map(|(q, t)| {
                let (q, t) = (q.as_ref(), t.as_ref());
                let worker = match rayon::current_thread_index().unwrap_or(0) {
                    0 => &self.first,
                    i => &self.others[i - 1],
                };
                op(&mut worker.lock().unwrap(), q, t)
            })
            .collect()
    }
}
