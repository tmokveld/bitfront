//! Independent queries against a single immutable [`Dag`].
//!
//! ```
//! use bitfront::{graph::batch::{Aligner, Mode, Request, Scoring}, poa::Graph};
//!
//! let graph = Graph::from_read(b"__AC__")?;
//! let mut a = Aligner::new(Scoring {
//!     mode: Mode::Infix, bound: Some(0), ..Scoring::default()
//! })?;
//! let scores = a.scores_against(["AC", "ZZ", ""], graph.dag())
//!     .collect::<Result<Vec<_>, _>>()?;
//! assert_eq!(scores, [Some(0), None, Some(0)]);
//! let requests = [Request::new("AT", Some(1)), Request::new("AT", None)];
//! let hits = a.align_batch(&requests, graph.dag());
//! assert_eq!(hits[0], Ok(None));
//! assert_eq!(hits[1].as_ref().unwrap().as_ref().unwrap().alignment.walk, [3, 4]);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! For one or many reads of unknown orientation, use [`Aligner::strands`].
//!
//! The calling thread pulls one chunk. The current Rayon pool computes it,
//! then the iterator yields one result per query in input order. Each slot
//! is a hit, a threshold miss (`Ok(None)`) or an error. Use `enumerate()`
//! for indices. Dropping the iterator releases the source and any remaining
//! results. There is no background producer. Use [`crate::poa::Graph::add`]
//! separately for ordered, progressive changes to a graph.

mod strands;
pub use strands::Strands;

use super::{Dag, Ends, FreeEnds, Placement, Prices, adaptive::Worker, strand::Reverse};
use crate::affine::Gap;
use rayon::prelude::*;
use std::{num::NonZeroUsize, sync::Mutex};

/// An invalid query flank or a graph error, including score overflow.
pub use super::OverlapError as Error;

/// Which intervals to align and how to compare scores.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Mode {
    /// Minimize cost over complete paths.
    #[default]
    Global,
    /// Minimize cost from the source to any cut.
    Prefix,
    /// Minimize cost between any ordered cuts on a path.
    Infix,
    /// Minimize cost subject to the four allowances and both anchors.
    Overlap(FreeEnds),
    /// Maximize local similarity.
    Local {
        /// Positive credit per literal match.
        reward: usize,
    },
}

/// Fixed prices and a default inclusive threshold. The default is global
/// alignment with mismatch 2, gap cost `5 + length` and no threshold.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Scoring {
    /// Objective and any free ends or match reward.
    pub mode: Mode,
    /// Positive substitution penalty.
    pub mismatch: usize,
    /// Opening cost and positive extension cost per byte.
    pub gap: Gap,
    /// Optional alternative price for a whole gap.
    pub second_gap: Option<Gap>,
    /// Inclusive maximum cost or minimum local similarity. An unbounded
    /// cost above `usize::MAX` is an error, a bounded one is a miss.
    /// Local similarity overflow always gives an error.
    pub bound: Option<usize>,
}

impl Default for Scoring {
    fn default() -> Self {
        Self {
            mode: Mode::Global,
            mismatch: 2,
            gap: Gap { open: 5, extend: 1 },
            second_gap: None,
            bound: None,
        }
    }
}

/// A query with an explicit threshold replacing the shared one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Request<Q> {
    /// Owned or borrowed literal bytes.
    pub query: Q,
    /// Maximum cost or minimum local similarity, inclusive. `None` is unbounded.
    pub bound: Option<usize>,
}

impl<Q> Request<Q> {
    /// Set the threshold for just this query.
    pub fn new(query: Q, bound: Option<usize>) -> Self {
        Self { query, bound }
    }
}

/// Input to a batch. Use any `AsRef<[u8]>` for shared scoring or
/// [`Request`] for a per-query bound.
pub trait Query: Sync {
    /// Borrow the query and choose the inclusive bound. This may be called
    /// more than once per item, including on a Rayon worker.
    fn request(&self, shared: Option<usize>) -> (&[u8], Option<usize>);
}

impl<Q: AsRef<[u8]> + Sync> Query for Q {
    fn request(&self, shared: Option<usize>) -> (&[u8], Option<usize>) {
        (self.as_ref(), shared)
    }
}

impl<Q: AsRef<[u8]> + Sync> Query for Request<Q> {
    fn request(&self, _: Option<usize>) -> (&[u8], Option<usize>) {
        (self.query.as_ref(), self.bound)
    }
}

impl<Q: AsRef<[u8]> + Sync> Query for &Request<Q> {
    fn request(&self, shared: Option<usize>) -> (&[u8], Option<usize>) {
        (*self).request(shared)
    }
}

type Slot<T> = Result<Option<T>, Error>;

struct Engine {
    mode: Mode,
    solver: Solver,
    reverse: Reverse,
}

enum Solver {
    One(Worker<1, 3>),
    Two(Worker<2, 5>),
}

impl Engine {
    fn new(s: Scoring) -> Result<Self, super::Error> {
        if matches!(s.mode, Mode::Local { reward: 0 }) {
            return Err(super::Error::InvalidPenalties);
        }
        let solver = match s.second_gap {
            None => Solver::One(Worker::new(Prices::new(s.mismatch, [s.gap])?)),
            Some(b) => Solver::Two(Worker::new(Prices::new(s.mismatch, [s.gap, b])?)),
        };
        Ok(Self {
            mode: s.mode,
            solver,
            reverse: Reverse::default(),
        })
    }

    fn score(&mut self, q: &[u8], d: &Dag, bound: Option<usize>) -> Slot<usize> {
        self.solver.score(self.mode, q, d, bound)
    }

    fn align(&mut self, q: &[u8], d: &Dag, bound: Option<usize>) -> Slot<Placement> {
        self.solver.align(self.mode, q, d, bound)
    }
}

impl Solver {
    fn score(&mut self, mode: Mode, q: &[u8], d: &Dag, bound: Option<usize>) -> Slot<usize> {
        match self {
            Self::One(w) => score(mode, w, q, d, bound),
            Self::Two(w) => score(mode, w, q, d, bound),
        }
    }

    fn align(&mut self, mode: Mode, q: &[u8], d: &Dag, bound: Option<usize>) -> Slot<Placement> {
        match self {
            Self::One(w) => align(mode, w, q, d, bound),
            Self::Two(w) => align(mode, w, q, d, bound),
        }
    }
}

// Only an omitted maximum promotes a cost miss at the machine limit to
// overflow. Local checks the true maximum before applying the minimum.
fn cost<T>(answer: Option<T>, bound: Option<usize>) -> Slot<T> {
    if answer.is_none() && bound.is_none() {
        Err(super::Error::ScoreOverflow.into())
    } else {
        Ok(answer)
    }
}

fn score<const N: usize, const F: usize>(
    mode: Mode,
    w: &mut Worker<N, F>,
    q: &[u8],
    d: &Dag,
    bound: Option<usize>,
) -> Slot<usize> {
    let k = bound.unwrap_or(usize::MAX);
    let ends = match mode {
        Mode::Global => Ends::Global,
        Mode::Prefix => Ends::Prefix,
        Mode::Infix => Ends::Infix,
        Mode::Overlap(free) => {
            return cost(w.overlap(q, d, free, k, false)?.map(|a| a.score), bound);
        }
        Mode::Local { reward } => {
            return Ok(w
                .local(q, d, reward, bound.unwrap_or(0), false)?
                .map(|a| a.score));
        }
    };
    cost(w.score(ends, q, d, k)?, bound)
}

fn align<const N: usize, const F: usize>(
    mode: Mode,
    w: &mut Worker<N, F>,
    q: &[u8],
    d: &Dag,
    bound: Option<usize>,
) -> Slot<Placement> {
    let k = bound.unwrap_or(usize::MAX);
    let ends = match mode {
        Mode::Global => Ends::Global,
        Mode::Prefix => Ends::Prefix,
        Mode::Infix => Ends::Infix,
        Mode::Overlap(free) => {
            return cost(w.overlap(q, d, free, k, true)?.and_then(|a| a.hit), bound);
        }
        Mode::Local { reward } => {
            return Ok(w
                .local(q, d, reward, bound.unwrap_or(0), true)?
                .and_then(|a| a.hit));
        }
    };
    cost(w.place(ends, q, d, k)?, bound)
}

/// Reusable batch worker. The graph is borrowed once and never copied.
/// Use `rayon::ThreadPool::install` around consumption to choose a pool.
/// With one thread or one query computation is serial. Each worker keeps
/// at most 2 MiB of requested cell storage, with at most one worker per
/// thread in the largest pool used. Drop the aligner to release this cache.
///
/// Streams stop after 1,024 queries or reaching 1 MiB of query bytes.
/// The check follows each whole record, so one record can exceed the target.
/// Empty queries count toward the record limit. Input capacities, the graph,
/// scratch and owned results (including all walks) are separate.
pub struct Aligner {
    scoring: Scoring,
    first: Mutex<Engine>,
    others: Vec<Mutex<Engine>>,
    records: usize,
    bytes: usize,
}

impl Aligner {
    /// Validate the prices before consuming any queries. Overlap query
    /// limits are checked separately at each input position.
    pub fn new(scoring: Scoring) -> Result<Self, super::Error> {
        Ok(Self {
            scoring,
            first: Mutex::new(Engine::new(scoring)?),
            others: Vec::new(),
            records: 1024,
            bytes: 1 << 20,
        })
    }

    /// Set the record limit and input byte target for the two iterators.
    pub fn set_batch_limits(&mut self, records: NonZeroUsize, bytes: NonZeroUsize) {
        self.records = records.get();
        self.bytes = bytes.get();
    }

    /// Score a caller-bounded slice in full, without traceback.
    pub fn score_batch(&mut self, queries: &[impl Query], dag: &Dag) -> Vec<Slot<usize>> {
        self.compute(queries, dag, Engine::score)
    }

    /// Align a caller-bounded slice in full. A global placement starts at
    /// the source and ends after the last consumed byte or at the source.
    pub fn align_batch(&mut self, queries: &[impl Query], dag: &Dag) -> Vec<Slot<Placement>> {
        self.compute(queries, dag, Engine::align)
    }

    /// Lazily score queries against a shared target. Never constructs paths.
    pub fn scores_against<Q: Query>(
        &mut self,
        queries: impl IntoIterator<Item = Q>,
        dag: &Dag,
    ) -> impl Iterator<Item = Slot<usize>> {
        self.stream(queries, dag, Engine::score)
    }

    /// Lazily align queries. The returned placements own their walks and edits.
    pub fn alignments_against<Q: Query>(
        &mut self,
        queries: impl IntoIterator<Item = Q>,
        dag: &Dag,
    ) -> impl Iterator<Item = Slot<Placement>> {
        self.stream(queries, dag, Engine::align)
    }

    fn stream<Q: Query, T: Send>(
        &mut self,
        queries: impl IntoIterator<Item = Q>,
        dag: &Dag,
        op: impl Fn(&mut Engine, &[u8], &Dag, Option<usize>) -> T + Copy + Sync,
    ) -> impl Iterator<Item = T> {
        let mut source = queries.into_iter().fuse();
        let mut inputs = Vec::new();
        let mut results = Vec::new().into_iter();
        std::iter::from_fn(move || {
            if let Some(answer) = results.next() {
                return Some(answer);
            }
            let mut bytes = 0usize;
            for q in source.by_ref().take(self.records) {
                bytes = bytes.saturating_add(q.request(self.scoring.bound).0.len());
                inputs.push(q);
                if bytes >= self.bytes {
                    break;
                }
            }
            if inputs.is_empty() {
                return None;
            }
            results = self.compute(&inputs, dag, op).into_iter();
            inputs.clear();
            results.next()
        })
    }

    fn compute<T: Send>(
        &mut self,
        queries: &[impl Query],
        dag: &Dag,
        op: impl Fn(&mut Engine, &[u8], &Dag, Option<usize>) -> T + Copy + Sync,
    ) -> Vec<T> {
        let shared = self.scoring.bound;
        if queries.len() <= 1 || rayon::current_num_threads() == 1 {
            let worker = self.first.get_mut().unwrap();
            return queries
                .iter()
                .map(|q| {
                    let (q, bound) = q.request(shared);
                    op(worker, q, dag, bound)
                })
                .collect();
        }
        // Index by Rayon worker, never by job, graph, query or pool identity.
        // Only native computation can run under that worker's lock.
        let extra = rayon::current_num_threads() - 1;
        if self.others.len() < extra {
            self.others.resize_with(extra, || {
                Mutex::new(Engine::new(self.scoring).expect("validated scoring"))
            });
        }
        queries
            .par_iter()
            .map(|q| {
                let (q, bound) = q.request(shared);
                let worker = match rayon::current_thread_index().unwrap_or(0) {
                    0 => &self.first,
                    i => &self.others[i - 1],
                };
                op(&mut worker.lock().unwrap(), q, dag, bound)
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{graph::adaptive, poa::Graph};

    #[test]
    fn retry_and_fresh_dispatch_on_the_same_worker() {
        let g = Graph::from_read(&[1; 512]).unwrap();
        let mut a = Aligner::new(Scoring::default()).unwrap();
        for (q, expected, engine) in [
            (&[2u8; 512][..], 1024, adaptive::Engine::Strips),
            (&[1; 512][..], 0, adaptive::Engine::Wave),
            (&[1; 5][..], 512, adaptive::Engine::Wide),
        ] {
            assert_eq!(a.score_batch(&[q], g.dag()), [Ok(Some(expected))]);
            let Solver::One(worker) = &mut a.first.get_mut().unwrap().solver else {
                unreachable!()
            };
            assert_eq!(worker.control.last.engine, Some(engine));
            if engine == adaptive::Engine::Strips {
                assert!(matches!(worker.control.last.wave, Some(Err(_))));
            }
            if engine == adaptive::Engine::Wide {
                assert_eq!(worker.wide_len(), 2 * g.dag().width());
            }
        }
    }

    #[test]
    #[cfg(not(target_family = "wasm"))]
    fn retain_by_worker_index_across_different_pools() {
        let g = Graph::from_read(&[1; 127]).unwrap();
        let mut a = Aligner::new(Scoring::default()).unwrap();
        let mut largest = 1;
        for n in [1, 3, 2, 4, 1, 3] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .unwrap();
            let scores = pool.install(|| a.score_batch(&[[2u8; 128]; 24], g.dag()));
            assert_eq!(scores, [Ok(Some(260)); 24]);
            largest = largest.max(n);
            assert_eq!(a.others.len() + 1, largest);
            for mutex in std::iter::once(&mut a.first).chain(&mut a.others) {
                let Solver::One(worker) = &mut mutex.get_mut().unwrap().solver else {
                    unreachable!()
                };
                let (wide, packed) = worker.capacities();
                assert!(wide == 0 || packed == 0);
                assert!(wide * size_of::<super::super::Cell>() + packed * 6 <= 2 << 20);
            }
        }
    }
}
