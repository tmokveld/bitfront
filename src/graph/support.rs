//! Count independent read placements on a fixed graph.
//!
//! Each input contributes at most one canonical walk. Equal optima can
//! bias canonical counts. Choose [`Filter::ExcludeStrandTies`] to omit
//! reads with equal scores in both orientations. Counts are separate
//! from [progressive support](crate::poa) and never change the target.
//!
//! ```
//! use bitfront::graph::{StrandPolicy::Both, batch::{Aligner, Scoring},
//!     support::{Support, Filter}, io::Target};
//! let t = Target::read_gfa(&b"S\tref\tGGAC\n"[..])?;
//! let mut a = Aligner::new(Scoring { bound: Some(0), ..Default::default() })?;
//! let mut s = Support::new(t.dag(), Both, Filter::Canonical)?;
//! s.align_stream(&mut a, ["GGAC", "GTCC", "AAAA"])?;
//! assert_eq!(s.totals().accepted, 2);
//! assert_eq!(s.totals().misses, 1);
//! assert!(s.vertices().all(|v| v.matches == 2));
//! assert!(s.edges().all(|e| e.traversals == 2));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use super::{
    Dag, Placement, Strand, StrandError, StrandEvidence, StrandPlacement, StrandPolicy,
    StrandScore,
    batch::{Aligner, Query},
    io::{self, replay},
    strand::complement,
};
use std::{fmt, ops::Deref};
mod table;
use table::Table;

/// Which paired hits can contribute to the counters.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Filter {
    /// Count the deterministic winner, including ties. No evidence needed.
    Canonical,
    /// Consider both orientations and exclude a tied winner.
    ExcludeStrandTies,
}

/// Disjoint input categories and traversal totals. Tie counts are
/// diagnostics and can include unpaired hits.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Totals {
    /// Number of successfully processed inputs.
    pub reads: u64,
    /// Paired hits passing the filter.
    pub accepted: u64,
    /// No qualifying placement.
    pub misses: u64,
    /// Qualifying placements with no match or mismatch, before filtering.
    pub unpaired: u64,
    /// Paired hits omitted by the selected filter.
    pub excluded: u64,
    /// Charged vertices on accepted walks, including deletions.
    pub visits: u64,
    /// Adjacent pairs of charged vertices on accepted walks.
    pub traversals: u64,
    /// Hits tied across orientations, only for a filter testing that tie.
    pub strand_ties: Option<u64>,
}

/// Visits to one real graph byte. Deletions make no base observation.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Vertex {
    /// Stable byte ID.
    pub id: usize,
    /// Equal paired bytes.
    pub matches: u64,
    /// Unequal paired bytes.
    pub mismatches: u64,
    /// Traversals without a query byte.
    pub deletions: u64,
}

/// Visits to one directed edge in the forward graph.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Edge {
    /// Stable first byte ID.
    pub from: usize,
    /// Stable next byte ID.
    pub to: usize,
    /// Times both endpoints occurred consecutively on an accepted walk.
    pub traversals: u64,
}

/// A rejected observation leaves all counters unchanged.
#[derive(Debug)]
pub enum Error {
    /// Required comparison missing or unavailable for this strand policy.
    MissingEvidence,
    /// Incompatible graph, policy or result.
    Incompatible,
    /// A caller-supplied placement failed structural replay.
    Replay(io::Error),
    /// The query could not be aligned on all requested strands.
    Alignment(StrandError),
    /// Counter or table size limit, including failed reservations.
    Overflow,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingEvidence => f.write_str("support filter requires comparison evidence"),
            Self::Incompatible => {
                f.write_str("incompatible graph, support policy or placement evidence")
            }
            Self::Replay(e) => e.fmt(f),
            Self::Alignment(e) => e.fmt(f),
            Self::Overflow => {
                f.write_str("graph support counters or storage exceed available limits")
            }
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Alignment(e) => Some(e),
            Self::Replay(e) => Some(e),
            _ => None,
        }
    }
}

/// Failure in a batch or stream. All preceding updates remain in the table.
#[derive(Debug)]
pub struct ReadError {
    /// Zero-based index within this input, independent of prior calls.
    pub index: u64,
    /// Failure at that input.
    pub error: Error,
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "query {}: {}", self.index, self.error)
    }
}

impl std::error::Error for ReadError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.error)
    }
}

/// Reusable counters bound to one immutable DAG, orientation policy and filter.
/// Pass `&Dag` or an owner such as `Arc<Dag>` that always dereferences to
/// the same graph. No graph copy or table per alignment worker. Additional
/// storage is O(V + E), independent of the number of reads and maximum ID.
///
/// Each call to [`Self::observe`] represents a new read. The caller is
/// responsible for supplying each read once. No identifiers are retained.
pub struct Support<D> {
    dag: D,
    table: Table,
}

impl<D: Deref<Target = Dag>> Support<D> {
    /// Allocate one zeroed table, including unvisited vertices and byte edges.
    pub fn new(dag: D, strands: StrandPolicy, filter: Filter) -> Result<Self, Error> {
        let table = Table::new(&dag, strands, filter)?;
        Ok(Self { dag, table })
    }

    /// The fixed target. A borrowed progressive DAG cannot change while in use.
    pub fn dag(&self) -> &Dag {
        &self.dag
    }

    /// Query orientations considered for each read.
    pub fn strands(&self) -> StrandPolicy {
        self.table.strands
    }

    /// Evidence required for a paired hit to count.
    pub fn filter(&self) -> Filter {
        self.table.filter
    }

    /// Summary, including misses and exclusions.
    pub fn totals(&self) -> Totals {
        self.table.totals
    }

    /// All real vertices in increasing stable ID order.
    pub fn vertices(&self) -> impl ExactSizeIterator<Item = Vertex> + '_ {
        self.table.vertices.iter().map(|v| v.1)
    }

    /// All byte edges in increasing `(from, to)` order, excluding endpoints.
    pub fn edges(&self) -> impl ExactSizeIterator<Item = Edge> + '_ {
        self.table.edges.iter().copied()
    }

    /// Reset the counts without rebuilding the table.
    pub fn clear(&mut self) {
        self.table.clear();
    }

    /// Combine disjoint read sets counted on the very same DAG instance
    /// with the same policies. Reject an incompatible or overflowing merge
    /// before changing any count.
    pub fn merge<T: Deref<Target = Dag>>(&mut self, other: &Support<T>) -> Result<(), Error> {
        if !std::ptr::eq(self.dag(), other.dag())
            || self.filter() != other.filter()
            || self.strands() != other.strands()
        {
            return Err(Error::Incompatible);
        }
        self.table.merge(&other.table)
    }

    /// Validate an ordinary forward placement or miss. Only for canonical
    /// forward counting. Supply the full original read, including free flanks.
    pub fn observe_forward(&mut self, query: &[u8], hit: Option<&Placement>) -> Result<(), Error> {
        if self.strands() != StrandPolicy::Forward {
            return Err(Error::Incompatible);
        }
        if let Some(p) = hit {
            let slice = query
                .get(p.alignment.query.clone())
                .ok_or(Error::Replay(io::Error::Alignment("invalid query range")))?;
            self.check::<false>(query.len(), slice, p)?;
        }
        self.table.record(hit, None)
    }

    /// Count an existing winner or miss without solving again. Provide
    /// the full original read and the evidence from this same request
    /// when filtering. Checks the policy, score/strand agreement and the
    /// same ranges, labels, walk and edits as GAF replay. Structural replay
    /// cannot certify optimality, the original cutoff or the read's origin.
    pub fn observe(
        &mut self,
        query: &[u8],
        hit: Option<&StrandPlacement>,
        evidence: Option<StrandEvidence>,
    ) -> Result<(), Error> {
        if let Some(e) = evidence
            && (e.policy() != self.strands()
                || e.winner()
                    != hit.map(|p| StrandScore {
                        score: p.score(),
                        strand: p.strand,
                    }))
        {
            return Err(Error::Incompatible);
        }
        if self.strands() != StrandPolicy::Forward
            && !hit.is_some_and(|h| h.strand == Strand::Reverse)
            && let Some(index) = query.iter().position(|&b| complement(b) == 0)
        {
            return Err(Error::Alignment(StrandError::InvalidDna {
                index,
                byte: query[index],
            }));
        }
        if let Some(p) = hit {
            match (self.strands(), p.strand) {
                (StrandPolicy::Reverse, Strand::Forward)
                | (StrandPolicy::Forward, Strand::Reverse) => return Err(Error::Incompatible),
                _ => {}
            }
            let slice = p.checked_slice(query).map_err(Error::Replay)?;
            match p.strand {
                Strand::Forward => self.check::<false>(query.len(), slice, &p.oriented)?,
                Strand::Reverse => self.check::<true>(query.len(), slice, &p.oriented)?,
            }
        }
        self.table.record(hit.map(|h| &h.oriented), evidence)
    }

    fn check<const REVERSE: bool>(
        &self,
        len: usize,
        slice: &[u8],
        p: &Placement,
    ) -> Result<(), Error> {
        replay::lengths(len, slice, p).map_err(Error::Replay)?;
        replay::walk::<REVERSE>(&self.dag, slice, p, |_, id| self.table.rank(id))
            .map_err(Error::Replay)
    }

    /// Align and count one query, reusing the caller's worker. Solver
    /// results go directly into the counters without an extra replay.
    pub fn align(&mut self, worker: &mut Aligner, query: impl Query) -> Result<(), Error> {
        let mut view = worker.strands(self.strands());
        let (hit, evidence) = match self.filter() {
            Filter::Canonical => (
                view.align(query, &self.dag).map_err(Error::Alignment)?,
                None,
            ),
            Filter::ExcludeStrandTies => {
                let (hit, e) = view
                    .evidence()
                    .align(query, &self.dag)
                    .map_err(Error::Alignment)?
                    .into_parts();
                (hit, Some(e))
            }
        };
        self.table
            .record(hit.as_ref().map(|h| &h.oriented), evidence)
    }

    /// Align a slice with the same bounded storage and prefix-on-error
    /// semantics as [`Self::align_stream`].
    pub fn align_batch<Q: Query>(
        &mut self,
        worker: &mut Aligner,
        queries: &[Q],
    ) -> Result<(), ReadError> {
        struct Borrowed<'a, Q>(&'a Q);
        impl<Q: Query> Query for Borrowed<'_, Q> {
            fn request(&self, k: Option<usize>) -> (&[u8], Option<usize>) {
                self.0.request(k)
            }
        }
        self.align_stream(worker, queries.iter().map(Borrowed))
    }

    /// Consume a stream once with the worker's count, byte and placement
    /// limits. A failure returns its index after counting the valid prefix.
    /// No input or placement is retained after return.
    pub fn align_stream<Q: Query>(
        &mut self,
        worker: &mut Aligner,
        queries: impl IntoIterator<Item = Q>,
    ) -> Result<(), ReadError> {
        let view = worker.strands(self.strands());
        let table = &mut self.table;
        match table.filter {
            Filter::Canonical => {
                table.consume(view.alignments_against(queries, &self.dag), |p| (p, None))
            }
            Filter::ExcludeStrandTies => table.consume(
                view.evidence().alignments_against(queries, &self.dag),
                |p| {
                    let (hit, e) = p.into_parts();
                    (hit, Some(e))
                },
            ),
        }
    }
}
