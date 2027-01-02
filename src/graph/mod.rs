//! Exact alignment to one path through a byte-labelled DAG.
//!
//! | Objective | Query | Graph spelling | Best score |
//! | --- | --- | --- | --- |
//! | [Global](Aligner::align) | All | All | Lowest cost |
//! | [Prefix](Aligner::align_prefix) | All | From the source to any cut | Lowest cost |
//! | [Infix](Aligner::align_infix) | All | Any interval | Lowest cost |
//! | [Overlap](Aligner::align_overlap) | Bounded flanks | Bounded flanks on the same path | Lowest cost |
//! | [Local](LocalAligner::align) | Any interval | Any interval | Highest similarity |
//!
//! [`Aligner`] and [`TwoPieceAligner`] give free matches and charge
//! a mismatch or a gap. For overlap supply [`FreeEnds`]. At least one
//! input starts at its beginning and at least one reaches its end.
//! [`LocalAligner`] rewards matches and subtracts penalties. Any
//! nonempty gap costs `open + n * extend` for its length `n`. With two
//! prices the cheaper formula applies to the entire run, through joins.
//!
//! Use [`DagBuilder`] to connect sequences or [`Dag::new`] for explicit
//! byte IDs and edges. Borrow [`crate::poa::Graph::dag`] or keep its
//! [snapshot](crate::poa::Graph::snapshot). Any legal combination of
//! branches can win. All 256 bytes compare literally.
//!
//! A global [`Alignment`] includes every consumed vertex ID. A
//! [`Placement`] in the other modes also names the two cuts. The walk,
//! half-open query range and edits exclude free flanks. Score calls
//! avoid traceback. Append `_at_most` to set an inclusive maximum
//! cost or `_at_least` for an inclusive minimum similarity.
//!
//! Use [`batch::Aligner`] for ordered, parallel queries against one fixed DAG.
//! For scalar or batched DNA strand selection, call [`batch::Aligner::strands`]
//! with a [`StrandPolicy`]. Only the query can be reverse-complemented.
//!
//! # Automatic alignment
//!
//! Global, prefix and infix calls can use a wavefront on long queries
//! and sparsely branching graphs. The wavefront follows matches along
//! chains and carries open gaps through joins. It processes costs in
//! increasing order, including all ties at the winning cost. Score calls
//! keep only the active reaches. Traceback uses the first cost to reach
//! each required position to recover the same walk as dynamic programming.
//!
//! The wavefront first computes how many bytes can follow each cut.
//! If even the longest continuation is too short, the query needs
//! insertions. For infix alignment, the trial skips a start only if those
//! insertions alone would exceed its budget. Equality stays eligible.
//! At a jump between chains, the trial checks the price of any
//! unavoidable insertions after consuming the first byte of the
//! next chain. When it checks inside a chain, it also credits any
//! insertion already open on its own gap line.
//! It also uses those lengths and the smaller of the caller's cutoff
//! and its trial limit to size the diagonal tables.
//!
//! The worker can also start directly with SIMD strips. If a wavefront
//! exceeds its trial budget, the worker drops it and starts dynamic
//! programming with the original cutoff. A lower trial price allows
//! narrower lanes or fewer vertices. For long global alignments with
//! one gap line, prices on the previous strip can narrow the next one.
//! A wider trial starts again from the initial row.
//!
//! For a whole query inside a much larger graph, a complete word scan
//! can bound all placements within the trial price, including ties.
//! A separate sample of words can suggest skipping a narrow retry
//! after a wavefront. Neither a failed trial nor a missing word alone
//! can reject an alignment.
//!
//! Overlap and local calls use full-width dynamic programming. They
//! can start or stop on earlier rows, so they skip the whole-query
//! bounds. Packed strips process 64 query bytes together. Wide scalar
//! rows cover unsupported prices and inconclusive trials. A bounded
//! call returns `Ok(None)` only for a proven miss. A local similarity
//! above `usize::MAX` always gives [`Error::ScoreOverflow`]. An unbounded
//! cost above it gives the same error, while any cost cutoff misses.
//! Overlap reports [`OverlapError`] for an invalid query allowance or
//! an underlying alignment error. Required storage failures give
//! [`Error::InputTooLong`].
//!
//! ```
//! use bitfront::graph::{Aligner, Dag, SINK, SOURCE};
//! // The two complete spellings are AC and C.
//! let dag = Dag::new(&[(9, b'C'), (7, b'A')], &[
//!     (SOURCE, 7), (7, 9), (SOURCE, 9), (9, SINK),
//! ])?;
//! let mut a = Aligner::new(2, 5, 1)?;
//! assert_eq!(a.score(b"C", &dag)?, 0);
//! assert_eq!(a.score_at_most(b"AT", &dag, 1)?, None);
//! let hit = a.align_at_most(b"AT", &dag, 2)?.unwrap();
//! assert_eq!((hit.score, hit.walk), (2, vec![7, 9]));
//! # Ok::<(), bitfront::graph::Error>(())
//! ```

use crate::Run;
use std::{collections::TryReserveError, fmt, ops::Range};

mod adaptive;
mod alternative;
pub mod batch;
mod builder;
mod clipped;
mod dag;
mod evidence;
pub mod io;
mod local;
mod overlap;
mod placement;
mod pieces;
mod restrict;
mod scalar;
mod strand;
mod strip;
pub mod support;
mod trace;
mod walks;
mod wave;

#[cfg(test)]
pub(crate) mod tests;

pub use builder::{BuildError, DagBuilder, Segment};
pub use dag::Dag;
pub use evidence::{Selection, StrandEvidence, StrandOutcome};
pub use walks::{WalkEvidence, WalkOutcome, WalkResult};
pub(crate) use dag::reserved;
pub use local::LocalAligner;
pub use overlap::{FreeEnds, OverlapError};
pub use pieces::TwoPieceAligner;
pub use placement::{Cut, Placement};
pub use crate::search::Strand;
pub use strand::{StrandError, StrandPlacement, StrandPolicy, StrandScore};
use placement::Ends;
use scalar::{Cell, Prices};

/// Stable ID of the unlabelled start of every path.
pub const SOURCE: usize = 0;
/// Stable ID of the unlabelled end of every path.
pub const SINK: usize = usize::MAX;

/// Graph preparation, alignment or progressive construction failed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    /// The vertices or edges do not form a valid graph.
    InvalidGraph,
    /// The mismatch cost, gap extension or local match reward is zero.
    InvalidPenalties,
    /// Dimensions, IDs, counts or required buffers cannot be accommodated.
    InputTooLong,
    /// The requested cost or maximum similarity exceeds `usize::MAX`.
    ScoreOverflow,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidGraph => "invalid graph topology or vertex identifier",
            Self::InvalidPenalties => "mismatch and gap-extension penalties and any local reward must be positive",
            Self::InputTooLong => "graph dimensions, counts or buffers exceed available limits",
            Self::ScoreOverflow => "alignment score exceeds usize::MAX",
        })
    }
}

impl std::error::Error for Error {}

impl From<TryReserveError> for Error {
    fn from(_: TryReserveError) -> Self { Self::InputTooLong }
}

/// A query range aligned to an ordered walk of byte IDs. Match,
/// mismatch and deletion each consume a node. Insertion consumes none.
#[derive(Debug, PartialEq, Eq)]
pub struct Alignment {
    /// Minimum cost, or maximum similarity for [local alignment](LocalAligner).
    pub score: usize,
    /// Half-open range of charged query bytes. Only overlap and local
    /// alignment can omit query flanks.
    pub query: Range<usize>,
    /// Stable byte IDs in forward order, including deletions.
    /// The unlabelled source and sink are omitted.
    pub walk: Vec<usize>,
    /// Coalesced edits in forward order. See [`crate::Cigar::from_runs`].
    pub runs: Vec<Run>,
}

impl Alignment {
    /// Format the edits against the charged walk, including deleted nodes.
    /// The CIGAR records lengths and operations. Keep the walk for graph IDs.
    pub fn cigar(&self, format: crate::CigarFormat) -> crate::Cigar<'_> {
        crate::Cigar::from_runs(&self.runs, format)
    }
}

/// Single-piece affine penalties and reusable scratch, independent of the graph.
///
/// With `m` query bytes, `V` byte vertices and `E` edges, worst-case time
/// is O((m + 1)(V + E)). Dynamic programming uses O(V + 1) working space
/// for scores and O((V + 1)(1 + √m)) for traceback plus the owned result.
/// Larger traces recompute from checkpoints.
///
/// Preparing a wavefront trial takes O(V + E) time and temporary space.
/// This includes a reverse pass over compacted segments. Overlap uses
/// shortest flank lengths in O(V + E) time and O(V + 1) temporary space.
/// The worker tries a wavefront only on graphs with E = O(V + 1).
/// The queue, diagonal tables and optional trace records have fixed caps.
/// The worker retains up to 2 MiB of requested cell storage between calls.
/// Temporary and returned buffers are separate. Reuse is valid after hits,
/// misses and errors.
pub struct Aligner {
    core: adaptive::Worker<1, 3>,
}

impl Aligner {
    /// Free matches and a cost of `open + n * extend` per nonempty gap.
    ///
    /// # Errors
    /// Returns [`Error::InvalidPenalties`] for zero mismatch or extension.
    pub fn new(mismatch: usize, open: usize, extend: usize) -> Result<Self, Error> {
        let prices = Prices::new(mismatch, [crate::affine::Gap { open, extend }])?;
        Ok(Self { core: adaptive::Worker::new(prices) })
    }

    /// Minimum global cost, without building a path.
    ///
    /// # Errors
    /// Returns [`Error::ScoreOverflow`] if the minimum exceeds `usize::MAX`,
    /// or [`Error::InputTooLong`] if required storage cannot be accommodated.
    pub fn score(&mut self, query: &[u8], dag: &Dag) -> Result<usize, Error> {
        self.score_at_most(query, dag, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// Minimum cost without traceback if at most `k`, inclusive. Returns
    /// `Ok(None)` if even the cheapest alignment costs more, including overflow.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if required storage cannot be accommodated.
    pub fn score_at_most(
        &mut self, query: &[u8], dag: &Dag, k: usize,
    ) -> Result<Option<usize>, Error> {
        self.core.score(Ends::Global, query, dag, k)
    }

    /// One optimal global alignment, owned independently of the graph.
    ///
    /// The current solver takes the lowest terminal ID on a tie, counting
    /// the source as zero for an empty walk. Walking backwards, prefer a
    /// pair, then deletion, then insertion. Extend before opening a gap.
    /// For otherwise tied graph steps take the lowest predecessor ID.
    /// [`crate::poa::Graph::add`] relies on this order for reproducible updates.
    ///
    /// # Errors
    /// Returns [`Error::ScoreOverflow`] if the minimum exceeds `usize::MAX`,
    /// or [`Error::InputTooLong`] if required storage cannot be accommodated.
    pub fn align(&mut self, query: &[u8], dag: &Dag) -> Result<Alignment, Error> {
        self.align_at_most(query, dag, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// As [`align`](Self::align) at an inclusive cost limit. Returns `Ok(None)`
    /// only if every alignment costs more than `k`, including overflow.
    /// A successful bound preserves the entire chosen walk and edit runs.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if required storage cannot be accommodated.
    pub fn align_at_most(
        &mut self, query: &[u8], dag: &Dag, k: usize,
    ) -> Result<Option<Alignment>, Error> {
        Ok(self.core.place(Ends::Global, query, dag, k)?.map(|p| p.alignment))
    }
}

#[cfg(test)]
impl Aligner {
    pub(crate) fn with_stride(
        &mut self, query: &[u8], dag: &Dag, stride: usize,
    ) -> Result<Alignment, Error> {
        self.core.prices.align(query, dag, usize::MAX, self.core.wide(), stride)?
            .ok_or(Error::ScoreOverflow)
    }
}
