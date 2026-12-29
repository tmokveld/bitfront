//! Exact alignment of a whole query to a byte-labelled DAG.
//!
//! [Global alignment](Aligner::align) minimizes cost over every complete
//! path from [`SOURCE`] to [`SINK`]. [Prefix alignment](Aligner::align_prefix)
//! can stop anywhere on such a path. [Infix alignment](Aligner::align_infix)
//! can also start anywhere on it. Paths may recombine branches,
//! including in a [`crate::poa::Graph`]. All 256 bytes compare literally.
//! Matches are free. [`Aligner`] charges `open + n * extend` per gap of
//! length `n > 0`. [`TwoPieceAligner`] takes the cheaper of two such
//! prices for each whole gap in a global alignment.
//!
//! Prepare once, then reuse the [`Aligner`] on this or another [`Dag`].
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
mod dag;
mod placement;
mod pieces;
mod restrict;
mod scalar;
mod strip;
mod trace;
mod wave;

#[cfg(test)]
pub(crate) mod tests;

pub use dag::Dag;
pub(crate) use dag::reserved;
pub use pieces::TwoPieceAligner;
pub use placement::Placement;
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
    /// Mismatch or gap extension costs zero.
    InvalidPenalties,
    /// Dimensions, IDs, counts or required buffers cannot be accommodated.
    InputTooLong,
    /// The unbounded optimum exceeds `usize::MAX`.
    ScoreOverflow,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidGraph => "invalid graph topology or vertex identifier",
            Self::InvalidPenalties => "mismatch and gap-extension penalties must be positive",
            Self::InputTooLong => "graph dimensions, counts or buffers exceed available limits",
            Self::ScoreOverflow => "alignment cost exceeds usize::MAX",
        })
    }
}

impl std::error::Error for Error {}

impl From<TryReserveError> for Error {
    fn from(_: TryReserveError) -> Self { Self::InputTooLong }
}

/// The whole query aligned to an ordered walk of byte IDs. Match,
/// mismatch and deletion each consume a node. Insertion consumes none.
#[derive(Debug, PartialEq, Eq)]
pub struct Alignment {
    /// Cost of aligning the query to this walk.
    pub score: usize,
    /// Half-open range `0..query.len()`.
    pub query: Range<usize>,
    /// Stable byte IDs in forward order, including deletions.
    /// The unlabelled source and sink are omitted.
    pub walk: Vec<usize>,
    /// Coalesced edits in forward order. See [`crate::Cigar::from_runs`].
    pub runs: Vec<Run>,
}

/// Single-piece affine penalties and reusable scratch, independent of the graph.
///
/// With `m` query bytes, `V` byte vertices and `E` edges, the current solver
/// takes O((m + 1)(V + E)) time. Scores use O(V + 1) space. Traceback uses
/// O((V + 1)(1 + √m)) working space plus the owned result. Larger problems
/// recompute from checkpoints. The worker retains up to 2 MiB of requested
/// cell storage between calls. Temporary and returned buffers are separate.
/// Reuse is valid after hits, misses and errors.
pub struct Aligner {
    prices: Prices,
    control: adaptive::Control,
    // Only one representation can own an allocation between calls.
    scratch: Vec<Cell>,
    packed: Vec<[u16; 3]>,
}

impl Aligner {
    /// Free matches and a cost of `open + n * extend` per nonempty gap.
    ///
    /// # Errors
    /// Returns [`Error::InvalidPenalties`] for zero mismatch or extension.
    pub fn new(mismatch: usize, open: usize, extend: usize) -> Result<Self, Error> {
        let prices = Prices::new(mismatch, [crate::affine::Gap { open, extend }])?;
        Ok(Self { prices, control: adaptive::Control::default(), scratch: Vec::new(), packed: Vec::new() })
    }

    fn wide(&mut self) -> &mut Vec<Cell> {
        self.packed = Vec::new();
        &mut self.scratch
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
        if let std::ops::ControlFlow::Break(answer) = self.global::<false>(dag, query, k) {
            return Ok(answer.map(|a| a.score));
        }
        self.prices.score(Ends::Global, query, dag, k, self.wide())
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
        if let std::ops::ControlFlow::Break(answer) = self.global::<true>(dag, query, k) {
            return Ok(answer.and_then(|a| a.hit));
        }
        let stride = trace::spacing::<1>(query.len(), dag.width());
        self.prices.align(query, dag, k, self.wide(), stride)
    }
}

#[cfg(test)]
impl Aligner {
    pub(crate) fn with_stride(
        &mut self, query: &[u8], dag: &Dag, stride: usize,
    ) -> Result<Alignment, Error> {
        self.prices.align(query, dag, usize::MAX, self.wide(), stride)?
            .ok_or(Error::ScoreOverflow)
    }
}
