//! Explicit maximum overhangs on the two axes of one graph spelling.

use super::{Aligner, Dag, Error, Placement, TwoPieceAligner};
use std::fmt;

/// Maximum uncharged bytes at the four ends of a graph overlap.
///
/// Limits are independent. Both query limits must fit the query length.
/// Graph limits apply to the chosen complete path and may exceed even
/// the longest path. `usize::MAX` makes a graph flank unrestricted.
/// The default (all zero) requires a global alignment.
///
/// At least one range must **start** at the beginning of its input,
/// and at least one must **end** at the end of its input. These can
/// be different inputs. Freeing an entire query prefix and an entire
/// graph suffix, for example, allows a zero-cost empty overlap. To
/// require query coverage, keep the sum of the two query limits less
/// than the query length. Graph coverage requires the analogous bound
/// on every eligible spelling.
///
/// See [`Aligner::align_overlap`] and [`TwoPieceAligner::align_overlap`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FreeEnds {
    /// Maximum free bytes before the charged query range.
    pub query_prefix: usize,
    /// Maximum free bytes after the charged query range.
    pub query_suffix: usize,
    /// Maximum free graph bytes through the start cut.
    pub graph_prefix: usize,
    /// Maximum free graph bytes after the end cut.
    pub graph_suffix: usize,
}

/// A rejected overlap request. Cost-limit misses are returned as `Ok(None)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OverlapError {
    /// A query allowance exceeds the query length.
    InvalidFreeEnds,
    /// The underlying graph operation failed.
    Alignment(Error),
}

impl From<Error> for OverlapError {
    fn from(error: Error) -> Self { Self::Alignment(error) }
}

impl fmt::Display for OverlapError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidFreeEnds => f.write_str("a free query end exceeds the query length"),
            Self::Alignment(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for OverlapError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::InvalidFreeEnds => None,
            Self::Alignment(e) => Some(e),
        }
    }
}

macro_rules! overlaps {
    ($aligner:ty) => { impl $aligner {
    /// Minimum overlap cost without constructing a path.
    /// See [`Self::align_overlap`] for the boundary rules.
    ///
    /// # Errors
    /// Returns [`OverlapError`] for an invalid query limit, insufficient
    /// storage or a minimum cost above `usize::MAX`.
    pub fn score_overlap(
        &mut self, query: &[u8], dag: &Dag, free: FreeEnds,
    ) -> Result<usize, OverlapError> {
        self.score_overlap_at_most(query, dag, free, usize::MAX)?
            .ok_or(Error::ScoreOverflow.into())
    }

    /// As [`Self::score_overlap`], with inclusive maximum cost `k`.
    /// A higher cost, including overflow, returns `Ok(None)`.
    ///
    /// # Errors
    /// Returns [`OverlapError`] for an invalid query limit or insufficient storage.
    pub fn score_overlap_at_most(
        &mut self, query: &[u8], dag: &Dag, free: FreeEnds, k: usize,
    ) -> Result<Option<usize>, OverlapError> {
        Ok(self.core.overlap(query, dag, free, k, false)?.map(|answer| answer.score))
    }

    /// Align two ranges on one complete graph path under [`FreeEnds`].
    /// The walk, query range and CIGAR omit the permitted overhangs.
    /// Empty ranges are legal. Each end must reach at least one input
    /// boundary. A shared internal match alone need not be an overlap.
    ///
    /// On a cost tie choose the smallest stable graph end ID, then the
    /// earliest query end. Trace back as in [`Self::align`], stopping at
    /// a legal free start before considering a paid step.
    ///
    /// ```
    /// use bitfront::{graph::{Aligner, FreeEnds, OverlapError}, poa::Graph};
    /// let graph = Graph::from_read(b"ACGTAA")?;
    /// let free = FreeEnds { query_prefix: 2, graph_suffix: 2, ..FreeEnds::default() };
    /// let mut a = Aligner::new(2, 3, 1)?;
    /// let hit = a.align_overlap(b"TTACGT", graph.dag(), free)?;
    /// assert_eq!(hit.alignment.query, 2..6);
    /// assert_eq!((hit.start, hit.end, hit.alignment.score), (0, 4, 0));
    /// # Ok::<(), OverlapError>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`OverlapError`] for an invalid query limit, insufficient
    /// storage or a minimum cost above `usize::MAX`.
    pub fn align_overlap(
        &mut self, query: &[u8], dag: &Dag, free: FreeEnds,
    ) -> Result<Placement, OverlapError> {
        self.align_overlap_at_most(query, dag, free, usize::MAX)?
            .ok_or(Error::ScoreOverflow.into())
    }

    /// As [`Self::align_overlap`], with inclusive maximum cost `k`.
    /// A higher cost, including overflow, returns `Ok(None)`.
    ///
    /// # Errors
    /// Returns [`OverlapError`] for an invalid query limit or insufficient storage.
    pub fn align_overlap_at_most(
        &mut self, query: &[u8], dag: &Dag, free: FreeEnds, k: usize,
    ) -> Result<Option<Placement>, OverlapError> {
        Ok(self.core.overlap(query, dag, free, k, true)?.and_then(|answer| answer.hit))
    }
    }};
}

overlaps!(Aligner);
overlaps!(TwoPieceAligner);
