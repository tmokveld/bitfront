//! Global alignment with a choice of price for each whole gap.

use super::{Alignment, Cell, Dag, Ends, Error, Prices, trace};
use crate::affine::Gap;

/// Reusable global aligner with two affine gap penalties.
///
/// Each maximal run of insertions or deletions of length `n > 0`
/// costs the smaller of the two values `open + n * extend`. A run
/// uses one line throughout, including through graph joins. A switch
/// from insertion to deletion or vice versa starts a new run.
///
/// This worker has the same time and space bounds as [`Aligner`](super::Aligner).
/// It keeps five prices per cell and retains up to 2 MiB of requested cell
/// storage between calls. Reuse is valid after hits, misses and errors.
/// Progressive [read addition](crate::poa::Graph::add) uses one line.
///
/// ```
/// use bitfront::{affine::Gap, graph::TwoPieceAligner, poa::Graph};
/// let g = Graph::from_read(b"ACGGG")?;
/// let mut a = TwoPieceAligner::new(
///     4, Gap { open: 0, extend: 3 }, Gap { open: 4, extend: 1 },
/// )?;
/// assert_eq!(a.score(b"ACGG", g.dag())?, 3);
/// let hit = a.align_at_most(b"AC", g.dag(), 7)?.unwrap();
/// assert_eq!(hit.score, 7);
/// assert_eq!(hit.walk, [1, 2, 3, 4, 5]);
/// # Ok::<(), bitfront::graph::Error>(())
/// ```
pub struct TwoPieceAligner {
    pub(super) prices: Prices<2>,
    pub(super) scratch: Vec<Cell<2>>,
}

impl TwoPieceAligner {
    /// Use free matches and the specified mismatch and gap costs.
    /// Equal or dominated lines and zero openings are allowed.
    ///
    /// # Errors
    /// Returns [`Error::InvalidPenalties`] for zero mismatch cost or a
    /// zero extension on either line, even if the other line is cheaper.
    pub fn new(mismatch: usize, first: Gap, second: Gap) -> Result<Self, Error> {
        let prices = Prices::new(mismatch, [first, second])?;
        Ok(Self { prices, scratch: Vec::new() })
    }

    /// Minimum global cost without constructing a path.
    ///
    /// # Errors
    /// Returns [`Error::ScoreOverflow`] if the minimum exceeds `usize::MAX`,
    /// or [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn score(&mut self, query: &[u8], dag: &Dag) -> Result<usize, Error> {
        self.score_at_most(query, dag, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// As [`score`](Self::score), with inclusive limit `k`. Returns
    /// `Ok(None)` if the minimum exceeds `k`, including overflow.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn score_at_most(
        &mut self, query: &[u8], dag: &Dag, k: usize,
    ) -> Result<Option<usize>, Error> {
        self.prices.score(Ends::Global, query, dag, k, &mut self.scratch)
    }

    /// One owned alignment of the entire query to a complete graph path.
    /// Ties follow [`Aligner::align`](super::Aligner::align). All tied
    /// lines participate in those choices. Their order cannot affect
    /// the walk or runs, even when the winning line changes with length.
    ///
    /// # Errors
    /// Returns [`Error::ScoreOverflow`] if the minimum exceeds `usize::MAX`,
    /// or [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn align(&mut self, query: &[u8], dag: &Dag) -> Result<Alignment, Error> {
        self.align_at_most(query, dag, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// As [`align`](Self::align), with inclusive limit `k`. Returns the
    /// same alignment on a hit, or `Ok(None)` if the minimum exceeds
    /// `k`, including overflow.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn align_at_most(
        &mut self, query: &[u8], dag: &Dag, k: usize,
    ) -> Result<Option<Alignment>, Error> {
        let stride = trace::spacing::<2>(query.len(), dag.width());
        self.prices.align(query, dag, k, &mut self.scratch, stride)
    }
}
