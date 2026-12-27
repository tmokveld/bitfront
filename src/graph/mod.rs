//! Exact global alignment to any complete path through a byte-labelled DAG.
//!
//! Keep stable IDs in inputs and results. Topological ranks belong only to the
//! prepared graph. The graph owns its storage and never borrows worker scratch.

use crate::Run;
use std::{collections::TryReserveError, ops::Range};

mod dag;
mod scalar;
mod trace;

#[cfg(test)]
pub(crate) mod tests;

pub(crate) use dag::{Dag, reserved};
use scalar::{Cell, Prices};

/// Unlabelled endpoints. All other IDs are available for arbitrary bytes.
pub(crate) const SOURCE: usize = 0;
pub(crate) const SINK: usize = usize::MAX;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Error {
    InvalidGraph,
    InvalidPenalties,
    /// Dimensions or required storage cannot be accommodated.
    InputTooLong,
    /// The unbounded optimum exceeds usize::MAX.
    ScoreOverflow,
}

impl From<TryReserveError> for Error {
    fn from(_: TryReserveError) -> Self { Self::InputTooLong }
}

/// The whole query aligned to an ordered walk of byte IDs. Match,
/// mismatch and deletion each consume a node. Insertion consumes none.
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct Alignment {
    pub(crate) score: usize,
    pub(crate) query: Range<usize>,
    pub(crate) walk: Vec<usize>,
    pub(crate) runs: Vec<Run>,
}

/// Single-piece affine penalties and reusable storage, independent of the graph.
pub(crate) struct Aligner {
    prices: Prices,
    scratch: Vec<Cell>,
}

impl Aligner {
    /// Free matches and a cost of open + n * extend per nonempty gap.
    pub(crate) fn new(mismatch: usize, open: usize, extend: usize) -> Result<Self, Error> {
        if mismatch == 0 || extend == 0 { return Err(Error::InvalidPenalties); }
        let prices = Prices {
            mismatch: mismatch as u128,
            first: open as u128 + extend as u128,
            extend: extend as u128,
        };
        Ok(Self { prices, scratch: Vec::new() })
    }

    pub(crate) fn score(&mut self, query: &[u8], dag: &Dag) -> Result<usize, Error> {
        self.score_at_most(query, dag, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// Return None only when every complete alignment costs more than k.
    pub(crate) fn score_at_most(
        &mut self, query: &[u8], dag: &Dag, k: usize,
    ) -> Result<Option<usize>, Error> {
        self.prices.score(query, dag, k, &mut self.scratch)
    }

    /// On ties take the lowest terminal ID. Walking backwards, prefer a
    /// pair, then deletion, then insertion. Extend before opening a gap.
    /// For otherwise tied graph steps take the lowest predecessor ID.
    pub(crate) fn align(&mut self, query: &[u8], dag: &Dag) -> Result<Alignment, Error> {
        self.align_at_most(query, dag, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// A successful inclusive bound preserves the entire chosen path.
    /// Keep full history for small requests and refill from checkpoints
    /// for large ones. Neither a cutoff nor prior capacity chooses the stride.
    pub(crate) fn align_at_most(
        &mut self, query: &[u8], dag: &Dag, k: usize,
    ) -> Result<Option<Alignment>, Error> {
        let stride = trace::spacing(query.len(), dag.width());
        self.prices.align(query, dag, k, &mut self.scratch, stride)
    }
}

#[cfg(test)]
impl Aligner {
    pub(crate) fn with_stride(
        &mut self, query: &[u8], dag: &Dag, stride: usize,
    ) -> Result<Alignment, Error> {
        self.prices.align(query, dag, usize::MAX, &mut self.scratch, stride)?
            .ok_or(Error::ScoreOverflow)
    }
}
