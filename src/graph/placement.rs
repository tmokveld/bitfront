//! Whole-query placements with an uncharged graph suffix.

use super::{Aligner, Alignment, Dag, Error, trace};

#[derive(Clone, Copy)]
pub(super) enum Ends { Global, Prefix }

/// An owned alignment between two cuts on one legal graph path.
///
/// A cut is named by the stable ID immediately **before** it, or by
/// [`SOURCE`](super::SOURCE) before the first byte. On a path with IDs
/// `[9, 3, 7]`, the prefix covering the first two bytes starts at
/// `SOURCE` and ends at `3`. IDs are not offsets. Replay the charged
/// bytes with [`alignment.walk`](Alignment::walk), including deletions.
#[derive(Debug, PartialEq, Eq)]
pub struct Placement {
    /// Cut before the charged walk. Always the source for a prefix.
    pub start: usize,
    /// Cut after the last consumed graph byte, or `start` for an empty walk.
    pub end: usize,
    /// The entire query aligned to just the charged bytes of this path.
    pub alignment: Alignment,
}

impl Aligner {
    /// Minimum cost against a source-anchored prefix, without tracing a path.
    /// See [`align_prefix`](Self::align_prefix) for the allowed endpoints.
    ///
    /// # Errors
    /// Returns [`Error::ScoreOverflow`] if the optimum exceeds `usize::MAX`,
    /// or [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn score_prefix(&mut self, query: &[u8], dag: &Dag) -> Result<usize, Error> {
        self.score_prefix_at_most(query, dag, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// As [`score_prefix`](Self::score_prefix), with inclusive limit `k`.
    /// Returns `Ok(None)` if the minimum exceeds `k`, including overflow.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn score_prefix_at_most(
        &mut self, query: &[u8], dag: &Dag, k: usize,
    ) -> Result<Option<usize>, Error> {
        self.prices.score(Ends::Prefix, query, dag, k, &mut self.scratch)
    }

    /// Align the whole query to any prefix of a source-to-sink path.
    /// The suffix is free and absent from the walk. Leading deletions
    /// and all query insertions are charged. A zero-byte prefix is legal
    /// even without an empty complete path. An empty query selects it.
    ///
    /// On ties take the smallest end ID (source first), then use the
    /// backward choices of [`align`](Self::align).
    ///
    /// ```
    /// use bitfront::{graph::{Aligner, SOURCE}, poa::Graph};
    /// let g = Graph::from_read(b"ACGG")?;
    /// let mut a = Aligner::new(2, 5, 1)?;
    /// assert_eq!(a.score(b"AC", g.dag())?, 7);
    /// let hit = a.align_prefix(b"AC", g.dag())?;
    /// assert_eq!((hit.start, hit.end), (SOURCE, 2));
    /// assert_eq!(hit.alignment.score, 0);
    /// assert_eq!(hit.alignment.walk, [1, 2]);
    /// # Ok::<(), bitfront::graph::Error>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`Error::ScoreOverflow`] if the optimum exceeds `usize::MAX`,
    /// or [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn align_prefix(&mut self, query: &[u8], dag: &Dag) -> Result<Placement, Error> {
        self.align_prefix_at_most(query, dag, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// As [`align_prefix`](Self::align_prefix), with inclusive limit `k`.
    /// Returns the same placement on a hit, or `Ok(None)` if the minimum
    /// exceeds `k`, including overflow.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn align_prefix_at_most(
        &mut self, query: &[u8], dag: &Dag, k: usize,
    ) -> Result<Option<Placement>, Error> {
        let stride = trace::spacing(query.len(), dag.width());
        self.prices.place(Ends::Prefix, query, dag, k, &mut self.scratch, stride)
    }
}
