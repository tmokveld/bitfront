//! Cut coordinates and whole-query placements with a free graph suffix.

use super::{Aligner, Alignment, Dag, Error, TwoPieceAligner};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Ends { Global, Prefix, Infix }

/// A position between graph bytes on a particular path.
/// See [`Placement::cuts`] for the two boundaries of an alignment.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Cut {
    /// Before the first byte on the path.
    Source,
    /// Immediately after the byte with this stable vertex ID.
    After(usize),
}

impl Cut {
    /// The stable ID used by [`Placement::start`] and [`Placement::end`].
    pub fn id(self) -> usize {
        match self {
            Self::Source => super::SOURCE,
            Self::After(id) => id,
        }
    }
}

/// An owned alignment between two cuts on one legal graph path.
///
/// A cut is named by the stable ID immediately **before** it, or by
/// [`SOURCE`](super::SOURCE) before the first byte. On a path with IDs
/// `[9, 3, 7]`, the prefix covering the first two bytes starts at
/// `SOURCE` and ends at `3`. The infix covering just the second byte
/// starts at `9` and ends at `3`. IDs are not offsets. Replay the charged
/// bytes with [`alignment.walk`](Alignment::walk), including deletions.
/// Use [`cuts`](Self::cuts) to distinguish the source from a byte ID.
#[derive(Debug, PartialEq, Eq)]
pub struct Placement {
    /// Cut before the charged walk. Always the source for a prefix.
    /// For a nonempty walk there is an edge from this ID to its first byte.
    pub start: usize,
    /// Cut after the last consumed graph byte, or `start` for an empty walk.
    pub end: usize,
    /// The charged query range aligned to the charged bytes of this path.
    pub alignment: Alignment,
}

impl Placement {
    /// The positions before and after the charged walk, in path order.
    /// They are equal when the alignment consumes no graph bytes.
    ///
    /// ```
    /// use bitfront::{CigarFormat, graph::{Aligner, Cut, DagBuilder}};
    /// let mut b = DagBuilder::new();
    /// let tail = b.sequence(b"CG");
    /// let head = b.sequence(b"A");
    /// b.connect(head, tail);
    /// let dag = b.build()?;
    /// let hit = Aligner::new(2, 5, 1)?.align_infix(b"C", &dag)?;
    /// assert_eq!(hit.cuts(), (Cut::After(3), Cut::After(1)));
    /// assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "1=");
    /// # Ok::<(), bitfront::graph::Error>(())
    /// ```
    pub fn cuts(&self) -> (Cut, Cut) {
        let cut = |id| if id == super::SOURCE { Cut::Source } else { Cut::After(id) };
        (cut(self.start), cut(self.end))
    }

    /// Format just the charged walk, omitting both free flanks.
    pub fn cigar(&self, format: crate::CigarFormat) -> crate::Cigar<'_> {
        self.alignment.cigar(format)
    }
}

// Share the boundary contract and the eight inherent methods.
macro_rules! placements {
    ($aligner:ty) => { impl $aligner {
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
        self.core.score(Ends::Prefix, query, dag, k)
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
        self.core.place(Ends::Prefix, query, dag, k)
    }

    /// Minimum cost against an interval of one legal path, without
    /// traceback. See [`align_infix`](Self::align_infix) for the endpoints.
    ///
    /// # Errors
    /// Returns [`Error::ScoreOverflow`] if the optimum exceeds `usize::MAX`,
    /// or [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn score_infix(&mut self, query: &[u8], dag: &Dag) -> Result<usize, Error> {
        self.score_infix_at_most(query, dag, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// As [`score_infix`](Self::score_infix), with inclusive limit `k`.
    /// Returns `Ok(None)` if the minimum exceeds `k`, including overflow.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn score_infix_at_most(
        &mut self, query: &[u8], dag: &Dag, k: usize,
    ) -> Result<Option<usize>, Error> {
        self.core.score(Ends::Infix, query, dag, k)
    }

    /// Align the whole query to a contiguous interval of a single
    /// source-to-sink path. Both graph flanks are free and omitted.
    /// Every query byte is charged as usual, including insertions at
    /// either end. An empty interval is allowed at every cut.
    ///
    /// On ties prefer the smallest end ID, then the backward choices
    /// of [`align`](Self::align), including the predecessor at the
    /// start cut. IDs need not follow path order. A winning empty
    /// interval has both cuts at the source, even for an empty query.
    ///
    /// ```
    /// use bitfront::{graph::Aligner, poa::Graph};
    /// let g = Graph::from_read(b"GACG")?;
    /// let mut a = Aligner::new(2, 5, 1)?;
    /// let hit = a.align_infix_at_most(b"AC", g.dag(), 0)?.unwrap();
    /// assert_eq!((hit.start, hit.end), (1, 3));
    /// assert_eq!(hit.alignment.walk, [2, 3]);
    /// # Ok::<(), bitfront::graph::Error>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`Error::ScoreOverflow`] if the optimum exceeds `usize::MAX`,
    /// or [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn align_infix(&mut self, query: &[u8], dag: &Dag) -> Result<Placement, Error> {
        self.align_infix_at_most(query, dag, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// As [`align_infix`](Self::align_infix), with inclusive limit `k`.
    /// Returns the same placement on a hit, or `Ok(None)` if the minimum
    /// exceeds `k`, including overflow.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn align_infix_at_most(
        &mut self, query: &[u8], dag: &Dag, k: usize,
    ) -> Result<Option<Placement>, Error> {
        self.core.place(Ends::Infix, query, dag, k)
    }
    }};
}

placements!(Aligner);
placements!(TwoPieceAligner);
