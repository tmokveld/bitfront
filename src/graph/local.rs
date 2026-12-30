//! Maximum similarity between ranges of the query and one graph spelling.

use super::{Dag, Error, Placement, Prices, adaptive::{Answer, Worker}};
use crate::affine::Gap;

/// Reusable local graph aligner. **Higher** similarity wins.
///
/// Matching bytes earn the reward. Mismatches and whole gaps subtract
/// penalties. A gap of length `n > 0` costs `open + n * extend`, or
/// the cheaper of two such prices with [`Self::two_piece`]. Flanks are
/// free on both inputs. Compare [`crate::local::Aligner`] for a linear
/// target and [`super::Aligner::align_infix`] to charge the whole query.
///
/// For `m` query bytes, `V` byte vertices and `E` edges the worst-case time
/// is O((m + 1)(V + E)). Scores need O(V + 1) working space. A placement
/// needs O((V + 1)(1 + √m)) plus the result. The worker retains up to
/// 2 MiB of requested cell storage across calls, including after errors.
///
/// ```
/// use bitfront::{CigarFormat, graph::LocalAligner, poa::Graph};
/// let graph = Graph::from_read(b"zABC!DEFww")?;
/// let mut a = LocalAligner::new(2, 1, 0, 2)?;
/// let hit = a.align_at_least(b"xxABCDEFy", graph.dag(), 10)?.unwrap();
/// assert_eq!(hit.alignment.score, 10);
/// assert_eq!(hit.alignment.query, 2..8);
/// assert_eq!((hit.start, hit.end), (1, 8));
/// assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "3=1D3=");
/// # Ok::<(), bitfront::graph::Error>(())
/// ```
pub struct LocalAligner {
    reward: usize,
    pub(super) core: Core,
}

pub(super) enum Core {
    One(Worker<1, 3>),
    Two(Worker<2, 5>),
}

impl LocalAligner {
    /// Set the match reward, mismatch penalty and one gap price.
    ///
    /// # Errors
    /// Returns [`Error::InvalidPenalties`] for zero reward, mismatch or extension.
    pub fn new(reward: usize, mismatch: usize, open: usize, extend: usize) -> Result<Self, Error> {
        if reward == 0 { return Err(Error::InvalidPenalties); }
        let prices = Prices::new(mismatch, [Gap { open, extend }])?;
        Ok(Self { reward, core: Core::One(Worker::new(prices)) })
    }

    /// Set the match reward, mismatch penalty and two gap prices.
    /// Equal lines, dominated lines and zero openings are allowed.
    ///
    /// # Errors
    /// Returns [`Error::InvalidPenalties`] for zero reward, mismatch or either extension.
    pub fn two_piece(
        reward: usize, mismatch: usize, first: Gap, second: Gap,
    ) -> Result<Self, Error> {
        if reward == 0 { return Err(Error::InvalidPenalties); }
        let prices = Prices::new(mismatch, [first, second])?;
        Ok(Self { reward, core: Core::Two(Worker::new(prices)) })
    }

    /// Maximum similarity without constructing a path.
    ///
    /// # Errors
    /// Returns [`Error::ScoreOverflow`] above `usize::MAX`, or
    /// [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn score(&mut self, query: &[u8], dag: &Dag) -> Result<usize, Error> {
        Ok(self.score_at_least(query, dag, 0)?.expect("the empty alignment scores zero"))
    }

    /// As [`Self::score`], returning `Ok(None)` only below the inclusive minimum.
    ///
    /// # Errors
    /// The same as [`Self::score`], including overflow even at a finite minimum.
    pub fn score_at_least(
        &mut self, query: &[u8], dag: &Dag, minimum: usize,
    ) -> Result<Option<usize>, Error> {
        Ok(self.solve(query, dag, minimum, false)?.map(|answer| answer.score))
    }

    /// Recover a maximum-similarity match inside the query and graph.
    ///
    /// Ties prefer the earliest query end, then the smallest stable graph
    /// end ID. Traceback stops as soon as the completed score reaches
    /// zero. Otherwise follow the backward priorities of
    /// [`super::Aligner::align`]. A zero maximum returns `0..0`, two
    /// source cuts and no walk or edits.
    ///
    /// # Errors
    /// Returns [`Error::ScoreOverflow`] above `usize::MAX`, or
    /// [`Error::InputTooLong`] if storage cannot be accommodated.
    pub fn align(&mut self, query: &[u8], dag: &Dag) -> Result<Placement, Error> {
        Ok(self.align_at_least(query, dag, 0)?.expect("the empty alignment scores zero"))
    }

    /// As [`Self::align`], returning `Ok(None)` only below the inclusive minimum.
    ///
    /// # Errors
    /// The same as [`Self::align`], including overflow even at a finite minimum.
    pub fn align_at_least(
        &mut self, query: &[u8], dag: &Dag, minimum: usize,
    ) -> Result<Option<Placement>, Error> {
        Ok(self.solve(query, dag, minimum, true)?.and_then(|answer| answer.hit))
    }

    fn solve(
        &mut self, query: &[u8], dag: &Dag, minimum: usize, trace: bool,
    ) -> Result<Option<Answer>, Error> {
        match &mut self.core {
            Core::One(a) => a.local(query, dag, self.reward, minimum, trace),
            Core::Two(a) => a.local(query, dag, self.reward, minimum, trace),
        }
    }
}
