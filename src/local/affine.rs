//! Configurable local similarities. The same transformed penalties price
//! the short wavefront probe and the global traceback on the chosen spans.

use super::{Hit, Probe, Scoring, simd};
use crate::{Cigar, CigarFormat, Op, Run, affine as global, wavefront::coordinates_fit};
use std::{collections::TryReserveError, fmt, ops::Range};

mod front;
mod wide;

/// A failed affine local request. Missing a minimum score is `Ok(None)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AffineError {
    /// The match reward, mismatch penalty or gap extension was zero.
    InvalidScoring,
    /// The combined length must be below `i32::MAX` and buffers must fit.
    InputTooLong,
    /// The maximum local similarity exceeds `usize::MAX`.
    ScoreOverflow,
}

impl fmt::Display for AffineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidScoring => "match reward, mismatch and gap extension must be positive",
            Self::InputTooLong => "local alignment dimensions or buffers are too large",
            Self::ScoreOverflow => "local similarity exceeds usize::MAX",
        })
    }
}

impl std::error::Error for AffineError {}

impl From<TryReserveError> for AffineError {
    fn from(_: TryReserveError) -> Self { Self::InputTooLong }
}

impl From<crate::Error> for AffineError {
    fn from(_: crate::Error) -> Self { Self::InputTooLong }
}

/// Maximum affine similarity and one optimal pair of half-open byte ranges.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AffineLocation {
    /// Similarity in the configured scoring units, not an edit count.
    pub score: usize,
    /// Aligned query bytes in the original input.
    pub query: Range<usize>,
    /// Aligned target bytes in the original input.
    pub target: Range<usize>,
}

/// One optimal affine local path. Use [`crate::AlignmentSteps`] to map
/// positions in the original inputs. Neither clipped ends nor their lengths
/// occur in the runs.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct AffineAlignment {
    /// Maximum local similarity.
    pub score: usize,
    /// Half-open query range in original coordinates.
    pub query: Range<usize>,
    /// Half-open target range in original coordinates.
    pub target: Range<usize>,
    /// Coalesced edit runs covering the two ranges in forward order.
    pub runs: Vec<Run>,
}

impl AffineAlignment {
    /// Format the aligned columns without padding for clipped ends.
    pub fn cigar(&self, format: CigarFormat) -> Cigar<'_> {
        Cigar::from_runs(&self.runs, format)
    }
}

// For spans consuming i+j bytes with similarity S, their global cost is
// clip*(i+j) - scale*S. Divide all doubled weights by 2 for even rewards.
#[derive(Clone, Copy)]
struct Weights {
    clip: usize,
    scale: usize,
    mismatch: usize,
    open: usize,
    extend: usize,
}

impl Scoring {
    fn weights(self) -> Option<Weights> {
        let divisor = global::gcd(2, self.reward);
        let clip = self.reward / divisor;
        let scale = 2 / divisor;
        Some(Weights {
            clip, scale,
            mismatch: self.reward.checked_add(self.mismatch)?.checked_mul(scale)?,
            open: self.open.checked_mul(scale)?,
            extend: self.extend.checked_mul(scale)?.checked_add(clip)?,
        })
    }
}

/// Reusable exact affine local aligner for arbitrary byte slices.
///
/// A match contributes `reward`, a mismatch subtracts `mismatch`, and a
/// gap of length `n` subtracts `open + n * extend`, **including** extension
/// on the first byte. Clipping any of the four ends is free. Scores are
/// maximized. An empty optimum has two `0..0` ranges; ties are not canonical.
/// Scores and locations need linear scratch space. For paths, a small
/// forward band or a banded reverse search can retain scores for traceback.
/// Otherwise the selected spans are aligned globally. Scores too large for
/// SIMD use a wide scalar search with one decision byte per cell for
/// traceback. The aligner retains scratch capacity between calls.
/// Results are owned.
///
/// Searches report [`AffineError::InputTooLong`] for unrepresentable
/// dimensions or buffers, and [`AffineError::ScoreOverflow`] only if
/// the optimum exceeds `usize::MAX`.
///
/// ```
/// use bitfront::{CigarFormat, local::Aligner};
/// let mut a = Aligner::new(2, 6, 5, 3)?;
/// let hit = a.align(b"xABCDEFGHIJKLy", b"zABCDEF!GHIJKLw")?;
/// assert_eq!((hit.score, &hit.query, &hit.target), (16, &(1..13), &(1..14)));
/// assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "6=1D6=");
/// assert_eq!(a.score_at_least(b"ACGT", b"ATGT", 5)?, None);
/// # Ok::<(), bitfront::local::AffineError>(())
/// ```
pub struct Aligner {
    unit: usize,
    costs: Scoring,
    weights: Option<Weights>,
    scores: front::Ring<()>,
    locations: front::Ring<(i32, i32)>,
    simd: simd::Workspace,
    global: Option<global::Aligner>,
}

impl fmt::Debug for Aligner {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Aligner").field("unit", &self.unit).field("costs", &self.costs).finish_non_exhaustive()
    }
}

impl Aligner {
    /// Set a positive match reward and positive mismatch and extension
    /// penalties. The opening penalty may be zero for linear gaps.
    pub fn new(reward: usize, mismatch: usize, open: usize, extend: usize) -> Result<Self, AffineError> {
        if reward == 0 || mismatch == 0 || extend == 0 { return Err(AffineError::InvalidScoring); }
        let unit = global::gcd(global::gcd(reward, mismatch), global::gcd(open, extend));
        let costs = Scoring { reward: reward / unit, mismatch: mismatch / unit, open: open / unit, extend: extend / unit };
        Ok(Self {
            unit, costs, weights: costs.weights(), scores: Default::default(), locations: Default::default(),
            simd: Default::default(), global: None,
        })
    }

    /// Maximum similarity, without recovering ranges or runs.
    pub fn score(&mut self, q: &[u8], t: &[u8]) -> Result<usize, AffineError> {
        Ok(self.score_at_least(q, t, 0)?.expect("the empty alignment scores zero"))
    }

    /// Return the exact maximum if it meets the inclusive minimum.
    pub fn score_at_least(&mut self, q: &[u8], t: &[u8], minimum: usize) -> Result<Option<usize>, AffineError> {
        Ok(self.solve::<false, false>(q, t, minimum)?.map(|h| h.score))
    }

    /// Maximum similarity and one optimal pair of ranges, without traceback.
    pub fn locate(&mut self, q: &[u8], t: &[u8]) -> Result<AffineLocation, AffineError> {
        Ok(self.locate_at_least(q, t, 0)?.expect("the empty alignment scores zero"))
    }

    /// Like [`Self::locate`], returning `None` only below `minimum`.
    pub fn locate_at_least(&mut self, q: &[u8], t: &[u8], minimum: usize) -> Result<Option<AffineLocation>, AffineError> {
        Ok(self.solve::<true, false>(q, t, minimum)?.map(|h| AffineLocation {
            score: h.score, query: h.query, target: h.target,
        }))
    }

    /// Maximum similarity, both ranges, and an optimal path between them.
    pub fn align(&mut self, q: &[u8], t: &[u8]) -> Result<AffineAlignment, AffineError> {
        Ok(self.align_at_least(q, t, 0)?.expect("the empty alignment scores zero"))
    }

    /// Like [`Self::align`], returning `None` only below `minimum`.
    pub fn align_at_least(&mut self, q: &[u8], t: &[u8], minimum: usize) -> Result<Option<AffineAlignment>, AffineError> {
        self.solve::<true, true>(q, t, minimum)
    }

    fn solve<const LOCATE: bool, const TRACE: bool>(
        &mut self, q: &[u8], t: &[u8], minimum: usize,
    ) -> Result<Option<AffineAlignment>, AffineError> {
        if !coordinates_fit(q.len(), t.len()) { return Err(AffineError::InputTooLong); }
        let minimum = minimum.div_ceil(self.unit);
        let (short, long) = if q.len() <= t.len() { (q, t) } else { (t, q) };
        let ceiling = self.costs.reward as u128 * short.len() as u128;
        if minimum as u128 > ceiling { return Ok(None); }
        if ceiling == 0 { return Ok(Some(AffineAlignment::default())); }
        if short.len() == long.len() || minimum as u128 == ceiling || long.len() >= 2 * short.len() {
            let found = if short.len() == long.len() { (q == t).then_some(0) } else { memchr::memmem::find(long, short) };
            if let Some(offset) = found {
                let (i, j) = if q.len() <= t.len() { (0, offset) } else { (offset, 0) };
                let score = (ceiling * self.unit as u128).try_into().map_err(|_| AffineError::ScoreOverflow)?;
                let mut runs = Vec::new();
                if TRACE { crate::alignment::push_run(&mut runs, Op::Match, short.len())?; }
                return Ok(Some(AffineAlignment { score, query: i..i + short.len(), target: j..j + short.len(), runs }));
            }
            if minimum as u128 == ceiling { return Ok(None); }
        }
        // Neither an overflowing upper bound nor a prohibitive losing
        // transition implies that the optimal similarity overflows.
        if ceiling > i32::MAX as u128 || self.weights.is_none() {
            return wide::solve::<TRACE>(q, t, self.costs, self.unit, minimum);
        }
        let w = self.weights.unwrap();
        let probe = if LOCATE {
            self.locations.probe(q, t, minimum, self.costs, w, |i, j| (i, j))?
        } else {
            match self.scores.probe(q, t, minimum, self.costs, w, |_, _| ())? {
                Probe::Done(hit) => Probe::Done(hit.map(|h| Hit { score: h.score, ..Hit::default() })),
                Probe::Switch(floor) => Probe::Switch(floor),
            }
        };
        let mut runs = Vec::new();
        let hit = match probe {
            Probe::Done(hit) => hit,
            Probe::Switch(floor) => {
                // A penalty at least as high as the maximum possible score
                // always resets a local path. Cap before narrowing to lanes.
                let cap = ceiling as usize;
                let costs = Scoring {
                    reward: self.costs.reward, mismatch: self.costs.mismatch.min(cap),
                    open: self.costs.open.min(cap), extend: self.costs.extend.min(cap),
                };
                self.simd.search::<LOCATE, true>(q, t, floor, costs, TRACE.then_some(&mut runs))?
            }
        };
        let Some(h) = hit else { return Ok(None) };
        let score = (h.score as usize).checked_mul(self.unit).ok_or(AffineError::ScoreOverflow)?;
        let query = h.start.0 as usize..h.query_end as usize;
        let target = h.start.1 as usize..h.target_end as usize;
        if TRACE && score != 0 && runs.is_empty() {
            // With both spans fixed, a cheaper global path would strictly
            // improve the local similarity. Only the internal cost is paid.
            let cost = w.clip as u128 * (query.len() + target.len()) as u128 - w.scale as u128 * h.score as u128;
            let Ok(cost) = usize::try_from(cost) else {
                return wide::solve::<true>(q, t, self.costs, self.unit, minimum);
            };
            if cost == 0 {
                crate::alignment::push_run(&mut runs, Op::Match, query.len())?;
            } else {
                let global = self.global.get_or_insert_with(|| global::Aligner::new(w.mismatch, w.open, w.extend)
                    .expect("transformed mismatch and extension are positive"));
                runs = global.align_at_most(&q[query.clone()], &t[target.clone()], global::Mode::Global, cost)
                    .map_err(|_| AffineError::InputTooLong)?.expect("optimal local spans supply an exact bound").runs;
            }
        }
        Ok(Some(AffineAlignment { score, query, target, runs }))
    }
}
