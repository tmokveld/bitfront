//! Configurable local similarities. The same transformed penalties price
//! the short wavefront probe and the global traceback on the chosen spans.

use super::{Gap, Hit, Probe, Scoring, simd, window::Windows};
use crate::{Cigar, CigarFormat, Op, Run, affine as global};
use std::{collections::TryReserveError, fmt, ops::Range};

mod front;
mod hull;
mod near;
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

// Counting consumed bytes gives 2S = reward*(M+N) - C. A clip costs
// reward, a mismatch 2*(reward+mismatch), and each gap byte adds reward
// to its doubled extension. The added term is independent of the piece,
// so the crossover is unchanged. After normalizing the original scores,
// the only possible common factor left is 2 (when reward is even).
#[derive(Clone, Copy)]
struct Weights {
    clip: usize,
    scale: usize,
    mismatch: usize,
    gaps: [Gap; 2],
}

impl Scoring {
    fn weights(self) -> Option<Weights> {
        let divisor = global::gcd(2, self.reward);
        let clip = self.reward / divisor;
        let scale = 2 / divisor;
        let transform = |g: Gap| Some(Gap {
            open: g.open.checked_mul(scale)?,
            extend: g.extend.checked_mul(scale)?.checked_add(clip)?,
        });
        Some(Weights {
            clip, scale,
            mismatch: self.reward.checked_add(self.mismatch)?.checked_mul(scale)?,
            gaps: [transform(self.gaps[0])?, transform(self.gaps[1])?],
        })
    }
}

/// Reusable exact affine local aligner for arbitrary byte slices.
///
/// A match contributes `reward`, a mismatch subtracts `mismatch`, and a
/// gap of length `n` subtracts `open + n * extend`, **including** extension
/// on the first byte. With [`Self::two_piece`], each gap independently
/// uses the cheaper whole-gap cost. Clipping any of the four ends is free. Scores are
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
    through: usize,
    weights: Option<Weights>,
    scores: front::Ring<()>,
    locations: front::Ring<(i32, i32)>,
    simd: simd::Workspace,
    wide: wide::Workspace,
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
        let gap = Gap { open, extend };
        Self::two_piece(reward, mismatch, gap, gap)
    }

    /// Charge the cheaper of `first` and `second` for each complete gap.
    /// Both extensions, the reward and the mismatch penalty must be positive.
    /// Either opening may be zero. Piece order does not affect the score.
    ///
    /// ```
    /// use bitfront::{affine::Gap, local::Aligner};
    /// let mut a = Aligner::two_piece(2, 6,
    ///     Gap { open: 4, extend: 2 }, Gap { open: 24, extend: 1 })?;
    /// let query = [b'A', b'C', b'G'].map(|c| [c; 64]).concat();
    /// let target = [&query[..64], b"T", &query[64..128], &[b'T'; 32], &query[128..]].concat();
    /// assert_eq!(a.score(&query, &target)?, 322); // 384 - 6 - 56
    /// # Ok::<(), bitfront::local::AffineError>(())
    /// ```
    pub fn two_piece(reward: usize, mismatch: usize, first: Gap, second: Gap) -> Result<Self, AffineError> {
        if reward == 0 || mismatch == 0 || first.extend == 0 || second.extend == 0 {
            return Err(AffineError::InvalidScoring);
        }
        let (first, second, through) = first.ordered(second);
        // No legal gap reaches i32::MAX. Drop a permanently unreachable
        // piece before it can shrink the common unit or overflow the transform.
        let gaps = if through >= i32::MAX as usize { [first; 2] } else { [first, second] };
        let unit = gaps.iter().fold(global::gcd(reward, mismatch), |u, g| global::gcd(u, global::gcd(g.open, g.extend)));
        let costs = Scoring {
            reward: reward / unit, mismatch: mismatch / unit,
            gaps: gaps.map(|g| Gap { open: g.open / unit, extend: g.extend / unit }),
        };
        Ok(Self {
            unit, costs, through, weights: costs.weights(), scores: Default::default(), locations: Default::default(),
            simd: Default::default(), wide: Default::default(), global: None,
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
        let minimum = minimum.div_ceil(self.unit);
        let (x, y) = super::cores(q, t, minimum, self.costs.reward)?;
        let mut result = self.core::<LOCATE, TRACE>(&q[x.clone()], &t[y.clone()], minimum)?;
        if LOCATE && let Some(h) = &mut result && h.score != 0 {
            h.query = x.start + h.query.start..x.start + h.query.end;
            h.target = y.start + h.target.start..y.start + h.target.end;
        }
        Ok(result)
    }

    fn core<const LOCATE: bool, const TRACE: bool>(
        &mut self, q: &[u8], t: &[u8], minimum: usize,
    ) -> Result<Option<AffineAlignment>, AffineError> {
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
        // Leave sub-word pairs to the usual probe, including its choice
        // among ties. Two disjoint four-byte flanks cannot fit there.
        if short.len() >= 8 && long.len() - short.len() <= 64
            && let Some(path) = near::simple(q, t, self.costs)
        {
            return path.finish::<TRACE>(q, t, minimum, self.unit);
        }
        let (mut best, mut minimum) = (None, minimum);
        if long.len() / 4 >= short.len() && let Some(w) = self.costs.window(q, t, minimum) {
            let (hit, rest) = self.crops::<LOCATE, TRACE>(q, t, minimum, w)?;
            let Some(rest) = rest else { return Ok(hit) };
            (best, minimum) = (hit, rest);
        }
        if ceiling <= i32::MAX as u128 { minimum = minimum.max(self.costs.witness(q, t)); }
        // A strict improvement needs at least through+1 unpaired bytes.
        // Even if every remaining pair matches, the gap must pay for itself.
        if self.through < long.len() {
            let len = self.through + 1;
            let g = self.costs.gaps[1];
            let charge = g.open as u128 + g.extend as u128 * len as u128;
            let possible = self.costs.reward as u128 * short.len().min(long.len() - len) as u128;
            if possible >= minimum.max(1) as u128 + charge {
                return Ok(self.search::<LOCATE, TRACE, 2>(q, t, minimum, ceiling)?.or(best));
            }
        }
        Ok(self.search::<LOCATE, TRACE, 1>(q, t, minimum, ceiling)?.or(best))
    }

    // Search the crops in turn. Along with the best hit return the score
    // to look for if the entire inputs still need a search.
    fn crops<const LOCATE: bool, const TRACE: bool>(
        &mut self, q: &[u8], t: &[u8], minimum: usize, w: Windows,
    ) -> Result<(Option<AffineAlignment>, Option<usize>), AffineError> {
        let m = q.len().min(t.len());
        // Each hit raises the floor for the crops after it.
        let (mut best, mut floor) = (None, w.minimum);
        'crops: {
            for (i, (span, missing)) in w.spans().enumerate() {
                // The remaining crops miss at least as many seeds.
                if self.costs.ceiling(m, missing) < floor as u128 { break; }
                // A miss below the trial floor decides nothing. Stop early if
                // the seeds predict one or after two of them.
                let trial = best.is_none() && minimum < w.minimum;
                if trial && (missing > w.allowance || i == 2) || span.is_empty() { break 'crops; }
                let (x, y) = if q.len() < t.len() { (0..m, span) } else { (span, 0..m) };
                match self.core::<LOCATE, TRACE>(&q[x.clone()], &t[y.clone()], floor) {
                    Ok(Some(mut hit)) => {
                        floor = (hit.score / self.unit).saturating_add(1);
                        hit.query = x.start + hit.query.start..x.start + hit.query.end;
                        hit.target = y.start + hit.target.start..y.start + hit.target.end;
                        best = Some(hit);
                    }
                    Ok(None) => {}
                    Err(AffineError::ScoreOverflow) => return Err(AffineError::ScoreOverflow),
                    Err(_) => break 'crops,
                }
            }
            if best.is_some() || minimum == w.minimum { return Ok((best, None)); }
        }
        let rest = if best.is_some() { floor } else { minimum };
        Ok((best, Some(rest)))
    }

    fn search<const LOCATE: bool, const TRACE: bool, const N: usize>(
        &mut self, q: &[u8], t: &[u8], minimum: usize, ceiling: u128,
    ) -> Result<Option<AffineAlignment>, AffineError> {
        // The crossover may fit the input but the long opening may still
        // exceed the available reward. Its transform is irrelevant then.
        let weights = if N == 1 && self.weights.is_none() {
            Scoring { gaps: [self.costs.gaps[0]; 2], ..self.costs }.weights()
        } else { self.weights };
        let Some(w) = weights.filter(|_| ceiling <= i32::MAX as u128) else {
            return wide::solve::<TRACE, N>(q, t, self.costs, self.unit, minimum, &mut self.wide);
        };
        let probe = if LOCATE {
            self.locations.probe::<N>(q, t, minimum, self.costs, w, |i, j| (i, j))?
        } else {
            let hit = |score| Hit { score, ..Hit::default() };
            match self.scores.probe::<N>(q, t, minimum, self.costs, w, |_, _| ())? {
                Probe::Done(best) => Probe::Done(best.map(|h| hit(h.score))),
                Probe::Switch(floor) => match hull::score(q, t, self.costs) {
                    Some(score) => Probe::Done((score >= floor).then_some(hit(score as i32))),
                    None => Probe::Switch(floor),
                },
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
                    gaps: self.costs.gaps.map(|g| {
                        let extend = g.extend.min(cap);
                        Gap { open: g.open.min(cap - extend), extend }
                    }),
                };
                self.simd.search::<LOCATE, N>(q, t, floor, costs, TRACE.then_some(&mut runs))?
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
                return wide::solve::<true, N>(q, t, self.costs, self.unit, minimum, &mut self.wide);
            };
            if cost == 0 {
                crate::alignment::push_run(&mut runs, Op::Match, query.len())?;
            } else {
                // Cache the full scheme whenever representable. Otherwise
                // only a reduced search can reach global traceback.
                let global = self.global.get_or_insert_with(|| {
                    let [first, second] = w.gaps;
                    if first == second {
                        global::Aligner::new(w.mismatch, first.open, first.extend)
                    } else {
                        global::Aligner::two_piece(w.mismatch, first, second)
                    }.expect("transformed mismatch and extensions are positive")
                });
                runs = global.align_at_most(&q[query.clone()], &t[target.clone()], global::Mode::Global, cost)
                    .map_err(|_| AffineError::InputTooLong)?.expect("optimal local spans supply an exact bound").runs;
            }
        }
        Ok(Some(AffineAlignment { score, query, target, runs }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::local::oracle::{replay_two_piece, two_piece_score};
    use crate::tests::local::two_piece::{Costs, both};

    // Offset in the target, substitutions and (position, length) insertions.
    type Copied<'a> = (usize, &'a [usize], &'a [(usize, usize)]);

    // Place edited copies of one query far apart. The seeds are 12 bytes
    // long. Compare the missing seeds of the crops as well, so that every
    // case takes this route.
    fn copies(costs: Costs, len: usize, edits: &[Copied<'_>], missing: &[usize]) {
        let q: Vec<_> = (0..150).map(|i| (i * 37 % 251) as u8).collect();
        let mut t = vec![255; len];
        for &(at, subs, insertions) in edits {
            let mut copy = q.clone();
            for &i in subs { copy[i] = 254; }
            for &(i, n) in insertions.iter().rev() { copy.splice(i..i, std::iter::repeat_n(253, n)); }
            t[at..at + copy.len()].copy_from_slice(&copy);
        }
        for factor in [1, 5] {
            let costs = costs.map(|c| c * factor);
            let [r, x, a, b, c, d] = costs;
            let mut aligner = Aligner::two_piece(r, x, Gap { open: a, extend: b }, Gap { open: c, extend: d }).unwrap();
            let w = aligner.costs.window(&q, &t, 0).unwrap();
            assert_eq!(w.spans().map(|s| s.1).collect::<Vec<_>>(), missing);
            both(&mut aligner, &q, &t, costs);
        }
    }

    #[test]
    fn distant_copies_compete_by_score_not_by_seeds() {
        // A mismatch loses 8 and breaks a seed. Inserting k < 7 bytes
        // between two seeds only loses 4 + 3k. A crop has to lose less
        // than 30.
        let costs = [3, 5, 4, 3, 18, 1];
        for (subs, insertions) in [
            (&[30][..], &[(60, 1)][..]), // Wins by one.
            (&[30, 54], &[]),            // Ties.
            (&[30], &[(60, 3)]),         // Loses by five.
        ] {
            copies(costs, 1800, &[(150, &[], &[(24, 4)]), (1500, subs, insertions)], &[0, subs.len()]);
            copies(costs, 1800, &[(150, subs, insertions), (1500, &[], &[(24, 4)])], &[0, subs.len()]);
        }
        // Only the second copy, or neither of them, scores high enough.
        let long = [(24, 6), (60, 5)];
        copies(costs, 1800, &[(150, &[], &long), (1500, &[30, 54], &[])], &[0, 2]);
        copies(costs, 1800, &[(150, &[], &long), (1500, &[30, 54, 78], &[(60, 1)])], &[0, 3]);
        // After a copy without its last byte only a perfect one is better.
        copies([1, 4, 6, 1, 6, 1], 1800, &[(150, &[149], &[]), (1500, &[149], &[])], &[0, 0]);
    }

    #[test]
    fn a_broken_seed_may_cost_less_than_a_match() {
        // Four broken seeds lose 4 through insertions of a single byte.
        let four = [(30, 1), (54, 1), (78, 1), (102, 1)];
        copies([3, 1, 0, 1, 0, 1], 1800, &[(150, &[], &[(24, 5)]), (1500, &[], &four)], &[0, 4]);
    }

    #[test]
    fn crops_without_room_leave_the_rest_to_the_full_search() {
        // Two crops fit and each copy loses 29. The third copy lacks four
        // seeds, yet loses 28 or 31. Only the full search can tell.
        let first = [(24, 6), (60, 1)];
        for n in [1, 2] {
            let last = [(30, 1), (54, 1), (78, 1), (102, n)];
            copies([3, 5, 4, 3, 18, 1], 790, &[(0, &[], &first), (310, &[], &first), (620, &[], &last)], &[0, 0, 4]);
        }
    }

    #[test]
    fn sparse_run_ends_must_pay_for_the_cheapest_bridge() {
        let mut a = Aligner::two_piece(4, 20, Gap { open: 48, extend: 2 }, Gap { open: 8, extend: 4 }).unwrap();
        let q: Vec<_> = (0..=u8::MAX).collect();
        let mut t: Vec<_> = q.iter().rev().copied().collect();
        let mut check = |t: &[u8], certificate| {
            let expected = two_piece_score::<false>(&q, t, [4, 20, 48, 2, 8, 4]) as usize;
            for (x, y) in [(q.as_slice(), t), (t, q.as_slice())] {
                assert_eq!(hull::score(x, y, a.costs).map(|s| s * a.unit), certificate);
                assert_eq!(a.score(x, y), Ok(expected));
                for k in [expected - 1, expected, expected + 1] {
                    assert_eq!(a.score_at_least(x, y, k), Ok((k <= expected).then_some(expected)));
                }
            }
        };
        check(&t, Some(4)); // Only singletons: the box is empty.
        // Both copies of the longest run use the same seven query bytes.
        // Three extra matches only tie the cost of skipping t[73].
        t[74..81].copy_from_slice(&q[43..50]);
        t[120..127].copy_from_slice(&q[43..50]);
        t[70..73].copy_from_slice(&q[40..43]);
        check(&t, Some(28));
        // A fourth match makes the gapped path strictly better. An
        // inconclusive certificate must not reject a minimum above 28.
        t[69] = q[39];
        check(&t, None);
    }

    #[test]
    fn sparse_run_overflow_depends_on_the_certified_optimum() {
        let unit = usize::MAX / 4 + 1;
        let mut a = Aligner::new(unit, 2 * unit, 0, 2 * unit).unwrap();
        let q: Vec<_> = (0..=u8::MAX).collect();
        let mut t: Vec<_> = q.iter().rev().copied().collect();
        t[90..93].copy_from_slice(&q[30..33]);
        assert_eq!(a.score(&q, &t), Ok(3 * unit));
        assert_eq!(a.score_at_least(&q, &t, usize::MAX), Ok(None));
        t[93] = q[33];
        assert_eq!(a.score(&q, &t), Err(AffineError::ScoreOverflow));
        assert_eq!(a.score_at_least(&q, &t, usize::MAX), Err(AffineError::ScoreOverflow));
    }

    #[test]
    fn unreachable_opening_does_not_force_quadratic_traceback() {
        let gap = Gap { open: 0, extend: 2 };
        let huge = Gap { open: usize::MAX / 2 + 1, extend: 1 };
        let mut single = Aligner::new(1, 1, gap.open, gap.extend).unwrap();
        let q = [b'A'; 512];
        let mut t = q;
        t[256] = b'B';
        let expected = single.align(&q, &t).unwrap();
        assert_eq!(expected.score, 510);
        for (first, second) in [(gap, huge), (huge, gap)] {
            let mut dual = Aligner::two_piece(1, 1, first, second).unwrap();
            assert!(dual.weights.is_some(), "the active transformed penalties fit");
            assert_eq!(dual.align(&q, &t).unwrap(), expected);
            assert_eq!(dual.score_at_least(&t, &q, 511), Ok(None));
        }
    }

    #[test]
    fn force_both_gap_planes_through_each_backend() {
        let params = [2, 4, 1, 2, 4, 1];
        let mut a = Aligner::two_piece(2, 4, Gap { open: 1, extend: 2 }, Gap { open: 4, extend: 1 }).unwrap();
        let costs = a.costs;
        let weights = a.weights.unwrap();
        let mut check = |q: &[u8], t: &[u8]| {
            let score = two_piece_score::<false>(q, t, params) as usize;
            let spans = |h: Hit<(i32, i32)>| {
                assert_eq!(h.score as usize, score);
                let x = &q[h.start.0 as usize..h.query_end as usize];
                let y = &t[h.start.1 as usize..h.target_end as usize];
                assert_eq!(two_piece_score::<true>(x, y, params), score as i128);
            };
            // The true cutoff fits inside the continuation budget here.
            // Reject a restart: it would test SIMD twice instead of the front.
            let Probe::Done(Some(h)) = a.locations.probe::<2>(q, t, score, costs, weights, |i, j| (i, j)).unwrap()
                else { panic!("expected a wavefront certificate") };
            spans(h);
            let mut runs = Vec::new();
            let h = a.simd.search::<true, 2>(q, t, 0, costs, Some(&mut runs)).unwrap().unwrap();
            if !runs.is_empty() {
                replay_two_piece(&q[h.start.0 as usize..h.query_end as usize],
                    &t[h.start.1 as usize..h.target_end as usize], params, score, runs.iter().map(|r| (r.op, r.len)));
            }
            spans(h);
            let h = wide::solve::<true, 2>(q, t, costs, 1, 0, &mut a.wide).unwrap().unwrap();
            assert_eq!(h.score, score);
            replay_two_piece(&q[h.query], &t[h.target], params, score, h.runs.iter().map(|r| (r.op, r.len)));
        };
        let core: Vec<_> = (0..192).collect();
        for n in [2, 3, 4, 7] {
            let t = [&core[..42], &[251], &core[42..123], &vec![252; n], &core[123..]].concat();
            check(&core, &t);
            check(&t, &core);
        }
        for i in 1u8..32 {
            for j in 1u8..32 {
                let bytes = |x: u8| (0..x.ilog2()).map(|b| (x >> b) & 1).collect::<Vec<_>>();
                check(&bytes(i), &bytes(j));
            }
        }
    }
}
