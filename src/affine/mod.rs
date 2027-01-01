//! Exact affine and two-piece affine alignment of arbitrary byte slices.
//!
//! Configure penalties once, then reuse the [`Aligner`] across pairs and modes.
//! Scores are costs to minimize. Matches are free. A nonempty gap of length `n`
//! costs `open + n * extend`, or the cheaper of the two such costs for that run.
//! Use [`Aligner::score`] for cost alone, [`Aligner::locate`] for the aligned
//! ranges, [`Aligner::summary`] to count matches or [`Aligner::align`] for runs.
//!
//! ```
//! use bitfront::affine::{Aligner, Gap, Mode};
//! use bitfront::CigarFormat;
//!
//! let mut a = Aligner::new(2, 5, 1)?;
//! let hit = a.summary(b"ACGT", b"__ACCT__", Mode::Infix)?;
//! assert_eq!((hit.score, hit.matches, hit.target), (2, 3, 2..6));
//! assert_eq!(a.score_at_most(b"ACGT", b"ACCT", Mode::Global, 1)?, None);
//!
//! let mut dual = Aligner::two_piece(
//!     4, Gap { open: 6, extend: 2 }, Gap { open: 24, extend: 1 },
//! )?;
//! let mode = Mode::EndsFree {
//!     query_prefix: 2, query_suffix: 0, target_prefix: 0, target_suffix: 2,
//! };
//! let path = dual.align(b"TTACGT", b"ACGTAA", mode)?;
//! assert_eq!(path.cigar(CigarFormat::Extended).to_string(), "4=");
//! assert_eq!((path.score, path.query, path.target), (0, 2..6, 0..4));
//! # Ok::<(), bitfront::affine::Error>(())
//! ```

use crate::{Cigar, CigarFormat, Op, Run};
use std::{collections::TryReserveError, fmt, ops::Range};

mod compute;
mod grid;
mod trace;
mod wavefront;

#[cfg(test)]
pub(crate) mod tests;

/// Penalties for a contiguous insertion or deletion.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Gap {
    /// Charged once per gap. May be zero.
    pub open: usize,
    /// Charged for every byte, including the first. Must be positive.
    pub extend: usize,
}

impl Gap {
    fn cost(self, len: usize) -> Option<usize> {
        self.open.checked_add(self.extend.checked_mul(len)?)
    }

    // The first piece wins or ties through the returned length. Compare
    // at length one without forming either (possibly overflowing) price.
    pub(crate) fn ordered(self, other: Self) -> (Self, Self, usize) {
        let (steep, flat) = if self.extend >= other.extend { (self, other) } else { (other, self) };
        let slope = steep.extend - flat.extend;
        let intercept = flat.open.saturating_sub(steep.open);
        if intercept <= slope {
            (flat, steep, usize::MAX)
        } else {
            (steep, flat, intercept.checked_div(slope).unwrap_or(usize::MAX))
        }
    }
}

pub(crate) fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 { (a, b) = (b, a % b); }
    a
}

#[derive(Clone, Copy)]
struct SecondPiece {
    gap: Gap,
    reduction: Reduction,
}

// The selected piece wins or ties through `length` bytes. `cost` is the
// first strict improvement in common units, or None for dominance or
// overflow. Only `gap` is priced in the further reduced history unit.
#[derive(Clone, Copy)]
struct Reduction {
    gap: Gap,
    unit: usize,
    length: usize,
    cost: Option<usize>,
}

impl Reduction {
    fn new(mismatch: usize, a: Gap, b: Gap) -> Self {
        let (gap, other, length) = a.ordered(b);
        let cost = length.checked_add(1).and_then(|n| other.cost(n));
        let unit = gcd(mismatch, gcd(gap.open, gap.extend));
        Self { gap: Gap { open: gap.open / unit, extend: gap.extend / unit }, unit, length, cost }
    }

    // Inclusive budget for which the selected piece suffices. A cheaper
    // long gap must also pay back any excess over the permitted net drift
    // with gaps in the opposite direction.
    fn through(
        self, budget: usize, max_len: usize, displacement: usize, gap_cost: impl FnOnce(usize) -> Option<usize>,
    ) -> usize {
        let Some(cost) = self.cost.filter(|&c| c <= budget) else { return budget };
        if self.length >= max_len { return budget; }
        let back = (self.length + 1).saturating_sub(displacement);
        let extra = if back == 0 { 0 } else { gap_cost(back).unwrap_or(usize::MAX) };
        budget.min((cost - 1).saturating_add(extra))
    }
}

/// Which overhangs can be left out of an alignment, at no cost.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Mode {
    /// Consume both inputs in full.
    #[default]
    Global,
    /// Consume the entire query and a prefix of the target.
    Prefix,
    /// Consume the entire query and a suffix of the target.
    Suffix,
    /// Consume the entire query and a substring of the target. Among optimal
    /// placements, prefer the earliest target end (the first exact occurrence).
    Infix,
    /// Maximum free bytes at each end. Each limit must fit its own input.
    /// At least one range must start at zero and at least one must reach the
    /// end of its input. These may be different inputs, as in an overlap.
    /// Empty ranges are legal, even on both sides if the limits permit it.
    EndsFree {
        /// Maximum uncharged bytes before the query range.
        query_prefix: usize,
        /// Maximum uncharged bytes after the query range.
        query_suffix: usize,
        /// Maximum uncharged bytes before the target range.
        target_prefix: usize,
        /// Maximum uncharged bytes after the target range.
        target_suffix: usize,
    },
}

/// A failed request. Exceeding an inclusive cost bound is `Ok(None)`, not an error.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// A mismatch or gap extension costs zero.
    InvalidPenalties,
    /// A free prefix or suffix exceeds the length of its input.
    InvalidFreeEnds,
    /// The wavefront coordinates or required buffers cannot be accommodated.
    InputTooLong,
    /// The exact cost of an unbounded alignment exceeds `usize::MAX`.
    ScoreOverflow,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidPenalties => "mismatch and gap-extension penalties must be positive",
            Self::InvalidFreeEnds => "a free-end limit exceeds the input length",
            Self::InputTooLong => "alignment dimensions or buffers are too large",
            Self::ScoreOverflow => "alignment cost exceeds usize::MAX",
        })
    }
}

impl std::error::Error for Error {}

impl From<TryReserveError> for Error {
    fn from(_: TryReserveError) -> Self {
        Self::InputTooLong
    }
}

/// Minimum cost and one optimal placement, without traceback. See
/// [`Aligner::locate`] for the tie order. Either range may be empty.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Location {
    /// Minimum cost, not the number of edits.
    pub score: usize,
    /// Half-open byte range in the original query, excluding free overhangs.
    pub query: Range<usize>,
    /// Half-open byte range in the original target, excluding free overhangs.
    pub target: Range<usize>,
}

/// Statistics of the same optimal path as [`Aligner::align`], without storing runs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Summary {
    /// Minimum cost, not the number of edits.
    pub score: usize,
    /// Half-open byte range in the original query, excluding free overhangs.
    pub query: Range<usize>,
    /// Half-open byte range in the original target, excluding free overhangs.
    pub target: Range<usize>,
    /// Number of equal byte pairs on this path, not maximized separately.
    pub matches: usize,
}

/// An owned optimal path, independent of the aligner's scratch space.
/// Use [`crate::AlignmentSteps`] to walk the path in input coordinates.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Alignment {
    /// Minimum cost, not the number of edits.
    pub score: usize,
    /// Half-open byte range in the original query, excluding free overhangs.
    pub query: Range<usize>,
    /// Half-open byte range in the original target, excluding free overhangs.
    pub target: Range<usize>,
    /// Coalesced runs covering exactly the reported ranges, in forward order.
    /// [`crate::Op::Insert`] consumes query bytes; [`crate::Op::Delete`] consumes target bytes.
    pub runs: Vec<Run>,
}

impl Alignment {
    /// Format the aligned runs directly, without padding for free overhangs.
    pub fn cigar(&self, format: CigarFormat) -> Cigar<'_> {
        Cigar::from_runs(&self.runs, format)
    }
}

/// A fixed scoring scheme with reusable scratch storage.
///
/// Scores and locations omit traceback. Summaries and alignments choose
/// the same path on ties, even with a successful cutoff. The number of
/// matches can differ between equally optimal paths. Use a fresh aligner
/// to release storage retained from earlier searches.
///
/// For similar inputs, wavefronts can meet in the middle even with free
/// ends. Large alignments with short score lags can split traceback
/// bidirectionally. With free ends a narrow search can bound the cost but
/// cannot choose the endpoint. Once the exact cost and end are known,
/// traceback can try a narrow band and retry without it if necessary.
///
/// Wavefront work depends on the number and widths of score rows visited, plus the
/// bytes compared during match extension. Free starts can make even the
/// first row as wide as an input. Zero-cutoff containment in either direction
/// uses linear substring search. With fixed small penalties, rolling searches
/// keep a bounded number of rows; traceback may retain a quadratic number of
/// offsets in the score before switching to splits. Large, relatively prime
/// penalties use sparse score events to avoid allocating by penalty value.
/// Sparse traceback usually retains the reached match rows. On a small
/// global rectangle with many score events it can instead keep one
/// prefix price per cell and look up predecessor reaches by diagonal.
///
/// For heavier searches with small penalties a SIMD grid can visit the
/// full rectangle. Global alignment can also price a narrow corridor first
/// to rule out parts of that rectangle. Cost and location use rolling edges.
/// For small rectangles traceback stores one byte per padded cell, or
/// four bits for eligible single-piece global alignments on AVX2. For
/// larger ones it saves tile boundaries and recomputes visited tiles on demand.
///
/// All searches reject invalid free-end limits and unrepresentable dimensions
/// or buffers. Unbounded searches also report [`Error::ScoreOverflow`] if the
/// minimum cost cannot fit in `usize`.
pub struct Aligner {
    // One common unit is `unit` caller penalty units. Hits and split costs
    // use common units. A reduced search indexes history in multiples of
    // `Reduction::unit` common units; traceback converts the hit back to them.
    unit: usize,
    mismatch: usize,
    first: Gap,
    second: Option<SecondPiece>,
    workspace: compute::Workspace,
    portable_grid: bool,
    #[cfg(test)]
    rule: grid::Rule,
}

impl fmt::Debug for Aligner {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let original = |g: Gap| Gap { open: g.open * self.unit, extend: g.extend * self.unit };
        f.debug_struct("Aligner")
            .field("mismatch", &(self.mismatch * self.unit))
            .field("first", &original(self.first))
            .field("second", &self.second.map(|s| original(s.gap)))
            .finish_non_exhaustive()
    }
}

impl Aligner {
    /// One gap cost `open + n * extend`. Rejects zero `mismatch` or `extend`.
    pub fn new(mismatch: usize, open: usize, extend: usize) -> Result<Self, Error> {
        Self::with_gaps(mismatch, Gap { open, extend }, None)
    }

    /// Charge the cheaper of `first` and `second` for each whole gap.
    /// Rejects zero mismatch or extension penalties. Either piece may be cheaper.
    pub fn two_piece(mismatch: usize, first: Gap, second: Gap) -> Result<Self, Error> {
        Self::with_gaps(mismatch, first, Some(second))
    }

    fn with_gaps(mismatch: usize, first: Gap, second: Option<Gap>) -> Result<Self, Error> {
        let mut unit = mismatch;
        for g in std::iter::once(first).chain(second) {
            if mismatch == 0 || g.extend == 0 { return Err(Error::InvalidPenalties); }
            unit = gcd(unit, gcd(g.open, g.extend));
        }
        let reduced = |g: Gap| Gap { open: g.open / unit, extend: g.extend / unit };
        let (mismatch, first, second) = (mismatch / unit, reduced(first), second.map(reduced));
        Ok(Self {
            unit, mismatch, first,
            second: second.map(|gap| SecondPiece { gap, reduction: Reduction::new(mismatch, first, gap) }),
            workspace: Default::default(),
            portable_grid: false,
            #[cfg(test)]
            rule: grid::Rule::USUAL,
        })
    }

    // A consensus estimator uses the placement of tied gaps as evidence.
    // Keep the same global solver choices even where grid lanes are scalar.
    // Ordinary callers still use the hardware gate.
    pub(crate) fn with_portable_grid(mut self) -> Self {
        self.portable_grid = true;
        self
    }

    // Settle equality, one compulsory gap or one substitution without
    // loading the general search. Return normalized price and matched
    // flanks. On longer pairs a second scan can cost more than it saves.
    #[inline(always)]
    fn literal(&self, q: &[u8], t: &[u8], mode: Mode) -> Option<(usize, usize, usize)> {
        let (n, m) = (q.len(), t.len());
        if !matches!(mode, Mode::Global) || n.max(m) > 1024 { return None; }
        if q == t { return Some((0, n, 0)); }
        let short = n.min(m);
        if short >= 16 {
            // A single edit leaves at least one of these halves intact.
            let i = short / 2;
            let (a, b) = (n - short + i, m - short + i);
            if q[i - 8..i] != t[i - 8..i] && q[a..a + 8] != t[b..b + 8] { return None; }
        }
        let prefix = crate::wavefront::matching_words::<false>(q, t);
        let suffix = short - prefix - usize::from(n == m);
        if q[n - suffix..] != t[m - suffix..] { return None; }
        let price = if n != m {
            // A run of the entire length difference attains the drift bound.
            self.gap_cost(n.abs_diff(m))?
        } else {
            // Replacing a substitution by gaps requires both directions.
            if self.gap_cost(1).is_some_and(|g| g.saturating_mul(2) < self.mismatch) { return None; }
            self.mismatch
        };
        Some((price, prefix, suffix))
    }

    /// Minimum cost, without traceback. See [`Aligner`] for errors.
    pub fn score(&mut self, query: &[u8], target: &[u8], mode: Mode) -> Result<usize, Error> {
        self.score_at_most(query, target, mode, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// Like [`Self::score`], returning `None` only if the cost exceeds `k`.
    pub fn score_at_most(
        &mut self, query: &[u8], target: &[u8], mode: Mode, k: usize,
    ) -> Result<Option<usize>, Error> {
        if let Some((price, _, _)) = self.literal(query, target, mode) {
            return Ok(price.checked_mul(self.unit).filter(|&paid| paid <= k));
        }
        self.price(query, target, mode, k)
    }

    #[inline(never)]
    fn price(
        &mut self, query: &[u8], target: &[u8], mode: Mode, k: usize,
    ) -> Result<Option<usize>, Error> {
        // Rounding down keeps the cutoff inclusive. Every returned cost
        // is at most k / unit, so conversion back cannot overflow.
        Ok(self.search::<false>(query, target, mode, k / self.unit, None)?.map(|hit| hit.score * self.unit))
    }

    /// Minimum cost and aligned ranges, without counting matches or tracing a path.
    /// With a pinned start or end this takes one rolling search. Otherwise a
    /// second search works backwards from the optimal end, bounded by the score.
    ///
    /// Like [`Self::align`], prefer the earliest target end, then the latest
    /// query end. For that endpoint prefer the latest target start, then the
    /// earliest query start. On tied starts this can differ from traceback,
    /// which breaks ties by edit operation. See [`Aligner`] for errors.
    ///
    /// ```
    /// use bitfront::affine::{Aligner, Location, Mode};
    /// let mut a = Aligner::new(2, 3, 1)?;
    /// let hit = a.locate(b"ACGTAC", b"TTACGATACGG", Mode::Infix)?;
    /// assert_eq!(hit, Location { score: 4, query: 0..6, target: 2..9 });
    /// # Ok::<(), bitfront::affine::Error>(())
    /// ```
    pub fn locate(&mut self, query: &[u8], target: &[u8], mode: Mode) -> Result<Location, Error> {
        self.locate_at_most(query, target, mode, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// Like [`Self::locate`], with an inclusive penalty cutoff. Returns `None`
    /// only when the minimum cost exceeds `k`, even if it exceeds `usize::MAX`.
    ///
    /// ```
    /// use bitfront::affine::{Aligner, Mode};
    /// let mut a = Aligner::new(2, 5, 1)?;
    /// assert_eq!(a.locate_at_most(b"ACGT", b"__ACCT", Mode::Suffix, 1)?, None);
    /// let hit = a.locate_at_most(b"ACGT", b"__ACCT", Mode::Suffix, 2)?.unwrap();
    /// assert_eq!((hit.score, hit.target), (2, 2..6));
    /// # Ok::<(), bitfront::affine::Error>(())
    /// ```
    pub fn locate_at_most(
        &mut self, query: &[u8], target: &[u8], mode: Mode, k: usize,
    ) -> Result<Option<Location>, Error> {
        if matches!(mode, Mode::Global) {
            return Ok(self.score_at_most(query, target, mode, k)?.map(|score| Location {
                score, query: 0..query.len(), target: 0..target.len(),
            }));
        }
        let Some(mut hit) = self.location(query, target, mode, k / self.unit)? else { return Ok(None) };
        hit.score *= self.unit;
        Ok(Some(hit))
    }

    /// Cost, ranges and matching byte count, without allocating runs. See [`Aligner`] for errors.
    #[inline(always)]
    pub fn summary(&mut self, query: &[u8], target: &[u8], mode: Mode) -> Result<Summary, Error> {
        self.summary_at_most(query, target, mode, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// Like [`Self::summary`], returning `None` only if the cost exceeds `k`.
    #[inline(always)]
    pub fn summary_at_most(
        &mut self, query: &[u8], target: &[u8], mode: Mode, k: usize,
    ) -> Result<Option<Summary>, Error> {
        if let Some((price, prefix, suffix)) = self.literal(query, target, mode) {
            if price > k / self.unit { return Ok(None); }
            return Ok(Some(Summary {
                score: price * self.unit, query: 0..query.len(), target: 0..target.len(), matches: prefix + suffix,
            }));
        }
        self.statistics(query, target, mode, k)
    }

    #[inline(never)]
    fn statistics(
        &mut self, query: &[u8], target: &[u8], mode: Mode, k: usize,
    ) -> Result<Option<Summary>, Error> {
        let Some(hit) = self.search::<true>(query, target, mode, k / self.unit, None)? else { return Ok(None) };
        let mut summary = self.trace(query, target, hit, None)?;
        summary.score *= self.unit;
        Ok(Some(summary))
    }

    /// Return one optimal alignment with its runs. On ties prefer the earliest
    /// target end, then the latest query end. The start need not agree with
    /// [`Self::locate`]. See [`Aligner`] for errors.
    #[inline(always)]
    pub fn align(&mut self, query: &[u8], target: &[u8], mode: Mode) -> Result<Alignment, Error> {
        self.align_at_most(query, target, mode, usize::MAX)?.ok_or(Error::ScoreOverflow)
    }

    /// Like [`Self::align`], returning `None` only if the cost exceeds `k`.
    #[inline(always)]
    pub fn align_at_most(
        &mut self, query: &[u8], target: &[u8], mode: Mode, k: usize,
    ) -> Result<Option<Alignment>, Error> {
        if let Some((price, prefix, suffix)) = self.literal(query, target, mode) {
            if price > k / self.unit { return Ok(None); }
            let (n, m) = (query.len(), target.len());
            let mut runs = Vec::new();
            if n.max(m) != 0 {
                #[cfg(test)]
                tests::path_work();
                runs.try_reserve_exact(3)?;
                let mut emit = |op, len| if len != 0 { runs.push(Run { op, len }); };
                emit(Op::Match, prefix);
                if n != m {
                    emit(if n > m { Op::Insert } else { Op::Delete }, n.abs_diff(m));
                } else if price != 0 {
                    emit(Op::Mismatch, 1);
                }
                emit(Op::Match, suffix);
            }
            return Ok(Some(Alignment { score: price * self.unit, query: 0..n, target: 0..m, runs }));
        }
        self.reconstruct(query, target, mode, k)
    }

    #[inline(never)]
    fn reconstruct(
        &mut self, query: &[u8], target: &[u8], mode: Mode, k: usize,
    ) -> Result<Option<Alignment>, Error> {
        let mut runs = Vec::new();
        let Some(hit) = self.search::<true>(query, target, mode, k / self.unit, Some(&mut runs))? else { return Ok(None) };
        let Summary { score, query, target, .. } = self.trace(query, target, hit, Some(&mut runs))?;
        runs.reverse();
        Ok(Some(Alignment { score: score * self.unit, query, target, runs }))
    }
}
