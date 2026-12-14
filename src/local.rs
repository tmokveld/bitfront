//! Exact local alignment of literal bytes. Use [`Aligner`] for configurable
//! match rewards and affine gap penalties. The free functions use +2 for a
//! match, −1 for a mismatch and −2 per gap byte. Both inputs may be clipped.
//! Scores are similarities to **maximize**, not edit distances. A minimum
//! score is inclusive; a miss is `Ok(None)`. Ties are not canonical.
//!
//! The empty alignment has score zero and ranges `0..0` on both inputs.
//! With the fixed scores the ceiling is twice the shorter length. The wavefront is
//! most useful when few bytes are clipped and the aligned spans are similar:
//! each clipped byte costs one search level and each edit costs three.
//! For dense edits or long flanks the search can switch to banded SIMD
//! Smith–Waterman. Both searches use linear scratch space for locations;
//! worst-case search time is quadratic. The combined length must be below
//! `i32::MAX`. Unrepresentable dimensions or buffers return
//! [`Error::InputTooLong`] or, for [`Aligner`], [`AffineError::InputTooLong`].
//!
//! ```
//! use bitfront::{local, AlignmentSteps, CigarFormat, MappedPosition};
//!
//! let (q, t) = (b"xxABCDEFy", b"zABC!DEFww");
//! let hit = local::align_at_least(q, t, 10)?.unwrap();
//! assert_eq!((hit.score, hit.edits), (10, 1));
//! assert_eq!((&hit.query, &hit.target), (&(2..8), &(1..8)));
//! assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "3=1D3=");
//! assert_eq!(hit.target_to_query(4), Some(MappedPosition::Gap(5)));
//! assert_eq!(local::score_at_least(q, t, 11)?, None);
//! # Ok::<(), bitfront::Error>(())
//! ```

use crate::{Cigar, CigarFormat, Error, Op, Run};
use std::ops::Range;

mod affine;
mod simd;
mod trace;
mod wavefront;
pub use affine::{AffineAlignment, AffineError, AffineLocation, Aligner};
use wavefront::Probe;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Scoring {
    reward: usize,
    mismatch: usize,
    open: usize,
    extend: usize,
}

impl Scoring {
    const FIXED: Self = Self { reward: 2, mismatch: 1, open: 0, extend: 2 };
}

#[derive(Default)]
struct Hit<T> {
    score: i32,
    start: T,
    query_end: i32,
    target_end: i32,
}

/// One optimal pair of substrings, without an edit path.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Location {
    /// Maximum local similarity: `query.len() + target.len() - 3 * edits` on these ranges.
    pub score: usize,
    /// Half-open byte range in the original query.
    pub query: Range<usize>,
    /// Half-open byte range in the original target.
    pub target: Range<usize>,
    /// Exact Levenshtein distance between the selected substrings.
    pub edits: usize,
}

/// One optimal local path. Use [`crate::AlignmentSteps`] for original input coordinates.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Alignment {
    /// Maximum local similarity, not the number of edits.
    pub score: usize,
    /// Half-open byte range in the original query.
    pub query: Range<usize>,
    /// Half-open byte range in the original target.
    pub target: Range<usize>,
    /// Total number of mismatches and gap bytes.
    pub edits: usize,
    /// Coalesced runs in forward order, excluding all four clipped ends.
    pub runs: Vec<Run>,
}

impl Alignment {
    /// Format the aligned columns without padding for clipped bytes.
    pub fn cigar(&self, format: CigarFormat) -> Cigar<'_> {
        Cigar::from_runs(&self.runs, format)
    }
}

/// Maximum local similarity without retaining starts or reconstructing a path.
pub fn score(query: &[u8], target: &[u8]) -> Result<usize, Error> {
    Ok(score_at_least(query, target, 0)?.expect("the empty alignment scores zero"))
}

/// Return the exact [`score`] if it is at least `minimum`, otherwise `None`.
pub fn score_at_least(query: &[u8], target: &[u8], minimum: usize) -> Result<Option<usize>, Error> {
    Ok(match wavefront::probe(query, target, minimum, |_, _| ())? {
        Probe::Done(hit) => hit.map(|h| h.score as usize),
        Probe::Switch(floor) => simd::search::<false>(query, target, floor)?.map(|h| h.score as usize),
    })
}

/// Maximum local similarity and one optimal pair of ranges, without traceback.
pub fn locate(query: &[u8], target: &[u8]) -> Result<Location, Error> {
    Ok(locate_at_least(query, target, 0)?.expect("the empty alignment scores zero"))
}

/// Like [`locate`], returning `None` only if the maximum similarity is below `minimum`.
pub fn locate_at_least(query: &[u8], target: &[u8], minimum: usize) -> Result<Option<Location>, Error> {
    let hit = match wavefront::probe(query, target, minimum, |i, j| (i, j))? {
        Probe::Done(hit) => hit,
        Probe::Switch(floor) => simd::search::<true>(query, target, floor)?,
    };
    Ok(hit.map(|h| {
        let query = h.start.0 as usize..h.query_end as usize;
        let target = h.start.1 as usize..h.target_end as usize;
        let score = h.score as usize;
        let edits = (query.len() + target.len() - score) / 3;
        Location { score, query, target, edits }
    }))
}

/// Return one optimal path between substrings of `query` and `target`.
pub fn align(query: &[u8], target: &[u8]) -> Result<Alignment, Error> {
    Ok(align_at_least(query, target, 0)?.expect("the empty alignment scores zero"))
}

/// Like [`align`], returning `None` only if the maximum similarity is below `minimum`.
pub fn align_at_least(query: &[u8], target: &[u8], minimum: usize) -> Result<Option<Alignment>, Error> {
    let Some(Location { score, query: q, target: t, edits }) = locate_at_least(query, target, minimum)? else {
        return Ok(None);
    };
    // With the ranges fixed, any cheaper global path would strictly improve
    // the local score. Only the runs are slice-relative; keep both origins.
    let runs = if edits == 0 {
        let mut runs = Vec::new();
        crate::alignment::push_run(&mut runs, Op::Match, q.len())?;
        runs
    } else {
        crate::align_at_most(&query[q.clone()], &target[t.clone()], edits)?
            .expect("the local optimum supplies the exact global distance").runs
    };
    Ok(Some(Alignment { score, query: q, target: t, edits, runs }))
}
