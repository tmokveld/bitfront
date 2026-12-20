//! Exact local alignment of literal bytes. Use [`Aligner`] for configurable
//! match rewards and one- or two-piece affine gaps. The free functions use +2 for a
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

use crate::{Cigar, CigarFormat, Error, Op, Run, affine::Gap};
use std::ops::Range;

mod affine;
mod simd;
mod trace;
mod wavefront;
mod window;
pub use affine::{AffineAlignment, AffineError, AffineLocation, Aligner};
use wavefront::Probe;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Scoring {
    reward: usize,
    mismatch: usize,
    gaps: [Gap; 2],
}

impl Scoring {
    const FIXED: Self = Self { reward: 2, mismatch: 1, gaps: [Gap { open: 0, extend: 2 }; 2] };

    fn gap(self, len: usize) -> u128 {
        let [a, b] = self.gaps.map(|g| g.open as u128 + g.extend as u128 * len as u128);
        a.min(b)
    }

    // Witness a score, not an endpoint. Try one-byte shifts supported by
    // five equal bytes and clip the unexamined tail. Charging adjacent
    // gaps separately can only *underestimate* the score of their union.
    // A failed lookahead stops the trial, never the exact search.
    fn witness(self, mut q: &[u8], mut t: &[u8]) -> usize {
        let gap = self.gaps[0].open.saturating_add(self.gaps[0].extend);
        let (mut score, mut best) = (0, 0);
        loop {
            let same = crate::wavefront::matching_words::<false>(q, t);
            score += same * self.reward;
            best = best.max(score);
            q = &q[same..];
            t = &t[same..];
            if q.len().min(t.len()) < 6 { return best; }
            if q[1..6] == t[1..6] {
                q = &q[1..];
                t = &t[1..];
                score = score.saturating_sub(self.mismatch);
            } else if q[1..6] == t[..5] {
                q = &q[1..];
                score = score.saturating_sub(gap);
            } else if t[1..6] == q[..5] {
                t = &t[1..];
                score = score.saturating_sub(gap);
            } else {
                return best;
            }
        }
    }
}

#[derive(Default)]
struct Hit<T> {
    score: i32,
    start: T,
    query_end: i32,
    target_end: i32,
}

// A nonempty optimum starts and ends with a match: dropping a terminal
// mismatch or gap strictly improves it. Remove only bytes absent from the
// *entire* opposite input. Usually the two endpoint probes suffice and
// there is no need to build an alphabet.
fn matchable(a: &[u8], b: &[u8]) -> Range<usize> {
    if a.len() < 32 || b.is_empty() { return 0..a.len(); }
    let absent = |x| memchr::memchr(x, b).is_none();
    if (a[0] == b[0] || !absent(a[0])) && (a.last() == b.last() || !absent(a[a.len() - 1])) {
        return 0..a.len();
    }
    let mut seen = [false; 256];
    for &x in b { seen[x as usize] = true; }
    let present = |&x: &u8| seen[x as usize];
    let Some(first) = a.iter().position(present) else { return 0..0 };
    first..a.iter().rposition(present).unwrap() + 1
}

fn cores(q: &[u8], t: &[u8], minimum: usize, reward: usize) -> Result<(Range<usize>, Range<usize>), Error> {
    if !crate::wavefront::coordinates_fit(q.len(), t.len()) { return Err(Error::InputTooLong); }
    // Leave a trivially impossible request to the existing constant-time
    // cutoff check, without touching the inputs to find their alphabets.
    if minimum > q.len().min(t.len()).saturating_mul(reward) { return Ok((0..q.len(), 0..t.len())); }
    let query = matchable(q, t);
    let target = matchable(t, &q[query.clone()]);
    Ok((query, target))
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
    FixedAligner::default().score_at_least(query, target, minimum)
}

/// Maximum local similarity and one optimal pair of ranges, without traceback.
pub fn locate(query: &[u8], target: &[u8]) -> Result<Location, Error> {
    Ok(locate_at_least(query, target, 0)?.expect("the empty alignment scores zero"))
}

/// Like [`locate`], returning `None` only if the maximum similarity is below `minimum`.
pub fn locate_at_least(query: &[u8], target: &[u8], minimum: usize) -> Result<Option<Location>, Error> {
    FixedAligner::default().locate_at_least(query, target, minimum)
}

/// Return one optimal path between substrings of `query` and `target`.
pub fn align(query: &[u8], target: &[u8]) -> Result<Alignment, Error> {
    Ok(align_at_least(query, target, 0)?.expect("the empty alignment scores zero"))
}

/// Like [`align`], returning `None` only if the maximum similarity is below `minimum`.
pub fn align_at_least(query: &[u8], target: &[u8], minimum: usize) -> Result<Option<Alignment>, Error> {
    FixedAligner::default().align_at_least(query, target, minimum)
}

// Free functions use temporary storage per stage. Workers also retain the
// wavefront spills and the unit-cost traceback used to recover fixed spans.
#[derive(Default)]
pub(crate) struct FixedAligner {
    simd: simd::Workspace,
    cache: Option<FixedCache>,
}

struct FixedCache {
    scores: wavefront::Spills<()>,
    locations: wavefront::Spills<(i32, i32)>,
    global: crate::alignment::Scratch,
}

impl FixedAligner {
    pub(crate) fn reusable() -> Self {
        Self {
            simd: Default::default(),
            cache: Some(FixedCache {
                scores: Default::default(),
                locations: Default::default(),
                global: crate::alignment::Scratch::reusable(),
            }),
        }
    }

    pub(crate) fn score_at_least(&mut self, query: &[u8], target: &[u8], minimum: usize) -> Result<Option<usize>, Error> {
        let (q, t) = cores(query, target, minimum, 2)?;
        let (query, target) = (&query[q], &target[t]);
        let spills = self.cache.as_mut().map(|c| &mut c.scores);
        Ok(match wavefront::probe(query, target, minimum, spills, |_, _| ())? {
            Probe::Done(hit) => hit.map(|h| h.score as usize),
            Probe::Switch(floor) => self.simd.search::<false, 0>(query, target, floor, Scoring::FIXED, None)?
                .map(|h| h.score as usize),
        })
    }

    pub(crate) fn locate_at_least(&mut self, query: &[u8], target: &[u8], minimum: usize) -> Result<Option<Location>, Error> {
        self.location(query, target, minimum, None)
    }

    fn location(
        &mut self, query: &[u8], target: &[u8], minimum: usize, runs: Option<&mut Vec<Run>>,
    ) -> Result<Option<Location>, Error> {
        let (q, t) = cores(query, target, minimum, 2)?;
        let (query, target) = (&query[q.clone()], &target[t.clone()]);
        let spills = self.cache.as_mut().map(|c| &mut c.locations);
        let hit = match wavefront::probe(query, target, minimum, spills, |i, j| (i, j))? {
            Probe::Done(hit) => hit,
            Probe::Switch(floor) => self.simd.search::<true, 0>(query, target, floor, Scoring::FIXED, runs)?,
        };
        Ok(hit.map(|h| {
            let score = h.score as usize;
            let (i, j) = if score == 0 { (0, 0) } else { (q.start, t.start) };
            let query = i + h.start.0 as usize..i + h.query_end as usize;
            let target = j + h.start.1 as usize..j + h.target_end as usize;
            let edits = (query.len() + target.len() - score) / 3;
            Location { score, query, target, edits }
        }))
    }

    pub(crate) fn align_at_least(&mut self, query: &[u8], target: &[u8], minimum: usize) -> Result<Option<Alignment>, Error> {
        let mut runs = Vec::new();
        let Some(Location { score, query: q, target: t, edits }) = self.location(query, target, minimum, Some(&mut runs))? else {
            return Ok(None);
        };
        // With the ranges fixed, any cheaper global path would strictly improve
        // the local score. Only the runs are slice-relative; keep both origins.
        if edits == 0 {
            crate::alignment::push_run(&mut runs, Op::Match, q.len())?;
        } else if runs.is_empty() {
            let (x, y) = (&query[q.clone()], &target[t.clone()]);
            let path = if let Some(cache) = &mut self.cache {
                crate::alignment::search::<false, false>(x, y, Some(edits), &mut cache.global)?
            } else {
                // Don't overlap a one-shot SIMD search with global traceback.
                self.simd = simd::Workspace::default();
                crate::align_at_most(x, y, edits)?
            };
            runs = path.expect("the local optimum supplies the exact global distance").runs;
        }
        Ok(Some(Alignment { score, query: q, target: t, edits, runs }))
    }
}
