use crate::{Alignment, Op, Run, affine, local};
use std::{ops::Range, slice};

/// The half-open byte ranges consumed by one run. An insertion has an empty
/// target range; a deletion has an empty query range. The empty range marks
/// the position of the gap in that sequence.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Step {
    pub op: Op,
    pub query: Range<usize>,
    pub target: Range<usize>,
}

/// Where one aligned byte falls in the other input.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MappedPosition {
    /// Zero-based index of the paired byte, whether equal or mismatched.
    Byte(usize),
    /// Boundary before this index. Zero is before the first byte and the
    /// input length is after the last byte. Every byte in a gap maps here.
    Gap(usize),
}

/// Walk or project an alignment path in zero-based, original input
/// coordinates. Free overhangs are excluded. Paid terminal gaps are ordinary
/// steps. Each lookup scans only as far as necessary, at most once per run,
/// with constant space and no allocation.
///
/// A range covers the columns from its first through its last source byte.
/// It includes destination-only bytes **between** them, not those immediately
/// before or after. A range wholly inside a gap gives an empty range at the
/// gap boundary. Empty, reversed or partly unaligned source ranges give `None`.
///
/// ```
/// use bitfront::{AlignmentSteps, Op};
/// let hit = bitfront::suffix_align(b"ACGT", b"__ACGT")?;
/// let step = hit.steps().next().unwrap();
/// assert_eq!((step.op, step.query, step.target), (Op::Match, 0..4, 2..6));
/// # Ok::<(), bitfront::Error>(())
/// ```
///
/// ```
/// use bitfront::{AlignmentSteps, MappedPosition::{Byte, Gap}};
/// let hit = bitfront::infix_align(b"ACGTAC", b"TTACGATACGG")?;
/// assert_eq!(hit.query_to_target(3), Some(Byte(6)));
/// assert_eq!(hit.target_to_query(5), Some(Gap(3)));
/// assert_eq!(hit.target_to_query(1), None); // free prefix
/// assert_eq!(hit.project_query_range(2..4), Some(4..7));
/// assert_eq!(hit.project_target_range(5..6), Some(3..3));
/// # Ok::<(), bitfront::Error>(())
/// ```
pub trait AlignmentSteps {
    /// Yield one step per run without allocating or expanding runs into columns.
    fn steps(&self) -> Steps<'_>;

    /// Count operations on this path in one pass. Pass the **original** input
    /// lengths, including free overhangs, for coverage. A ratio with a zero
    /// denominator is `None`. Tied optimal paths can have different counts.
    ///
    /// ```
    /// use bitfront::AlignmentSteps;
    /// let hit = bitfront::infix_align(b"ACGT", b"__ACGT__")?;
    /// let stats = hit.stats(4, 8);
    /// assert_eq!((stats.matches, stats.edits), (4, 0));
    /// assert_eq!((stats.identity, stats.target_coverage), (Some(1.0), Some(0.5)));
    /// # Ok::<(), bitfront::Error>(())
    /// ```
    fn stats(&self, query_len: usize, target_len: usize) -> crate::AlignmentStats {
        crate::AlignmentStats::from_runs(self.steps().runs.as_slice(), query_len, target_len)
    }

    /// Map a query byte to a target byte or gap. Returns `None` for a free
    /// overhang or an out-of-bounds index, including the exclusive end.
    fn query_to_target(&self, position: usize) -> Option<MappedPosition> {
        self.steps().mapped::<true>(position)
    }

    /// Map a target byte to a query byte or gap. Returns `None` for a free
    /// overhang or an out-of-bounds index, including the exclusive end.
    fn target_to_query(&self, position: usize) -> Option<MappedPosition> {
        self.steps().mapped::<false>(position)
    }

    /// Project a nonempty, fully aligned half-open query range onto the target.
    /// Includes internal deletions; see [`AlignmentSteps`] for edge conventions.
    fn project_query_range(&self, range: Range<usize>) -> Option<Range<usize>> {
        self.steps().project::<true>(range)
    }

    /// Project a nonempty, fully aligned half-open target range onto the query.
    /// Includes internal insertions; see [`AlignmentSteps`] for edge conventions.
    fn project_target_range(&self, range: Range<usize>) -> Option<Range<usize>> {
        self.steps().project::<false>(range)
    }
}

impl AlignmentSteps for Alignment {
    fn steps(&self) -> Steps<'_> {
        Steps::from_runs(&self.runs, 0, self.target.start)
    }
}

impl AlignmentSteps for affine::Alignment {
    fn steps(&self) -> Steps<'_> {
        Steps::from_runs(&self.runs, self.query.start, self.target.start)
    }
}

impl AlignmentSteps for local::Alignment {
    fn steps(&self) -> Steps<'_> {
        Steps::from_runs(&self.runs, self.query.start, self.target.start)
    }
}

impl AlignmentSteps for local::AffineAlignment {
    fn steps(&self) -> Steps<'_> {
        Steps::from_runs(&self.runs, self.query.start, self.target.start)
    }
}

/// Borrowed run iterator returned by [`AlignmentSteps::steps`].
#[derive(Clone, Debug)]
pub struct Steps<'a> {
    runs: slice::Iter<'a, Run>,
    query: usize,
    target: usize,
}

impl<'a> Steps<'a> {
    /// Walk a run slice with explicit starting offsets, e.g. after trimming a
    /// path. Each offset plus the corresponding consumed length must fit `usize`.
    pub fn from_runs(runs: &'a [Run], query_start: usize, target_start: usize) -> Self {
        Self { runs: runs.iter(), query: query_start, target: target_start }
    }

    fn mapped<const QUERY: bool>(self, position: usize) -> Option<MappedPosition> {
        let span = self.project::<QUERY>(position..position.checked_add(1)?)?;
        Some(if span.is_empty() {
            MappedPosition::Gap(span.start)
        } else {
            MappedPosition::Byte(span.start)
        })
    }

    fn project<const QUERY: bool>(self, range: Range<usize>) -> Option<Range<usize>> {
        let first = if QUERY { self.query } else { self.target };
        if range.is_empty() || range.start < first {
            return None;
        }
        let mut start = None;
        for step in self {
            let (src, dst) = if QUERY { (step.query, step.target) } else { (step.target, step.query) };
            if src.end <= range.start { continue; }
            // Both boundaries map to the same offset in a gap. Stop on the
            // last source byte's run, before any following destination-only run.
            let boundary = |p| if dst.is_empty() { dst.start } else { dst.start + (p - src.start) };
            let start = *start.get_or_insert_with(|| boundary(range.start));
            if range.end <= src.end {
                return Some(start..boundary(range.end));
            }
        }
        None
    }
}

impl Iterator for Steps<'_> {
    type Item = Step;

    #[inline]
    fn next(&mut self) -> Option<Step> {
        let &Run { op, len } = self.runs.next()?;
        let (q, t) = (self.query, self.target);
        if op != Op::Delete { self.query += len; }
        if op != Op::Insert { self.target += len; }
        Some(Step { op, query: q..self.query, target: t..self.target })
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.runs.size_hint()
    }
}

impl ExactSizeIterator for Steps<'_> {}
impl std::iter::FusedIterator for Steps<'_> {}
