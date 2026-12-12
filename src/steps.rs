use crate::{Alignment, Op, Run, affine};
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

/// Walk a Levenshtein or affine path in the original input coordinates.
/// Free overhangs are excluded. Paid terminal gaps are ordinary steps.
///
/// ```
/// use bitfront::{AlignmentSteps, Op};
/// let hit = bitfront::suffix_align(b"ACGT", b"__ACGT")?;
/// let step = hit.steps().next().unwrap();
/// assert_eq!((step.op, step.query, step.target), (Op::Match, 0..4, 2..6));
/// # Ok::<(), bitfront::Error>(())
/// ```
pub trait AlignmentSteps {
    /// Yield one step per run without allocating or expanding runs into columns.
    fn steps(&self) -> Steps<'_>;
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
