//! Public alignment values. Backend conversions stay private: even a public
//! `From` implementation would tie callers to a particular backend version.

use std::{collections::TryReserveError, fmt, ops::Range};

/// Failure to compute a Levenshtein or local alignment. Missing an inclusive
/// score cutoff is a successful search with no result, not an error.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// The required dimensions, band arithmetic or buffers cannot be accommodated.
    InputTooLong,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InputTooLong => f.write_str(
                "alignment dimensions, band arithmetic, or required storage exceed available limits",
            ),
        }
    }
}

impl std::error::Error for Error {}

impl From<TryReserveError> for Error {
    fn from(_: TryReserveError) -> Self {
        Self::InputTooLong
    }
}

impl Error {
    pub(crate) fn from_edlib(error: rust_edlib::AlignError) -> Self {
        match error {
            rust_edlib::AlignError::InputTooLong => Self::InputTooLong,
        }
    }
}

/// One optimal placement of the entire query, without an edit path.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Location {
    /// Minimum Levenshtein distance.
    pub score: usize,
    /// Half-open byte range in the original target. May be empty.
    pub target: Range<usize>,
}

/// One edit-path operation, with the query as read and the target as reference.
#[repr(u8)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    /// Consume one matching byte from each input.
    Match = 0,
    /// Consume only a query byte.
    Insert = 1,
    /// Consume only a target byte.
    Delete = 2,
    /// Consume one mismatched byte from each input.
    Mismatch = 3,
}

/// A positive number of consecutive operations of the same kind.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Run {
    /// Operation repeated by this run.
    pub op: Op,
    /// Number of unit operations.
    pub len: usize,
}

/// An owned path in forward order. Pairwise alignment consumes the entire
/// query. Tied paths and spans are not canonical. An empty target span can
/// still have query-only operations. See [`crate::AlignmentSteps`] for mapping.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Alignment {
    /// Sum of non-match run lengths, plus any clip costs in [`crate::search`].
    pub score: usize,
    /// Half-open byte range in the original target, excluding free flanks.
    pub target: Range<usize>,
    /// Positive-length, coalesced runs, including matches but not clipped bytes.
    pub runs: Vec<Run>,
}

impl Alignment {
    /// Format the aligned runs without expanding them into individual edits.
    pub fn cigar(&self, format: CigarFormat) -> Cigar<'_> {
        Cigar::from_runs(&self.runs, format)
    }

    pub(crate) fn exact(target: Range<usize>) -> Result<Self, Error> {
        let mut runs = Vec::new();
        if !target.is_empty() {
            runs.try_reserve_exact(1)?;
            runs.push(Run { op: Op::Match, len: target.len() });
        }
        Ok(Self { score: 0, target, runs })
    }

    pub(crate) fn from_edlib(
        result: Result<Option<rust_edlib::RunAlignment>, rust_edlib::AlignError>,
    ) -> Result<Option<Self>, Error> {
        use rust_edlib::EditOperation;
        let convert = |run: rust_edlib::Run| Run {
            op: match run.op {
                EditOperation::Match => Op::Match,
                EditOperation::Insert => Op::Insert,
                EditOperation::Delete => Op::Delete,
                EditOperation::Mismatch => Op::Mismatch,
            },
            len: run.len,
        };
        Ok(result.map_err(Error::from_edlib)?.map(|hit| Self {
            score: hit.score,
            target: hit.target,
            // Consuming the vector lets collect reuse its allocation without
            // relying on matching layouts or discriminants for correctness.
            runs: hit.runs.into_iter().map(convert).collect(),
        }))
    }
}

/// How to encode aligned byte pairs in a CIGAR string.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CigarFormat {
    /// Merge adjacent matches and mismatches into `M` runs.
    Standard,
    /// Use `=` for matches and `X` for mismatches.
    Extended,
}

/// A borrowed CIGAR formatter for an alignment path. Formatting writes
/// directly to the destination in one pass over the runs, with no allocation.
#[derive(Clone, Copy, Debug)]
pub struct Cigar<'a> {
    runs: &'a [Run],
    format: CigarFormat,
}

impl<'a> Cigar<'a> {
    /// Merge adjacent runs with the same output code. An empty path prints `""`.
    pub fn from_runs(runs: &'a [Run], format: CigarFormat) -> Self {
        Self { runs, format }
    }
}

impl fmt::Display for Cigar<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let code = |run: &Run| {
            let op = match (run.op, self.format) {
                (Op::Insert, _) => 'I',
                (Op::Delete, _) => 'D',
                (Op::Match | Op::Mismatch, CigarFormat::Standard) => 'M',
                (Op::Match, CigarFormat::Extended) => '=',
                (Op::Mismatch, CigarFormat::Extended) => 'X',
            };
            (op, run.len)
        };
        let mut runs = self.runs.iter().map(code).peekable();
        while let Some((code, len)) = runs.next() {
            // A caller-supplied slice can merge more than usize::MAX operations.
            let mut total = len as u128;
            while let Some((_, n)) = runs.next_if(|&(next, _)| next == code) {
                total += n as u128;
            }
            write!(f, "{total}{code}")?;
        }
        Ok(())
    }
}
