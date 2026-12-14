use super::Alphabet;
use std::{convert::Infallible, fmt, io};

/// A rejected pattern panel or a failure while aligning a record.
/// A successful search with no matches is not an error.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// No patterns were supplied.
    EmptyPanel,
    /// The inclusive cutoff must be smaller than every pattern's length.
    InvalidCutoff {
        pattern_index: usize,
        pattern_len: usize,
        cutoff: usize,
    },
    /// The pattern contains a byte outside the selected alphabet.
    InvalidPattern { pattern_index: usize, alphabet: Alphabet },
    /// The pattern contains a byte with no defined complement.
    InvalidReverseComplement { pattern_index: usize },
    /// `max_n_frac` is not in `0..=1`.
    InvalidMaxNFrac,
    /// The overhang cost is not in `0..=1`.
    InvalidOverhangCost,
    /// An alignment could not be computed.
    Alignment(crate::Error),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyPanel => f.write_str("empty pattern panel"),
            Self::InvalidCutoff { pattern_index, .. } => {
                write!(f, "pattern {pattern_index}: cutoff must be less than pattern length")
            }
            Self::InvalidPattern { pattern_index, .. } => {
                write!(f, "pattern {pattern_index}: invalid sequence for alphabet; use literal for byte matching")
            }
            Self::InvalidReverseComplement { pattern_index } => {
                write!(f, "pattern {pattern_index}: cannot reverse-complement non-DNA bytes")
            }
            Self::InvalidMaxNFrac => f.write_str("maximum N fraction must be between 0 and 1"),
            Self::InvalidOverhangCost => f.write_str("overhang cost must be between 0 and 1"),
            Self::Alignment(error) => error.fmt(f),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Alignment(error) => Some(error),
            _ => None,
        }
    }
}

impl From<crate::Error> for Error {
    fn from(error: crate::Error) -> Self {
        Self::Alignment(error)
    }
}

impl From<Error> for io::Error {
    fn from(error: Error) -> Self {
        match error {
            Error::Alignment(_) => Self::other(error),
            _ => Self::new(io::ErrorKind::InvalidInput, error),
        }
    }
}

/// Failure of [`super::Searcher::visit_batch`]. The visitor's error type
/// need not implement any traits, be `'static`, or cross threads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VisitError<E> {
    /// Searching or tracing a result failed.
    Search(Error),
    /// The visitor stopped delivery by returning this error.
    Visitor(E),
}

impl<E: fmt::Display> fmt::Display for VisitError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Search(error) => error.fmt(f),
            Self::Visitor(error) => error.fmt(f),
        }
    }
}

impl<E: std::error::Error + 'static> std::error::Error for VisitError<E> {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Search(error) => Some(error),
            Self::Visitor(error) => Some(error),
        }
    }
}

impl<E> From<Error> for VisitError<E> {
    fn from(error: Error) -> Self {
        Self::Search(error)
    }
}

impl From<VisitError<Infallible>> for Error {
    fn from(error: VisitError<Infallible>) -> Self {
        let VisitError::Search(error) = error;
        error
    }
}

impl From<VisitError<io::Error>> for io::Error {
    fn from(error: VisitError<io::Error>) -> Self {
        match error {
            VisitError::Search(error) => error.into(),
            VisitError::Visitor(error) => error,
        }
    }
}
