//! The original vote retains its graph error type. New requests can
//! also fail on an invalid walk, an excluded path or a scoring error.
use super::Edge;
use std::{convert::Infallible, error::Error, fmt};

/// Failure to estimate a template or select or validate a consensus. Positions are zero-based.
/// A missing final edge has position equal to the number of byte IDs.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum ConsensusError<E = Infallible> {
    /// Unknown node or explicit source or sink in a submitted walk.
    InvalidNode { position: usize, id: usize },
    /// A walk revisits a byte node.
    RepeatedNode { position: usize, id: usize },
    /// More IDs than there are byte nodes. Identifies the first excess ID.
    WalkTooLong { position: usize, id: usize },
    /// The graph has no such transition, including at either endpoint.
    MissingEdge { position: usize, from: usize, to: usize },
    /// The eligible edges contain no complete source-to-sink walk.
    NoPath,
    /// A transition score or an accumulated score did not fit in i128.
    ScoreOverflow,
    /// Dimensions, counts or required storage could not be accommodated.
    InputTooLong,
    /// Template estimation needs at least one read. An empty read is valid.
    NoReads,
    /// Graph construction failed before estimation.
    Construction(super::Error),
    /// A dimension exceeds the budget for template estimation or robust consensus.
    RobustLimit { resource: &'static str, limit: usize },
    /// The caller's scoring function returned an error on this edge.
    Scorer { edge: Edge, error: E },
}

impl<E: fmt::Display> fmt::Display for ConsensusError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidNode { position, id } =>
                write!(f, "invalid byte node {id} at position {position}"),
            Self::RepeatedNode { position, id } =>
                write!(f, "repeated byte node {id} at position {position}"),
            Self::WalkTooLong { position, id } =>
                write!(f, "too many walk IDs, excess node {id} at position {position}"),
            Self::MissingEdge { position, from, to } =>
                write!(f, "missing edge {from} -> {to} at position {position}"),
            Self::NoPath => f.write_str("no complete path remains after filtering edges"),
            Self::ScoreOverflow => f.write_str("consensus score exceeds the signed 128-bit range"),
            Self::InputTooLong => super::Error::InputTooLong.fmt(f),
            Self::NoReads => f.write_str("expected at least one read"),
            Self::Construction(error) => error.fmt(f),
            Self::RobustLimit { resource, limit } =>
                write!(f, "robust consensus exceeds the limit of {limit} {resource}"),
            Self::Scorer { edge, error } =>
                write!(f, "scoring edge {} -> {} failed ({error})", edge.from, edge.to),
        }
    }
}

impl<E: Error + 'static> Error for ConsensusError<E> {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Construction(error) => Some(error),
            Self::Scorer { error, .. } => Some(error),
            _ => None,
        }
    }
}
