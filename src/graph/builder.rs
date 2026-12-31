//! Convenience construction with one stable ID per input byte.

use super::{Dag, Error, SINK, SOURCE};
use std::{collections::TryReserveError, fmt, ops::Range};

/// Why graph preparation failed. IDs refer to the input graph.
///
/// [`Dag::new_detailed`] and [`DagBuilder::build`] report these errors.
/// Converting to [`Error`] preserves the two outcomes of [`Dag::new`].
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BuildError {
    /// A labelled vertex uses `SOURCE` or `SINK`.
    ReservedId(usize),
    /// Two labelled vertices use this ID.
    DuplicateId(usize),
    /// An edge refers to this unknown ID.
    UnknownId(usize),
    /// An edge from this ID enters `SOURCE`.
    IntoSource(usize),
    /// An edge to this ID leaves `SINK`.
    FromSink(usize),
    /// A repeated `(from, to)` transition.
    DuplicateEdge(usize, usize),
    /// This byte vertex has no incoming edge.
    MissingPredecessor(usize),
    /// This byte vertex has no outgoing edge.
    MissingSuccessor(usize),
    /// No edge leaves `SOURCE`.
    MissingSourceEdge,
    /// No edge enters `SINK`.
    MissingSinkEdge,
    /// A directed cycle passes through this vertex.
    Cycle(usize),
    /// A builder sequence needs a first and last byte.
    EmptySequence,
    /// A handle belongs to a different builder.
    ForeignSegment,
    /// The required IDs or storage cannot be accommodated.
    InputTooLong,
}

impl fmt::Display for BuildError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::ReservedId(v) => write!(f, "vertex ID {v} is reserved for an endpoint"),
            Self::DuplicateId(v) => write!(f, "duplicate vertex ID {v}"),
            Self::UnknownId(v) => write!(f, "edge refers to unknown vertex ID {v}"),
            Self::IntoSource(v) => write!(f, "edge from {v} enters the source"),
            Self::FromSink(v) => write!(f, "edge to {v} leaves the sink"),
            Self::DuplicateEdge(u, v) => write!(f, "duplicate edge from {u} to {v}"),
            Self::MissingPredecessor(v) => write!(f, "vertex {v} has no incoming edge"),
            Self::MissingSuccessor(v) => write!(f, "vertex {v} has no outgoing edge"),
            Self::MissingSourceEdge => f.write_str("no edge leaves the source"),
            Self::MissingSinkEdge => f.write_str("no edge enters the sink"),
            Self::Cycle(v) => write!(f, "directed cycle through vertex {v}"),
            Self::EmptySequence => f.write_str("empty sequence, use allow_empty for an empty path"),
            Self::ForeignSegment => f.write_str("segment belongs to another DAG builder"),
            Self::InputTooLong => Error::InputTooLong.fmt(f),
        }
    }
}

impl std::error::Error for BuildError {}

impl From<TryReserveError> for BuildError {
    fn from(_: TryReserveError) -> Self { Self::InputTooLong }
}

impl From<BuildError> for Error {
    fn from(e: BuildError) -> Self {
        if e == BuildError::InputTooLong { Self::InputTooLong } else { Self::InvalidGraph }
    }
}

// A copied handle can outlive the builder. Keep tokens unique across
// moves and drops, even in a long-running process with 32-bit IDs.
#[cfg(target_has_atomic = "64")]
type Owners = std::sync::atomic::AtomicU64;
#[cfg(not(target_has_atomic = "64"))]
type Owners = std::sync::Mutex<u64>;

fn take_owner(next: &Owners) -> Option<u64> {
    #[cfg(target_has_atomic = "64")]
    {
        use std::sync::atomic::Ordering::Relaxed;
        #[allow(deprecated, reason = "the try_update name is unstable on Rust 1.91.1")]
        next.fetch_update(Relaxed, Relaxed, |n| n.checked_add(1)).ok()
    }
    #[cfg(not(target_has_atomic = "64"))]
    {
        let mut n = next.lock().ok()?;
        let id = *n;
        *n = id.checked_add(1)?;
        Some(id)
    }
}

/// A nonempty sequence in a [`DagBuilder`]. Copy the handle to branch or rejoin.
/// Its IDs remain valid in the successfully built [`Dag`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Segment {
    owner: u64,
    first: usize,
    end: usize,
}

impl Segment {
    /// Stable vertex IDs in byte order, one per byte of the original sequence.
    /// The upper bound is exclusive. Only use IDs from a successful build.
    pub fn ids(self) -> Range<usize> { self.first..self.end }
}

/// Assemble a byte-labelled DAG from nonempty sequences.
///
/// Each sequence is a chain. A connection joins the last byte of one
/// chain to the first byte of another. The source leads to every chain
/// without incoming connections. Every chain without outgoing connections
/// leads to the sink. Separate chains thus represent alternative paths.
///
/// `sequence` and `connect` defer errors to [`build`](Self::build).
/// Use [`Dag::new`] for custom IDs or explicit entry and exit edges.
///
/// ```
/// use bitfront::graph::{Aligner, DagBuilder};
/// let mut b = DagBuilder::new();
/// let a = b.sequence(b"A");
/// let c = b.sequence(b"C");
/// let g = b.sequence(b"G");
/// let t = b.sequence(b"T");
/// b.connect(a, c);
/// b.connect(a, g);
/// b.connect(c, t);
/// b.connect(g, t);
/// let dag = b.build()?;
/// let mut aligner = Aligner::new(2, 5, 1)?;
/// assert_eq!(aligner.align(b"AGT", &dag)?.walk, [1, 3, 4]);
/// assert_eq!(aligner.score(b"ACT", &dag)?, 0);
/// # Ok::<(), bitfront::graph::Error>(())
/// ```
#[derive(Debug)]
pub struct DagBuilder {
    owner: u64,
    nodes: Vec<(usize, u8)>,
    edges: Vec<(usize, usize)>,
    empty: bool,
    error: Option<BuildError>,
}

impl Default for DagBuilder {
    fn default() -> Self { Self::new() }
}

impl DagBuilder {
    /// Start with no sequences or connections.
    pub fn new() -> Self {
        static NEXT: Owners = Owners::new(1);
        let owner = take_owner(&NEXT);
        Self {
            owner: owner.unwrap_or(0), nodes: Vec::new(), edges: Vec::new(), empty: false,
            error: owner.is_none().then_some(BuildError::InputTooLong),
        }
    }

    /// Copy a sequence of literal bytes. IDs start at 1 in call order,
    /// including when the connections later put the chains in a different order.
    /// An empty sequence causes [`BuildError::EmptySequence`] at build time.
    pub fn sequence(&mut self, bytes: &[u8]) -> Segment {
        let invalid = Segment { owner: 0, first: 0, end: 0 };
        if self.error.is_some() { return invalid; }
        if bytes.is_empty() {
            self.error = Some(BuildError::EmptySequence);
            return invalid;
        }
        if self.nodes.try_reserve(bytes.len()).is_err()
            || self.edges.try_reserve(bytes.len() - 1).is_err()
        {
            self.error = Some(BuildError::InputTooLong);
            return invalid;
        }
        // A successful node reservation bounds the count by isize::MAX
        // divided by the size of a node, leaving room for both endpoints.
        let first = self.nodes.len() + 1;
        let end = first + bytes.len();
        self.nodes.extend((first..end).zip(bytes.iter().copied()));
        self.edges.extend((first + 1..end).map(|v| (v - 1, v)));
        Segment { owner: self.owner, first, end }
    }

    /// Join two sequences from this builder. Repeated edges and cycles
    /// cause errors at build time. Both handles remain usable.
    pub fn connect(&mut self, from: Segment, to: Segment) {
        if self.error.is_some() { return; }
        if from.owner != self.owner || to.owner != self.owner {
            self.error = Some(BuildError::ForeignSegment);
        } else if self.edges.try_reserve(1).is_err() {
            self.error = Some(BuildError::InputTooLong);
        } else {
            self.edges.push((from.end - 1, to.first));
        }
    }

    /// Also admit an empty spelling by adding the direct source-to-sink edge.
    pub fn allow_empty(&mut self) { self.empty = true; }

    /// Finish the graph, inferring endpoints. With no sequences the
    /// only path is the empty spelling. Time and space are as for [`Dag::new`].
    ///
    /// # Errors
    /// Returns the first error encountered while adding sequences or
    /// connections, or a [`BuildError`] during topology and storage checks.
    pub fn build(mut self) -> Result<Dag, BuildError> {
        if let Some(e) = self.error { return Err(e); }
        if self.empty || self.nodes.is_empty() {
            self.edges.try_reserve(1)?;
            self.edges.push((SOURCE, SINK));
        }
        Dag::prepare(&self.nodes, &self.edges, true)
    }
}

#[test]
fn builder_tokens_cross_the_32_bit_boundary_and_never_wrap() {
    let limit = u64::from(u32::MAX);
    let next = Owners::new(limit);
    assert_eq!(take_owner(&next), Some(limit));
    assert_eq!(take_owner(&next), Some(limit + 1));

    let last = Owners::new(u64::MAX - 1);
    assert_eq!(take_owner(&last), Some(u64::MAX - 1));
    assert_eq!(take_owner(&last), None);
    assert_eq!(take_owner(&last), None);
}
