//! Graph interchange for immutable alignment targets.
//!
//! [`Target`] owns a prepared [`Dag`] and any imported segment coordinates.
//! [GFA1](https://github.com/GFA-spec/GFA-spec/blob/master/GFA1.md) input
//! accepts literal segments, forward `0M` links and forward named paths.
//! Paths are metadata. Alignment can use any combination of graph edges.
//! The binary snapshot preserves all bytes, IDs and endpoint edges. Neither
//! format resumes progressive construction.
//!
//! Export ordinary placements with [`Target::write_gaf`]. Pass the full
//! original query and a [`super::StrandPlacement`] to [`Target::replay_stranded`]
//! or [`Target::write_stranded_gaf`] for either query strand. Segment paths
//! always run forward.
//!
//! ```
//! use bitfront::graph::{Aligner, io::Target};
//! let target = Target::read_gfa(&b"S\tleft\tGGA\nS\tright\tCT\nL\tleft\t+\tright\t+\t0M\n"[..])?;
//! let mut a = Aligner::new(2, 5, 1)?;
//! let hit = a.align_infix(b"ACT", target.dag())?;
//! assert_eq!(target.coordinate(hit.alignment.walk[0]), Some(("left", 2)));
//! let mut gaf = Vec::new();
//! target.write_gaf(&mut gaf, "q", b"ACT", Some(&hit))?;
//! assert!(gaf.starts_with(b"q\t3\t0\t3\t+\t>left>right\t5\t2\t5\t3\t3\t255\t"));
//! let mut bytes = Vec::new();
//! target.write_snapshot(&mut bytes)?;
//! let saved = Target::read_snapshot(bytes.as_slice())?;
//! assert_eq!(a.align_infix(b"ACT", saved.dag())?, hit);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod gaf;
mod gfa;
pub(super) mod replay;
mod snapshot;

use super::{BuildError, Dag, SINK, SOURCE};
use std::{
    collections::TryReserveError,
    fmt,
    io::{self, BufRead},
    ops::Range,
    sync::OnceLock,
};

/// A stream, input record, graph or representation error.
#[derive(Debug)]
pub enum Error {
    /// Reading or writing the underlying stream failed.
    Io(io::Error),
    /// Invalid or unsupported GFA input. Positions start at one.
    Gfa {
        /// Physical input line.
        line: u64,
        /// Tab-delimited field.
        field: usize,
        /// What was expected.
        reason: &'static str,
    },
    /// Invalid binary record or header.
    Snapshot {
        /// Record type or header field.
        section: &'static str,
        /// Zero-based record number within the section.
        record: usize,
        /// What was expected.
        reason: &'static str,
    },
    /// A graph invariant failed. IDs refer to input vertices.
    Topology {
        /// Original diagnostic, including any stable vertex ID.
        source: BuildError,
        /// Zero-based node record in a snapshot when a vertex is implicated.
        node: Option<usize>,
    },
    /// This graph or name cannot be encoded in the requested format.
    Unrepresentable(&'static str),
    /// A placement is inconsistent with the query or graph.
    Alignment(&'static str),
    /// Input size, host width or available storage exceeded.
    TooLarge,
}

impl Error {
    /// Section and zero-based record for a snapshot diagnostic. Includes the
    /// node record for a cycle or an isolated vertex, even with sparse IDs.
    pub fn snapshot_record(&self) -> Option<(&'static str, usize)> {
        match *self {
            Self::Snapshot {
                section, record, ..
            } => Some((section, record)),
            Self::Topology { node: Some(i), .. } => Some(("node", i)),
            _ => None,
        }
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(e) => e.fmt(f),
            Self::Gfa {
                line,
                field,
                reason,
            } => write!(f, "GFA line {line}, field {field}: {reason}"),
            Self::Snapshot {
                section,
                record,
                reason,
            } => write!(f, "snapshot {section} {record}: {reason}"),
            Self::Topology { source, node } => {
                if let Some(i) = node {
                    write!(f, "snapshot node {i}: {source}")
                } else {
                    write!(f, "graph topology: {source}")
                }
            }
            Self::Unrepresentable(reason) => f.write_str(reason),
            Self::Alignment(reason) => write!(f, "invalid graph alignment: {reason}"),
            Self::TooLarge => f.write_str("graph data exceed available storage or host limits"),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(e) => Some(e),
            Self::Topology { source, .. } => Some(source),
            _ => None,
        }
    }
}

impl From<io::Error> for Error {
    fn from(e: io::Error) -> Self {
        Self::Io(e)
    }
}
impl From<TryReserveError> for Error {
    fn from(_: TryReserveError) -> Self {
        Self::TooLarge
    }
}
impl From<BuildError> for Error {
    fn from(e: BuildError) -> Self {
        if e == BuildError::InputTooLong {
            Self::TooLarge
        } else {
            Self::Topology {
                source: e,
                node: None,
            }
        }
    }
}

fn space<T>(count: usize) -> Result<Vec<T>, Error> {
    let mut items = Vec::new();
    items.try_reserve_exact(count)?;
    Ok(items)
}

fn push<T>(items: &mut Vec<T>, value: T) -> Result<(), Error> {
    items.try_reserve(1)?;
    items.push(value);
    Ok(())
}

fn sorted_nodes(dag: &Dag) -> Result<Vec<(usize, u8)>, Error> {
    let mut nodes = space(dag.nodes().len())?;
    nodes.extend(dag.nodes());
    nodes.sort_unstable_by_key(|n| n.0);
    Ok(nodes)
}

fn sorted_edges(dag: &Dag) -> Result<Vec<(usize, usize)>, Error> {
    let mut edges = space(dag.edge_count())?;
    edges.extend(dag.edges());
    edges.sort_unstable();
    Ok(edges)
}

#[derive(Debug)]
struct Segment {
    name: String,
    // Consecutive non-reserved IDs, checked on entry.
    ids: Range<usize>,
}

#[derive(Debug)]
struct Path {
    name: String,
    steps: Vec<usize>, // indices into the segment list in name order
}

#[derive(Debug)]
struct Mapping {
    segments: Vec<Segment>,
    by_id: Vec<usize>,
    paths: Vec<Path>,
    // Immutable names. When true, check only those on the charged walk.
    has_ambiguous_names: bool,
}

impl Mapping {
    fn index(segments: Vec<Segment>) -> Result<Self, Error> {
        let mut by_id = space(segments.len())?;
        by_id.extend(0..segments.len());
        by_id.sort_unstable_by_key(|&i| segments[i].ids.start);
        let has_ambiguous_names = segments.iter().any(|s| gaf::ambiguous(&s.name));
        Ok(Self {
            segments,
            by_id,
            paths: Vec::new(),
            has_ambiguous_names,
        })
    }

    fn find(&self, name: &str) -> Option<usize> {
        self.segments
            .binary_search_by(|s| s.name.as_str().cmp(name))
            .ok()
    }

    // Position in ID order, not name order.
    fn position(&self, id: usize) -> Option<usize> {
        let i = self
            .by_id
            .partition_point(|&i| self.segments[i].ids.start <= id)
            .checked_sub(1)?;
        self.segments[self.by_id[i]].ids.contains(&id).then_some(i)
    }

    fn at(&self, id: usize) -> Option<&Segment> {
        let i = self.position(id)?;
        Some(&self.segments[self.by_id[i]])
    }
}

/// One immutable alignment target with optional segment and path metadata.
/// Move a hand-built DAG into a target with `Target::from(dag)`. Without
/// imported metadata, GFA and GAF use one segment named `v<ID>` per byte.
#[derive(Debug)]
pub struct Target {
    dag: Dag,
    mapping: Option<Mapping>,
    // For GAF replay only. Never serialized or used for solver dispatch.
    ranks: OnceLock<Vec<(usize, usize)>>,
}

impl From<Dag> for Target {
    fn from(dag: Dag) -> Self {
        Self {
            dag,
            mapping: None,
            ranks: OnceLock::new(),
        }
    }
}

impl Target {
    /// Read one complete snapshot or GFA stream. Binary snapshots begin
    /// with 0x89, which cannot occur in the ASCII GFA profile.
    pub fn read(mut input: impl BufRead) -> Result<Self, Error> {
        let binary = loop {
            match input.fill_buf() {
                Ok(b) => break b.first() == Some(&snapshot::MAGIC[0]),
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e.into()),
            }
        };
        if binary {
            Self::read_snapshot(input)
        } else {
            Self::read_gfa(input)
        }
    }

    /// Borrow the prepared graph for any number of queries.
    pub fn dag(&self) -> &Dag {
        &self.dag
    }

    /// Keep the graph and discard any imported names, paths and coordinates.
    pub fn into_dag(self) -> Dag {
        self.dag
    }

    /// Imported segment names and half-open byte ID ranges, in name order.
    /// Empty for a native graph without an attached mapping.
    pub fn segments(&self) -> impl ExactSizeIterator<Item = (&str, Range<usize>)> {
        self.mapping
            .as_ref()
            .map_or(&[][..], |m| &m.segments)
            .iter()
            .map(|s| (s.name.as_str(), s.ids.clone()))
    }

    /// Named paths and their forward segment names, in path name order.
    pub fn paths(
        &self,
    ) -> impl ExactSizeIterator<Item = (&str, impl ExactSizeIterator<Item = &str>)> {
        let (segments, paths) = self
            .mapping
            .as_ref()
            .map_or((&[][..], &[][..]), |m| (&m.segments, &m.paths));
        paths.iter().map(move |p| {
            (
                p.name.as_str(),
                p.steps.iter().map(move |&i| segments[i].name.as_str()),
            )
        })
    }

    /// Translate a stable byte ID to its imported segment and zero-based offset.
    /// Unknown IDs, endpoints and missing mappings return `None`.
    pub fn coordinate(&self, id: usize) -> Option<(&str, usize)> {
        let segment = self.mapping.as_ref()?.at(id)?;
        Some((&segment.name, id - segment.ids.start))
    }

    /// Translate an imported segment and zero-based byte offset to a stable ID.
    /// Unknown names and out-of-range offsets return `None`.
    pub fn id_at(&self, name: &str, offset: usize) -> Option<usize> {
        let m = self.mapping.as_ref()?;
        let s = &m.segments[m.find(name)?];
        (offset < s.ids.len()).then(|| s.ids.start + offset)
    }
}
