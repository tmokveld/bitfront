//! Progressive partial order alignment (POA) of byte strings.
//!
//! [`Graph`] retains the input paths and counts traversals. Each [addition](Graph::add)
//! aligns one read exactly to the current DAG. The multiple alignment depends
//! on construction order and has no global optimality guarantee. Supply
//! oriented reads. Every byte is literal, including a dash. Use
//! [`Graph::from_reads`] to build in input order or [`TemplateReads::build_diverse`]
//! for a bounded batch ordered by distance from a median-length seed.
//! Use [`Graph::add_with_path`] to see how the new path differs from the
//! alignment to the old graph.
//! [Consensus](Graph::consensus) selects a supported path separately.
//! It can combine parts of different reads. Use [named rules](Graph::consensus_with),
//! [custom edge scores](Graph::consensus_by) or [a walk you choose](Graph::consensus_from_walk)
//! to control selection. Support counts are
//! observations, without any confidence calibration. For an estimate
//! that can leave the graph, use [`estimate_template`] on reads or
//! [`Graph::estimate_template`] on an existing graph.
//! [`TemplateEstimator`] can use multiple workers for either estimation
//! or Robust selection. The default is serial.
//!
//! ```
//! use bitfront::{graph::Aligner, poa::Graph};
//! let mut graph = Graph::from_read(b"AA")?;
//! let mut a = Aligner::new(2, 5, 1)?;
//! let old = graph.snapshot()?;
//! assert_eq!(a.score(b"A", graph.dag())?, 6);
//! let hit = graph.add(&mut a, b"A")?;
//! assert_eq!(hit.walk, [1, 2]); // includes the deleted A
//! assert_eq!(graph.paths().last().unwrap(), &[2]);
//! assert_eq!(graph.node(2).unwrap().support, 2);
//! assert_eq!(a.score(b"A", graph.dag())?, 0);
//! assert_eq!(a.score(b"A", &old)?, 6);
//! let rows: Vec<Vec<_>> = graph.msa().map(Iterator::collect).collect();
//! assert_eq!(rows[1], [None, Some(b'A')]);
//! let path = graph.consensus()?;
//! assert_eq!(path.sequence, b"AA");
//! assert_eq!(path.edge_support, [1, 1, 2]);
//! # Ok::<(), bitfront::graph::Error>(())
//! ```

use crate::graph::{Aligner, Alignment, Dag, Error, reserved};
use update::{Layout, Plan};

mod consensus;
mod update;
#[cfg(test)]
mod tests;

pub use consensus::{
    Consensus, ConsensusError, ConsensusMethod, ConsensusWeights, TemplateEstimator, TemplateReads, estimate_template,
};

/// A labelled vertex and its evidence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Node {
    /// Literal byte at this node.
    pub byte: u8,
    /// Stable column ID. Its position in [`Graph::columns`] can change.
    pub column: usize,
    /// Number of recorded reads visiting this node.
    pub support: usize,
}

/// A directed edge, including transitions at either endpoint.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Edge {
    /// Stable predecessor ID, possibly [`crate::graph::SOURCE`].
    pub from: usize,
    /// Stable successor ID, possibly [`crate::graph::SINK`].
    pub to: usize,
    /// Number of recorded reads traversing this edge.
    pub support: usize,
}

/// Both results of [`Graph::add_with_path`].
#[derive(Debug, PartialEq, Eq)]
pub struct Addition<'a> {
    /// The owned alignment to the previous graph. Its walk includes deletions.
    pub alignment: Alignment,
    /// The newly recorded path, one node ID per read byte, including insertions.
    pub read_path: &'a [usize],
}

/// One or more reads in caller order, with a prepared alignment target.
///
/// With V byte nodes and E edges, storage is O(V + E) plus the input
/// paths (one ID per input byte and one descriptor per read). No dense
/// alignment matrix is retained. Node and column IDs remain valid
/// after later additions. Both are local to this graph.
#[derive(Debug)]
pub struct Graph {
    layout: Layout,
    edges: Vec<Edge>,
    dag: Dag,
    paths: Vec<Vec<usize>>,
}

impl Graph {
    /// Start with exactly one complete path. An empty first read creates
    /// just the explicit source-to-sink edge. Node IDs start at 1.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if required storage cannot be accommodated.
    pub fn from_read(read: &[u8]) -> Result<Self, Error> {
        let layout = Layout::default();
        let plan = Plan::seed(read)?;
        let mut paths = reserved(1)?;
        let (layout, edges, dag) = plan.prepare(&layout, &[])?;
        paths.push(plan.path);
        Ok(Self { layout, edges, dag, paths })
    }

    /// Build a graph in input order. Seed with the first read and call
    /// [`add`](Self::add) once for each subsequent read, using the same
    /// aligner. The iterator is consumed once. Empty reads are valid.
    ///
    /// ```
    /// use bitfront::{graph::Aligner, poa::Graph};
    /// let mut a = Aligner::new(2, 5, 1)?;
    /// let reads = [b"AC".as_slice(), b"AGC", b"AC"];
    /// let g = Graph::from_reads(reads, &mut a)?;
    /// assert_eq!(g.consensus()?.sequence, b"AC");
    /// assert_eq!(g.paths().len(), 3);
    /// # Ok::<(), bitfront::graph::Error>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`Error::InvalidGraph`] if there are no reads. On a failure
    /// of [`from_read`](Self::from_read) or [`add`](Self::add), stops at the
    /// first error and drops the partial graph. The aligner remains usable.
    pub fn from_reads<I>(reads: I, aligner: &mut Aligner) -> Result<Self, Error>
    where
        I: IntoIterator,
        I::Item: AsRef<[u8]>,
    {
        let mut reads = reads.into_iter();
        let mut graph = Self::from_read(reads.next().ok_or(Error::InvalidGraph)?.as_ref())?;
        for read in reads {
            graph.add(aligner, read.as_ref())?;
        }
        Ok(graph)
    }

    /// Align the entire read against the **previous** graph. The result
    /// follows [`Aligner::align`], including its documented tie order.
    /// The new read's own path is the last entry of [`paths`](Self::paths).
    /// To get both results together, use [`add_with_path`](Self::add_with_path).
    ///
    /// Matches reuse nodes. A mismatch reuses or creates the required byte
    /// in the same column. Insertions get fresh columns before the next
    /// visited node (even a deletion), or at the end. Deletions contribute
    /// to the alignment walk only. Each new path adds one traversal to
    /// each of its nodes and edges, including both endpoint transitions
    /// or the single edge of an empty read.
    ///
    /// The same ordered reads and penalties produce the same paths, IDs
    /// and rows. The optimal walk can combine parts of several prior reads.
    /// Each addition reconsiders the current DAG and read. The aligner
    /// can finish by wavefront alignment, use SIMD strips directly or
    /// restart with dynamic programming. Current column positions can
    /// also guide a restricted alignment if all omitted paths can be
    /// proved strictly more expensive. Only the final walk updates the
    /// graph, once.
    /// In addition to alignment, rebuilding the prepared DAG and support
    /// takes O(V + E) time and O(V + E) temporary space
    /// for the resulting V byte nodes and E edges. Appending one path
    /// descriptor costs amortized O(1), or O(R) when the list of R read
    /// descriptors grows. Existing paths themselves are never copied.
    ///
    /// # Errors
    /// On error the previous graph, paths, counts and next IDs are unchanged.
    /// Propagates alignment errors. Returns [`Error::InputTooLong`] for
    /// unsupported dimensions, storage or counts, or [`Error::InvalidGraph`]
    /// if the proposed graph or column ordering is inconsistent.
    pub fn add(&mut self, aligner: &mut Aligner, read: &[u8]) -> Result<Alignment, Error> {
        let hit = aligner.align_columns(read, &self.dag, self.columns().len(), |id| {
            self.layout.rank(id)
        })?;
        self.record(read, &hit)?;
        Ok(hit)
    }

    /// Add one read and return both the alignment to the previous graph
    /// and a borrowed view of the path recorded for this read. Copy the
    /// path if you need to keep it across another addition.
    ///
    /// ```
    /// use bitfront::{graph::Aligner, poa::Graph};
    /// let mut a = Aligner::new(2, 5, 1)?;
    /// let mut g = Graph::from_read(b"AC")?;
    /// let added = g.add_with_path(&mut a, b"AGC")?;
    /// assert_eq!(added.alignment.walk, [1, 2]);
    /// assert_eq!(added.read_path, [1, 3, 2]);
    /// # Ok::<(), bitfront::graph::Error>(())
    /// ```
    ///
    /// # Errors
    /// Same errors and unchanged-on-error guarantee as [`add`](Self::add).
    pub fn add_with_path(&mut self, aligner: &mut Aligner, read: &[u8]) -> Result<Addition<'_>, Error> {
        let index = self.paths.len();
        let alignment = self.add(aligner, read)?;
        Ok(Addition { alignment, read_path: &self.paths[index] })
    }

    // Only the immediately preceding alignment of this graph may be used.
    fn record(&mut self, read: &[u8], hit: &Alignment) -> Result<(), Error> {
        let plan = self.layout.plan(read, hit)?;
        self.commit(plan)
    }

    fn commit(&mut self, plan: Plan) -> Result<(), Error> {
        if let Some(counts) = plan.support(&self.layout, &self.edges)? {
            self.paths.try_reserve(1)?;
            counts.apply(&mut self.layout, &mut self.edges);
            self.paths.push(plan.path);
            return Ok(());
        }
        let (layout, edges, dag) = plan.prepare(&self.layout, &self.edges)?;
        self.paths.try_reserve(1)?;

        // No further checks, allocations or user code after this point.
        self.paths.push(plan.path);
        self.layout = layout;
        self.edges = edges;
        self.dag = dag;
        Ok(())
    }

    /// Borrow the prepared topology for repeated scores or alignments.
    /// Read-only calls do not change the graph or its support.
    pub fn dag(&self) -> &Dag { &self.dag }

    /// Copy the current labels and topology in O(V + E) time and space.
    /// The result can outlive this graph and is unaffected by later additions.
    /// Paths, counts and column assignments stay with this graph.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if required storage cannot be accommodated.
    pub fn snapshot(&self) -> Result<Dag, Error> { self.dag.try_clone() }

    /// Look up a stable byte ID in constant time. Unknown IDs and the two
    /// unlabelled endpoints return `None`. See [`Dag::nodes`] for iteration.
    pub fn node(&self, id: usize) -> Option<Node> { self.layout.node(id) }

    /// All supported edges in unspecified order, including endpoint edges.
    pub fn edges(&self) -> &[Edge] { &self.edges }

    /// Stable column IDs in current MSA order. Existing columns retain
    /// their relative order. Alternative bytes share one column.
    pub fn columns(&self) -> &[usize] { &self.layout.order }

    /// One path of stable byte IDs per read in input order. Spell a read
    /// by looking up each ID with [`node`](Self::node). Empty reads have no IDs.
    pub fn paths(&self) -> impl ExactSizeIterator<Item = &[usize]> + DoubleEndedIterator {
        self.paths.iter().map(Vec::as_slice)
    }

    /// Stream one multiple sequence alignment row per read, in input order.
    /// Each row has one cell per [column](Self::columns). `None` marks a gap,
    /// `Some(byte)` a literal byte. No column consists entirely of gaps.
    ///
    /// Walking one row takes O(C + 1) time for C columns and O(1) extra
    /// space, without allocation. Both iterators report exact lengths so
    /// callers can reserve once. Collecting R rows of C cells takes
    /// O(R × (C + 1)) space including the row descriptors.
    pub fn msa(&self) -> impl ExactSizeIterator<Item = impl ExactSizeIterator<Item = Option<u8>>>
        + DoubleEndedIterator
    {
        self.paths().map(|path| Row {
            graph: self, columns: self.columns().iter(), path,
        })
    }
}

// Skipping cells must also advance the path. Use Iterator's default nth.
struct Row<'a> {
    graph: &'a Graph,
    columns: std::slice::Iter<'a, usize>,
    path: &'a [usize],
}

impl Iterator for Row<'_> {
    type Item = Option<u8>;

    fn next(&mut self) -> Option<Self::Item> {
        let &column = self.columns.next()?;
        if let Some((&id, rest)) = self.path.split_first() {
            let node = self.graph.node(id).unwrap();
            if node.column == column {
                self.path = rest;
                return Some(Some(node.byte));
            }
        }
        Some(None)
    }

    fn size_hint(&self) -> (usize, Option<usize>) { self.columns.size_hint() }
}

impl ExactSizeIterator for Row<'_> {}
