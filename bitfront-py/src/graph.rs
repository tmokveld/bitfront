//! Graph targets and their own alignment workers. Acquire the graph
//! before the worker when sharing both, always with Python detached.

pub(crate) mod evidence;
pub(crate) mod io;
mod strands;
mod stream;
pub(crate) mod support;
pub(crate) use self::strands::GraphScore;
use self::strands::{Scalar, Score, policy};
use self::{evidence::GraphEvidence, stream::GraphIter};
use crate::{Span, aligner::workspace, poa::PoaGraph, sequence, stream::Output};
use bitfront::{
    CigarFormat, Op,
    affine::Gap,
    graph::{self, Error, batch},
};
use pyo3::exceptions::{PyOverflowError, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::{
    conversion::FromPyObjectOwned,
    types::{PyBytes, PyList, PyString},
};
use std::{
    fmt::{self, Write},
    sync::Mutex,
};

// Python length hints need not match the input and may exceed addressable
// memory. Validate each pair before reserving space for it.
fn pairs<'py, T: FromPyObjectOwned<'py>>(obj: &Bound<'py, PyAny>) -> PyResult<Vec<T>> {
    let mut out = Vec::new();
    for item in crate::iterable(obj)? {
        let pair = item?.extract::<T>().map_err(Into::<PyErr>::into)?;
        out.try_reserve(1)
            .map_err(|_| failure(Error::InputTooLong))?;
        out.push(pair);
    }
    Ok(out)
}

// Formatting can be as long as the path. Keep that allocation fallible too.
#[derive(Default)]
struct Text(String);

impl fmt::Write for Text {
    fn write_str(&mut self, s: &str) -> fmt::Result {
        self.0.try_reserve(s.len()).map_err(|_| fmt::Error)?;
        self.0.push_str(s);
        Ok(())
    }
}

pub(super) fn failure(error: Error) -> PyErr {
    match error {
        Error::InvalidGraph | Error::InvalidPenalties => PyValueError::new_err(error.to_string()),
        Error::InputTooLong | Error::ScoreOverflow => PyOverflowError::new_err(error.to_string()),
    }
}

// Large Python snapshots can outlive the graph lock. Keep the Rust
// copy fallible, including for edge iterators with an unknown total.
pub(super) fn copy_items<T>(items: impl Iterator<Item = T>) -> PyResult<Vec<T>> {
    let mut out = Vec::new();
    out.try_reserve_exact(items.size_hint().0)
        .map_err(|_| failure(Error::InputTooLong))?;
    for item in items {
        out.try_reserve(1)
            .map_err(|_| failure(Error::InputTooLong))?;
        out.push(item);
    }
    Ok(out)
}

fn prepared(result: Result<graph::Dag, graph::BuildError>) -> PyResult<Dag> {
    result.map(Dag::from).map_err(|e| match e {
        graph::BuildError::InputTooLong => failure(Error::InputTooLong),
        _ => PyValueError::new_err(e.to_string()),
    })
}

/// Immutable target with (ID, byte value) nodes and explicit (from, to) edges.
/// Use DagBuilder to connect sequences and infer the endpoint edges.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct Dag(graph::io::Target);

impl From<graph::Dag> for Dag {
    fn from(dag: graph::Dag) -> Self {
        Self(dag.into())
    }
}

#[pymethods]
impl Dag {
    #[classattr]
    const SOURCE: usize = graph::SOURCE;
    #[classattr]
    const SINK: usize = graph::SINK;

    #[new]
    fn new(py: Python<'_>, nodes: &Bound<'_, PyAny>, edges: &Bound<'_, PyAny>) -> PyResult<Self> {
        let nodes = pairs::<(usize, u8)>(nodes)?;
        let edges = pairs::<Span>(edges)?;
        prepared(py.detach(|| graph::Dag::new_detailed(&nodes, &edges)))
    }

    /// Parse a forward GFA1 document with explicit 0M links.
    #[staticmethod]
    fn from_gfa(data: &Bound<'_, PyAny>) -> PyResult<Self> {
        let py = data.py();
        // Let the GFA reader locate non-ASCII fields in either input type.
        let bytes = if let Ok(text) = data.cast::<PyString>() {
            text.to_str()?.as_bytes()
        } else {
            sequence(data)?
        };
        py.detach(|| graph::io::Target::read_gfa(bytes))
            .map(Self)
            .map_err(|e| io::error(py, e))
    }

    /// Parse a binary BFG target. This cannot resume a progressive build.
    #[staticmethod]
    fn from_snapshot(py: Python<'_>, data: &[u8]) -> PyResult<Self> {
        py.detach(|| graph::io::Target::read_snapshot(data))
            .map(Self)
            .map_err(|e| io::error(py, e))
    }

    /// Read a binary file object through EOF, detecting GFA or BFG by default.
    #[staticmethod]
    #[pyo3(signature = (file, *, format="auto"))]
    fn read(file: &Bound<'_, PyAny>, format: &str) -> PyResult<Self> {
        io::read(file, format).map(Self)
    }

    /// Serialize this alignment target as BFG bytes.
    fn to_snapshot<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        let mut out = io::Buffer::default();
        py.detach(|| self.0.write_snapshot(&mut out))
            .map_err(|e| io::error(py, e))?;
        out.bytes(py)
    }

    /// Return a GFA1 string preserving any imported segment and path names.
    fn to_gfa<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        let mut out = io::Buffer::default();
        py.detach(|| self.0.write_gfa(&mut out))
            .map_err(|e| io::error(py, e))?;
        out.text(py)
    }

    /// Write BFG to an open binary file object.
    fn write_snapshot(&self, file: &Bound<'_, PyAny>) -> PyResult<()> {
        io::write(file, |out| self.0.write_snapshot(out))
    }

    /// Write forward GFA1 to an open binary file object.
    fn write_gfa(&self, file: &Bound<'_, PyAny>) -> PyResult<()> {
        io::write(file, |out| self.0.write_gfa(out))
    }

    /// Imported (segment name, first ID, exclusive end ID) triples.
    fn segments(&self) -> PyResult<Vec<(&str, usize, usize)>> {
        copy_items(
            self.0
                .segments()
                .map(|(name, ids)| (name, ids.start, ids.end)),
        )
    }

    /// Imported named paths as (name, list of forward segment names).
    fn paths(&self) -> PyResult<Vec<(&str, Vec<&str>)>> {
        let mut out = Vec::new();
        out.try_reserve_exact(self.0.paths().len())
            .map_err(|_| failure(Error::InputTooLong))?;
        for (name, steps) in self.0.paths() {
            out.push((name, copy_items(steps)?));
        }
        Ok(out)
    }

    /// Look up the imported segment name and zero-based offset of a byte ID.
    fn coordinate(&self, id: usize) -> Option<(&str, usize)> {
        self.0.coordinate(id)
    }

    /// Look up a stable byte ID by imported segment name and zero-based offset.
    fn id_at(&self, name: &str, offset: usize) -> Option<usize> {
        self.0.id_at(name, offset)
    }

    /// Check graph edges, cuts, coordinates and edits against the original
    /// query, including for unpaired placements. This does not rescore a hit.
    fn replay(
        &self,
        query: &Bound<'_, PyAny>,
        hit: &GraphAlignment,
    ) -> PyResult<crate::AlignmentStats> {
        let py = query.py();
        let q = sequence(query)?;
        py.detach(|| self.0.replay_stranded(q, &hit.0))
            .map(Into::into)
            .map_err(|e| io::error(py, e))
    }

    /// Replay against the original query. Return one GAF line including LF,
    /// or None for a miss or no paired residues.
    fn gaf<'py>(
        &self,
        py: Python<'py>,
        name: &str,
        query: &Bound<'_, PyAny>,
        hit: Option<&GraphAlignment>,
    ) -> PyResult<Option<Bound<'py, PyString>>> {
        let q = sequence(query)?;
        let Some(hit) = hit else {
            return Ok(None);
        };
        let mut out = io::Buffer::default();
        let emitted = py
            .detach(|| self.0.write_stranded_gaf(&mut out, name, q, Some(&hit.0)))
            .map_err(|e| io::error(py, e))?;
        emitted.then(|| out.text(py)).transpose()
    }

    /// Replay against the original query and write GAF to a binary file object.
    /// Return whether a line was written.
    fn write_gaf(
        &self,
        file: &Bound<'_, PyAny>,
        name: &str,
        query: &Bound<'_, PyAny>,
        hit: Option<&GraphAlignment>,
    ) -> PyResult<bool> {
        let q = sequence(query)?;
        let Some(hit) = hit else {
            return Ok(false);
        };
        io::write(file, |out| {
            self.0.write_stranded_gaf(out, name, q, Some(&hit.0))
        })
    }

    /// Stable IDs and byte values, in topological order.
    fn nodes(&self, py: Python<'_>) -> PyResult<Vec<(usize, u8)>> {
        py.detach(|| copy_items(self.0.dag().nodes()))
    }

    /// Directed edges, including transitions at both endpoints.
    fn edges(&self, py: Python<'_>) -> PyResult<Vec<Span>> {
        py.detach(|| copy_items(self.0.dag().edges()))
    }
}

/// A handle to a nonempty sequence in a single DagBuilder.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct DagSegment(graph::Segment);

#[pymethods]
impl DagSegment {
    /// Stable IDs in byte order. Use only after a successful build.
    #[getter]
    fn ids(&self) -> PyResult<Vec<usize>> {
        copy_items(self.0.ids())
    }
}

/// Connect sequences. Topology errors are reported by build(), which consumes the builder.
#[pyclass(module = "bitfront")]
pub(super) struct DagBuilder(Option<graph::DagBuilder>);

impl DagBuilder {
    fn active(&mut self) -> PyResult<&mut graph::DagBuilder> {
        self.0.as_mut().ok_or_else(consumed)
    }
}

fn consumed() -> PyErr {
    PyRuntimeError::new_err("build() has already consumed this DagBuilder")
}

#[pymethods]
impl DagBuilder {
    #[new]
    fn new() -> Self {
        Self(Some(graph::DagBuilder::new()))
    }

    /// Copy nonempty bytes or ASCII text. IDs start at 1, in call order.
    fn sequence(&mut self, data: &Bound<'_, PyAny>) -> PyResult<DagSegment> {
        let builder = self.active()?;
        let bytes = sequence(data)?;
        Ok(DagSegment(data.py().detach(|| builder.sequence(bytes))))
    }

    /// Join the last byte of left to the first byte of right.
    fn connect(&mut self, left: &DagSegment, right: &DagSegment) -> PyResult<()> {
        self.active()?.connect(left.0, right.0);
        Ok(())
    }

    /// Allow an empty complete path as well.
    fn allow_empty(&mut self) -> PyResult<()> {
        self.active()?.allow_empty();
        Ok(())
    }

    /// Connect roots to the source and leaves to the sink. No sequences gives just the empty path.
    fn build(&mut self, py: Python<'_>) -> PyResult<Dag> {
        let builder = self.0.take().ok_or_else(consumed)?;
        prepared(py.detach(|| builder.build()))
    }
}

/// A charged query range aligned to a walk. Cuts identify preceding vertices or Dag.SOURCE.
#[pyclass(module = "bitfront")]
pub(super) struct GraphAlignment(graph::StrandPlacement);

impl From<graph::Placement> for GraphAlignment {
    fn from(p: graph::Placement) -> Self {
        Self(p.into())
    }
}

impl GraphAlignment {
    pub(super) fn global(alignment: graph::Alignment) -> Self {
        Self::from(graph::Placement {
            start: graph::SOURCE,
            end: alignment.walk.last().copied().unwrap_or(graph::SOURCE),
            alignment,
        })
    }
}

#[pymethods]
impl GraphAlignment {
    #[getter]
    fn score(&self) -> usize {
        self.0.score()
    }

    /// '+' for the input query, '-' for its reverse complement.
    #[getter]
    fn strand(&self) -> &'static str {
        strands::sign(self.0.strand)
    }

    /// Half-open byte range in the original query, including on '-'.
    #[getter]
    fn query(&self) -> Span {
        (self.0.query.start, self.0.query.end)
    }

    /// Half-open range on the sequence in graph traversal order.
    #[getter]
    fn oriented_query(&self) -> Span {
        let r = &self.0.oriented.alignment.query;
        (r.start, r.end)
    }

    /// Get the bytes consumed by the edits from the full original query.
    fn oriented_slice<'py>(
        &self,
        py: Python<'py>,
        query: &Bound<'_, PyAny>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let q = sequence(query)?;
        let slice = py
            .detach(|| self.0.oriented_slice(q))
            .map_err(|e| io::error(py, e))?;
        io::bytes(py, &slice)
    }

    /// Cut immediately before the charged walk, Dag.SOURCE for an anchored graph start.
    #[getter]
    fn start_cut(&self) -> usize {
        self.0.oriented.start
    }

    /// Last consumed vertex ID. Equals start_cut for an empty walk.
    #[getter]
    fn end_cut(&self) -> usize {
        self.0.oriented.end
    }

    /// Consumed vertex IDs in path order, including deletions.
    #[getter]
    fn walk(&self) -> &[usize] {
        &self.0.oriented.alignment.walk
    }

    /// Coalesced (operation, length) pairs, using the extended CIGAR alphabet.
    #[getter]
    fn runs(&self) -> PyResult<Vec<(&'static str, usize)>> {
        copy_items(self.0.oriented.alignment.runs.iter().map(|run| {
            let op = match run.op {
                Op::Match => "=",
                Op::Mismatch => "X",
                Op::Insert => "I",
                Op::Delete => "D",
            };
            (op, run.len)
        }))
    }

    /// Extended CIGAR against the walk. I consumes only query, D only graph.
    #[getter]
    fn cigar<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        let mut text = Text::default();
        write!(text, "{}", self.0.cigar(CigarFormat::Extended))
            .map_err(|_| failure(Error::InputTooLong))?;
        PyString::from_bytes(py, text.0.as_bytes())
    }
}

enum Engine {
    Single(graph::Aligner),
    Two(graph::TwoPieceAligner),
}

// Acquire the graph first. Hold both locks only while Python is
// detached, including when two workers share one progressive graph.
fn on_graph<W: Send, T: Send>(
    worker: &Mutex<W>,
    query: &Bound<'_, PyAny>,
    target: &Bound<'_, PyAny>,
    f: impl FnOnce(&mut W, &[u8], &graph::Dag) -> PyResult<T> + Send,
) -> PyResult<T> {
    let q = sequence(query)?;
    let run = |d: &graph::Dag| {
        let mut worker = workspace(worker)?;
        f(&mut *worker, q, d)
    };
    let py = query.py();
    if let Ok(d) = target.cast::<Dag>() {
        let d = d.get();
        py.detach(|| run(d.0.dag()))
    } else if let Ok(g) = target.cast::<PoaGraph>() {
        g.get().read(py, |graph| run(graph.dag()))
    } else {
        Err(PyTypeError::new_err("expected a Dag or PoaGraph target"))
    }
}

type FreeEnds = (usize, usize, usize, usize);

enum Mode {
    Global,
    Prefix,
    Infix,
    Overlap(graph::FreeEnds),
}

fn objective(mode: Option<&str>, ends: Option<FreeEnds>) -> PyResult<Mode> {
    match (mode, ends) {
        (None, Some((query_prefix, query_suffix, graph_prefix, graph_suffix))) => {
            Ok(Mode::Overlap(graph::FreeEnds {
                query_prefix,
                query_suffix,
                graph_prefix,
                graph_suffix,
            }))
        }
        (Some(_), Some(_)) => Err(PyValueError::new_err("pass either mode or free_ends")),
        (None | Some("global"), None) => Ok(Mode::Global),
        (Some("prefix"), None) => Ok(Mode::Prefix),
        (Some("infix"), None) => Ok(Mode::Infix),
        _ => Err(PyValueError::new_err(
            "expected global, prefix or infix mode, or explicit free_ends",
        )),
    }
}

fn overlap_error(error: graph::OverlapError) -> PyErr {
    match error {
        graph::OverlapError::InvalidFreeEnds => PyValueError::new_err(error.to_string()),
        graph::OverlapError::Alignment(inner) => failure(inner),
    }
}

// Both cost workers expose the same read-only alignment operations.
macro_rules! cost_worker {
    ($engine:expr, |$a:ident| $body:expr) => {
        match $engine {
            Engine::Single($a) => $body,
            Engine::Two($a) => $body,
        }
    };
}

fn cost_result<T>(hit: Option<T>, max_score: Option<usize>) -> PyResult<Option<T>> {
    if hit.is_none() && max_score.is_none() {
        return Err(failure(Error::ScoreOverflow));
    }
    Ok(hit)
}

/// Minimize edit cost on a Dag or a PoaGraph.
/// A gap of n bytes costs gap_open + n * gap_extend. With second_gap,
/// use the cheaper penalty for each whole gap. Pass mode for global,
/// prefix or infix, or free_ends for a bounded overlap.
/// Choose strand='reverse' or 'both' for literal DNA IUPAC queries (no U).
/// The graph stays forward. Ties favor the original query.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct GraphAligner {
    worker: Mutex<Engine>,
    scoring: batch::Scoring,
    strands: Scalar,
}

impl GraphAligner {
    fn scoring(
        &self,
        mode: Option<&str>,
        free: Option<FreeEnds>,
        bound: Option<usize>,
    ) -> PyResult<batch::Scoring> {
        let mode = match objective(mode, free)? {
            Mode::Global => batch::Mode::Global,
            Mode::Prefix => batch::Mode::Prefix,
            Mode::Infix => batch::Mode::Infix,
            Mode::Overlap(f) => batch::Mode::Overlap(f),
        };
        Ok(batch::Scoring {
            mode,
            bound,
            ..self.scoring
        })
    }

    // Called detached. Never pull a Python iterator with the worker locked.
    pub(super) fn single<T>(
        &self,
        f: impl FnOnce(&mut graph::Aligner) -> Result<T, Error>,
    ) -> PyResult<T> {
        match &mut *workspace(&self.worker)? {
            Engine::Single(a) => f(a).map_err(failure),
            Engine::Two(_) => Err(PyValueError::new_err(
                "progressive alignment requires a single gap penalty",
            )),
        }
    }
}

#[pymethods]
impl GraphAligner {
    #[new]
    #[pyo3(signature = (mismatch, gap_open, gap_extend, *, second_gap=None))]
    fn new(
        mismatch: usize,
        gap_open: usize,
        gap_extend: usize,
        second_gap: Option<(usize, usize)>,
    ) -> PyResult<Self> {
        let worker = match second_gap {
            None => Engine::Single(
                graph::Aligner::new(mismatch, gap_open, gap_extend).map_err(failure)?,
            ),
            Some((open, extend)) => {
                let first = Gap {
                    open: gap_open,
                    extend: gap_extend,
                };
                Engine::Two(
                    graph::TwoPieceAligner::new(mismatch, first, Gap { open, extend })
                        .map_err(failure)?,
                )
            }
        };
        Ok(Self {
            worker: Mutex::new(worker),
            strands: Scalar::default(),
            scoring: batch::Scoring {
                mode: batch::Mode::Global,
                mismatch,
                gap: Gap {
                    open: gap_open,
                    extend: gap_extend,
                },
                second_gap: second_gap.map(|(open, extend)| Gap { open, extend }),
                bound: None,
            },
        })
    }

    /// Bind a target and policy for strand comparisons, alternative walks
    /// or support. A PoaGraph is frozen at this call. No alignment runs yet.
    #[pyo3(signature = (target, *, mode=None, max_score=None, free_ends=None, strand="forward"))]
    fn evidence(
        &self,
        target: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
        strand: &str,
    ) -> PyResult<GraphEvidence> {
        GraphEvidence::new(target, self.scoring(mode, free_ends, max_score)?, strand)
    }

    /// Minimum cost without traceback, or None above the inclusive max_score.
    /// For overlap pass free_ends=(query_prefix, query_suffix, graph_prefix, graph_suffix).
    /// An explicit strand ('forward', 'reverse' or 'both') returns GraphScore instead of int.
    #[pyo3(signature = (query, target, *, mode=None, max_score=None, free_ends=None, strand=None))]
    fn score(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
        strand: Option<&str>,
    ) -> PyResult<Option<Score>> {
        if let Some(policy) = policy(strand)? {
            return self.strands.score(
                query,
                target,
                self.scoring(mode, free_ends, max_score)?,
                policy,
            );
        }
        let mode = objective(mode, free_ends)?;
        let k = max_score.unwrap_or(usize::MAX);
        on_graph(&self.worker, query, target, |worker, q, d| {
            let hit = cost_worker!(worker, |a| match mode {
                Mode::Global => a.score_at_most(q, d, k).map_err(failure),
                Mode::Prefix => a.score_prefix_at_most(q, d, k).map_err(failure),
                Mode::Infix => a.score_infix_at_most(q, d, k).map_err(failure),
                Mode::Overlap(f) => a.score_overlap_at_most(q, d, f, k).map_err(overlap_error),
            })?;
            cost_result(hit.map(Score::Value), max_score)
        })
    }

    /// Canonical original query range, cut IDs, walk and edits, or None above max_score.
    /// For overlap pass free_ends=(query_prefix, query_suffix, graph_prefix, graph_suffix).
    #[pyo3(signature = (query, target, *, mode=None, max_score=None, free_ends=None, strand=None))]
    fn align(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
        strand: Option<&str>,
    ) -> PyResult<Option<GraphAlignment>> {
        if let Some(policy) = policy(strand)? {
            return self.strands.align(
                query,
                target,
                self.scoring(mode, free_ends, max_score)?,
                policy,
            );
        }
        let mode = objective(mode, free_ends)?;
        let k = max_score.unwrap_or(usize::MAX);
        on_graph(&self.worker, query, target, |worker, q, d| {
            let hit = cost_worker!(worker, |a| match mode {
                Mode::Global => a
                    .align_at_most(q, d, k)
                    .map_err(failure)?
                    .map(GraphAlignment::global),
                Mode::Prefix => a
                    .align_prefix_at_most(q, d, k)
                    .map_err(failure)?
                    .map(GraphAlignment::from),
                Mode::Infix => a
                    .align_infix_at_most(q, d, k)
                    .map_err(failure)?
                    .map(GraphAlignment::from),
                Mode::Overlap(f) => a
                    .align_overlap_at_most(q, d, f, k)
                    .map_err(overlap_error)?
                    .map(GraphAlignment::from),
            });
            cost_result(hit, max_score)
        })
    }

    /// Stream scores in input order, with None on a miss.
    /// An explicit strand returns GraphScore objects instead of integers.
    /// Use bounds for one inclusive maximum cost or None per query.
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (queries, target, *, mode=None, max_score=None, free_ends=None, bounds=None, batch_size=1024, batch_bytes=1048576, strand=None))]
    fn score_iter(
        &self,
        queries: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
        strand: Option<&str>,
    ) -> PyResult<GraphIter> {
        GraphIter::new(
            queries,
            target,
            self.scoring(mode, free_ends, max_score)?,
            bounds,
            Output::Scores,
            (batch_size, batch_bytes),
            policy(strand)?,
        )
    }

    /// Collect score_iter into a list, retaining every result.
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (queries, target, *, mode=None, max_score=None, free_ends=None, bounds=None, batch_size=1024, batch_bytes=1048576, strand=None))]
    fn score_many(
        &self,
        queries: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
        strand: Option<&str>,
    ) -> PyResult<Py<PyList>> {
        self.score_iter(
            queries,
            target,
            mode,
            max_score,
            free_ends,
            bounds,
            batch_size,
            batch_bytes,
            strand,
        )?
        .collect(queries.py())
    }

    /// Stream owned graph alignments in input order, with None on a miss.
    /// The query range refers to the original read on either strand.
    /// Use bounds for one inclusive maximum cost or None per query.
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (queries, target, *, mode=None, max_score=None, free_ends=None, bounds=None, batch_size=1024, batch_bytes=1048576, strand=None))]
    fn align_iter(
        &self,
        queries: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
        strand: Option<&str>,
    ) -> PyResult<GraphIter> {
        GraphIter::new(
            queries,
            target,
            self.scoring(mode, free_ends, max_score)?,
            bounds,
            Output::Paths,
            (batch_size, batch_bytes),
            policy(strand)?,
        )
    }

    /// Collect align_iter into a list, retaining every result.
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (queries, target, *, mode=None, max_score=None, free_ends=None, bounds=None, batch_size=1024, batch_bytes=1048576, strand=None))]
    fn align_many(
        &self,
        queries: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
        strand: Option<&str>,
    ) -> PyResult<Py<PyList>> {
        self.align_iter(
            queries,
            target,
            mode,
            max_score,
            free_ends,
            bounds,
            batch_size,
            batch_bytes,
            strand,
        )?
        .collect(queries.py())
    }
}

/// Maximize similarity inside both the query and one graph spelling.
/// A match earns reward. Mismatches and whole gaps subtract penalties.
/// With second_gap use the cheaper line per run.
/// Choose strand='reverse' or 'both' for literal DNA IUPAC queries (no U).
/// The graph stays forward. Ties favor the original query.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct GraphLocalAligner {
    worker: Mutex<graph::LocalAligner>,
    scoring: batch::Scoring,
    strands: Scalar,
}

#[pymethods]
impl GraphLocalAligner {
    #[new]
    #[pyo3(signature = (reward=2, mismatch=1, gap_open=0, gap_extend=2, *, second_gap=None))]
    fn new(
        reward: usize,
        mismatch: usize,
        gap_open: usize,
        gap_extend: usize,
        second_gap: Option<(usize, usize)>,
    ) -> PyResult<Self> {
        let worker = match second_gap {
            None => graph::LocalAligner::new(reward, mismatch, gap_open, gap_extend),
            Some((open, extend)) => graph::LocalAligner::two_piece(
                reward,
                mismatch,
                Gap {
                    open: gap_open,
                    extend: gap_extend,
                },
                Gap { open, extend },
            ),
        }
        .map_err(failure)?;
        Ok(Self {
            worker: Mutex::new(worker),
            strands: Scalar::default(),
            scoring: batch::Scoring {
                mode: batch::Mode::Local { reward },
                mismatch,
                gap: Gap {
                    open: gap_open,
                    extend: gap_extend,
                },
                second_gap: second_gap.map(|(open, extend)| Gap { open, extend }),
                bound: None,
            },
        })
    }

    /// Bind a target and similarity policy for comparisons and support.
    /// Leave min_score unset for an unbounded search, including alternatives.
    #[pyo3(signature = (target, *, min_score=None, strand="forward"))]
    fn evidence(
        &self,
        target: &Bound<'_, PyAny>,
        min_score: Option<usize>,
        strand: &str,
    ) -> PyResult<GraphEvidence> {
        GraphEvidence::new(
            target,
            batch::Scoring {
                bound: min_score,
                ..self.scoring
            },
            strand,
        )
    }

    /// Maximum similarity without traceback, or None below the inclusive min_score.
    /// An explicit strand ('forward', 'reverse' or 'both') returns GraphScore instead of int.
    #[pyo3(signature = (query, target, *, min_score=0, strand=None))]
    fn score(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        min_score: usize,
        strand: Option<&str>,
    ) -> PyResult<Option<Score>> {
        if let Some(policy) = policy(strand)? {
            return self.strands.score(
                query,
                target,
                batch::Scoring {
                    bound: Some(min_score),
                    ..self.scoring
                },
                policy,
            );
        }
        on_graph(&self.worker, query, target, |a, q, d| {
            Ok(a.score_at_least(q, d, min_score)
                .map_err(failure)?
                .map(Score::Value))
        })
    }

    /// Canonical local match, or None below min_score.
    /// At score zero both cuts are Dag.SOURCE and the oriented range is (0, 0).
    #[pyo3(signature = (query, target, *, min_score=0, strand=None))]
    fn align(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        min_score: usize,
        strand: Option<&str>,
    ) -> PyResult<Option<GraphAlignment>> {
        if let Some(policy) = policy(strand)? {
            return self.strands.align(
                query,
                target,
                batch::Scoring {
                    bound: Some(min_score),
                    ..self.scoring
                },
                policy,
            );
        }
        on_graph(&self.worker, query, target, |a, q, d| {
            let hit = a.align_at_least(q, d, min_score).map_err(failure)?;
            Ok(hit.map(GraphAlignment::from))
        })
    }

    /// Stream scores in input order, with None on a miss.
    /// An explicit strand returns GraphScore objects instead of integers.
    /// Use bounds for one inclusive minimum similarity or None per query.
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (queries, target, *, min_score=None, bounds=None, batch_size=1024, batch_bytes=1048576, strand=None))]
    fn score_iter(
        &self,
        queries: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        min_score: Option<usize>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
        strand: Option<&str>,
    ) -> PyResult<GraphIter> {
        GraphIter::new(
            queries,
            target,
            batch::Scoring {
                bound: min_score,
                ..self.scoring
            },
            bounds,
            Output::Scores,
            (batch_size, batch_bytes),
            policy(strand)?,
        )
    }

    /// Collect score_iter into a list, retaining every result.
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (queries, target, *, min_score=None, bounds=None, batch_size=1024, batch_bytes=1048576, strand=None))]
    fn score_many(
        &self,
        queries: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        min_score: Option<usize>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
        strand: Option<&str>,
    ) -> PyResult<Py<PyList>> {
        self.score_iter(
            queries,
            target,
            min_score,
            bounds,
            batch_size,
            batch_bytes,
            strand,
        )?
        .collect(queries.py())
    }

    /// Stream owned graph alignments in input order, with None on a miss.
    /// The query range refers to the original read on either strand.
    /// Use bounds for one inclusive minimum similarity or None per query.
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (queries, target, *, min_score=None, bounds=None, batch_size=1024, batch_bytes=1048576, strand=None))]
    fn align_iter(
        &self,
        queries: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        min_score: Option<usize>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
        strand: Option<&str>,
    ) -> PyResult<GraphIter> {
        GraphIter::new(
            queries,
            target,
            batch::Scoring {
                bound: min_score,
                ..self.scoring
            },
            bounds,
            Output::Paths,
            (batch_size, batch_bytes),
            policy(strand)?,
        )
    }

    /// Collect align_iter into a list, retaining every result.
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (queries, target, *, min_score=None, bounds=None, batch_size=1024, batch_bytes=1048576, strand=None))]
    fn align_many(
        &self,
        queries: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        min_score: Option<usize>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
        strand: Option<&str>,
    ) -> PyResult<Py<PyList>> {
        self.align_iter(
            queries,
            target,
            min_score,
            bounds,
            batch_size,
            batch_bytes,
            strand,
        )?
        .collect(queries.py())
    }
}
