//! Graph targets and their own alignment workers. Acquire the graph
//! before the worker when sharing both, always with Python detached.

use crate::{Span, aligner::workspace, poa::PoaGraph, sequence};
use bitfront::{
    CigarFormat,
    affine::Gap,
    graph::{self, Error},
};
use pyo3::exceptions::{PyOverflowError, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::{conversion::FromPyObjectOwned, types::PyString};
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
    result.map(Dag).map_err(|e| match e {
        graph::BuildError::InputTooLong => failure(Error::InputTooLong),
        _ => PyValueError::new_err(e.to_string()),
    })
}

/// Immutable target with (ID, byte value) nodes and explicit (from, to) edges.
/// Use DagBuilder to connect sequences and infer the endpoint edges.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct Dag(pub(super) graph::Dag);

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

    /// Stable IDs and byte values, in topological order.
    fn nodes(&self, py: Python<'_>) -> PyResult<Vec<(usize, u8)>> {
        py.detach(|| copy_items(self.0.nodes()))
    }

    /// Directed edges, including transitions at both endpoints.
    fn edges(&self, py: Python<'_>) -> PyResult<Vec<Span>> {
        py.detach(|| copy_items(self.0.edges()))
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

/// Whole query aligned to a walk. The cuts are IDs of preceding vertices or Dag.SOURCE.
#[pyclass(module = "bitfront")]
pub(super) struct GraphAlignment(graph::Placement);

impl GraphAlignment {
    pub(super) fn global(alignment: graph::Alignment) -> Self {
        Self(graph::Placement {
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
        self.0.alignment.score
    }

    #[getter]
    fn query(&self) -> Span {
        let r = &self.0.alignment.query;
        (r.start, r.end)
    }

    /// Cut immediately before the charged walk. Always Dag.SOURCE outside infix mode.
    #[getter]
    fn start_cut(&self) -> usize {
        self.0.start
    }

    /// Last consumed vertex ID. Equals start_cut for an empty walk.
    #[getter]
    fn end_cut(&self) -> usize {
        self.0.end
    }

    /// Consumed vertex IDs in path order, including deletions.
    #[getter]
    fn walk(&self) -> &[usize] {
        &self.0.alignment.walk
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

enum Request<'a> {
    Global(&'a mut graph::Aligner),
    Prefix(&'a mut graph::Aligner),
    Infix(&'a mut graph::Aligner),
    Two(&'a mut graph::TwoPieceAligner),
}

/// Minimize whole-query cost on a Dag or a PoaGraph.
/// A gap of n bytes costs gap_open + n * gap_extend. With second_gap,
/// use the cheaper penalty per whole gap, in global mode only.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct GraphAligner(Mutex<Engine>);

impl GraphAligner {
    // Called detached. Never pull a Python iterator with the worker locked.
    pub(super) fn single<T>(
        &self,
        f: impl FnOnce(&mut graph::Aligner) -> Result<T, Error>,
    ) -> PyResult<T> {
        match &mut *workspace(&self.0)? {
            Engine::Single(a) => f(a).map_err(failure),
            Engine::Two(_) => Err(PyValueError::new_err(
                "progressive alignment requires a single gap penalty",
            )),
        }
    }

    fn solve<T: Send>(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: &str,
        max_score: Option<usize>,
        compute: impl FnOnce(Request<'_>, &[u8], &graph::Dag, usize) -> Result<Option<T>, Error> + Send,
    ) -> PyResult<Option<T>> {
        let q = sequence(query)?;
        let run = |d: &graph::Dag| {
            let mut worker = workspace(&self.0)?;
            let request = match (mode, &mut *worker) {
                ("global", Engine::Single(a)) => Request::Global(a),
                ("prefix", Engine::Single(a)) => Request::Prefix(a),
                ("infix", Engine::Single(a)) => Request::Infix(a),
                ("global", Engine::Two(a)) => Request::Two(a),
                ("prefix" | "infix", Engine::Two(_)) => {
                    return Err(PyValueError::new_err(
                        "second_gap requires global graph alignment",
                    ));
                }
                _ => {
                    return Err(PyValueError::new_err(
                        "expected global, prefix or infix mode",
                    ));
                }
            };
            let answer =
                compute(request, q, d, max_score.unwrap_or(usize::MAX)).map_err(failure)?;
            if max_score.is_none() && answer.is_none() {
                return Err(failure(Error::ScoreOverflow));
            }
            Ok(answer)
        };
        let py = query.py();
        if let Ok(d) = target.cast::<Dag>() {
            let d = d.get();
            py.detach(|| run(&d.0))
        } else if let Ok(g) = target.cast::<PoaGraph>() {
            g.get().read(py, |graph| run(graph.dag()))
        } else {
            Err(PyTypeError::new_err("expected a Dag or PoaGraph target"))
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
        Ok(Self(Mutex::new(worker)))
    }

    /// Minimum cost without traceback, or None above the inclusive max_score.
    #[pyo3(signature = (query, target, *, mode="global", max_score=None))]
    fn score(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: &str,
        max_score: Option<usize>,
    ) -> PyResult<Option<usize>> {
        self.solve(query, target, mode, max_score, |r, q, d, k| match r {
            Request::Global(a) => a.score_at_most(q, d, k),
            Request::Prefix(a) => a.score_prefix_at_most(q, d, k),
            Request::Infix(a) => a.score_infix_at_most(q, d, k),
            Request::Two(a) => a.score_at_most(q, d, k),
        })
    }

    /// Canonical alignment with cut IDs, walk and CIGAR, or None above max_score.
    #[pyo3(signature = (query, target, *, mode="global", max_score=None))]
    fn align(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: &str,
        max_score: Option<usize>,
    ) -> PyResult<Option<GraphAlignment>> {
        self.solve(query, target, mode, max_score, |r, q, d, k| {
            let answer = match r {
                Request::Global(a) => a.align_at_most(q, d, k)?.map(GraphAlignment::global),
                Request::Prefix(a) => a.align_prefix_at_most(q, d, k)?.map(GraphAlignment),
                Request::Infix(a) => a.align_infix_at_most(q, d, k)?.map(GraphAlignment),
                Request::Two(a) => a.align_at_most(q, d, k)?.map(GraphAlignment::global),
            };
            Ok(answer)
        })
    }
}
