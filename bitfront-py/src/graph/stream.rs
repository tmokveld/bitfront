//! Freeze the target before invoking either input's iterator protocol.
//! Native workers borrow bytes only until the current join completes.

use super::{Dag, GraphAlignment, GraphScore, PoaGraph, failure, overlap_error, strands};
use crate::{
    iterable,
    stream::{Output, Sequence, Source, indexed},
};
use bitfront::graph::{
    Placement, StrandError, StrandPlacement, StrandPolicy, StrandScore,
    batch::{self, Aligner, Request, Scoring},
};
use pyo3::{
    IntoPyObjectExt,
    exceptions::{PyRuntimeError, PyTypeError, PyValueError},
    prelude::*,
    pyclass::{PyTraverseError, PyVisit},
    types::{PyInt, PyIterator, PyList},
};

type Slots<T, E = batch::Error> = std::vec::IntoIter<Result<Option<T>, E>>;

enum Rows {
    Scores(Slots<usize>),
    Paths(Slots<Placement>),
    StrandScores(StrandPolicy, Slots<StrandScore, StrandError>),
    StrandPaths(StrandPolicy, Slots<StrandPlacement, StrandError>),
}

struct Stream {
    source: Source,
    bounds: Option<Py<PyIterator>>,
    shared: Option<usize>,
    dag: Py<Dag>,
    worker: Aligner,
    // Only the uncomputed suffix of the current input batch. Expose
    // these owners to GC, including bytes and str subclasses.
    inputs: std::vec::IntoIter<Request<Sequence>>,
    rows: Rows,
}

impl Stream {
    fn read(&mut self, py: Python<'_>) -> PyResult<bool> {
        let mut bounds = self.bounds.as_ref().map(|b| b.bind(py).clone());
        let inputs = self.source.batch(py, |item, index| {
            let seq = Sequence::item(item, index, "")?;
            let len = seq.bytes(py).len();
            let bound = if let Some(iter) = &mut bounds {
                let value = iter
                    .next()
                    .transpose()?
                    .ok_or_else(|| PyValueError::new_err(format!("item {index}: missing bound")))?;
                if !value.is_none() && !value.is_instance_of::<PyInt>() {
                    return Err(PyTypeError::new_err(format!(
                        "item {index}: expected an integer bound or None"
                    )));
                }
                value
                    .extract::<Option<usize>>()
                    .map_err(|e| indexed(py, e, index, " bound"))?
            } else {
                self.shared
            };
            Ok((Request::new(seq, bound), len))
        })?;
        if inputs.is_empty() {
            // Inspect at most one extra bound, and only on clean query EOF.
            if let Some(mut iter) = bounds
                && iter.next().transpose()?.is_some()
            {
                return Err(PyValueError::new_err(format!(
                    "item {}: extra bound",
                    self.source.index
                )));
            }
            return Ok(false);
        }
        self.inputs = inputs.into_iter();
        Ok(true)
    }

    fn fill(&mut self, py: Python<'_>) -> PyResult<bool> {
        if self.inputs.len() == 0 && !self.read(py)? {
            return Ok(false);
        }
        let dag = self.dag.get().0.dag();
        let mut n = self.inputs.len();
        if matches!(self.rows, Rows::Paths(_) | Rows::StrandPaths(..)) && n > 1 {
            n = n.min(py.detach(|| batch::placement_window(dag)));
        }
        let queries: Vec<_> = self.inputs.as_slice()[..n]
            .iter()
            .map(|r| Request::new(r.query.bytes(py), r.bound))
            .collect();
        let worker = &mut self.worker;
        match &mut self.rows {
            Rows::Scores(rows) => {
                *rows = py.detach(|| worker.score_batch(&queries, dag)).into_iter()
            }
            Rows::Paths(rows) => {
                *rows = py.detach(|| worker.align_batch(&queries, dag)).into_iter()
            }
            Rows::StrandScores(policy, rows) => {
                *rows = py
                    .detach(|| worker.strands(*policy).score_batch(&queries, dag))
                    .into_iter()
            }
            Rows::StrandPaths(policy, rows) => {
                *rows = py
                    .detach(|| worker.strands(*policy).align_batch(&queries, dag))
                    .into_iter()
            }
        }
        // All detached borrows ended at the join. Release the processed
        // owners while reentrant next() still sees a busy stream.
        if n == self.inputs.len() {
            self.inputs = Default::default();
        } else {
            self.inputs.by_ref().take(n).for_each(drop);
        }
        Ok(true)
    }

    fn next<'py>(&mut self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
        let remaining = match &self.rows {
            Rows::Scores(rows) => rows.len(),
            Rows::Paths(rows) => rows.len(),
            Rows::StrandScores(_, rows) => rows.len(),
            Rows::StrandPaths(_, rows) => rows.len(),
        };
        let index = self.source.index - self.inputs.len() as u64 - remaining as u64;
        if remaining == 0 && !self.fill(py)? {
            return Ok(None);
        }
        let error = |e| indexed(py, overlap_error(e), index, "");
        let strand_error = |e| indexed(py, strands::error(e), index, "");
        match &mut self.rows {
            Rows::Scores(rows) => rows.next().unwrap().map_err(error)?.into_bound_py_any(py),
            Rows::Paths(rows) => rows
                .next()
                .unwrap()
                .map_err(error)?
                .map(GraphAlignment::from)
                .into_bound_py_any(py),
            Rows::StrandScores(_, rows) => rows
                .next()
                .unwrap()
                .map_err(strand_error)?
                .map(GraphScore)
                .into_bound_py_any(py),
            Rows::StrandPaths(_, rows) => rows
                .next()
                .unwrap()
                .map_err(strand_error)?
                .map(GraphAlignment)
                .into_bound_py_any(py),
        }
        .map(Some)
    }
}

#[pyclass(module = "bitfront._native", name = "_GraphIter")]
pub(super) struct GraphIter {
    state: Option<Stream>,
    busy: bool,
}

impl GraphIter {
    pub(super) fn new(
        queries: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        scoring: Scoring,
        bounds: Option<&Bound<'_, PyAny>>,
        output: Output,
        limits: (isize, isize),
        policy: Option<StrandPolicy>,
    ) -> PyResult<Self> {
        if scoring.bound.is_some() && bounds.is_some() {
            return Err(PyValueError::new_err("pass a shared threshold or bounds"));
        }
        let worker = Aligner::new(scoring).map_err(failure)?;
        let py = queries.py();
        let dag = if let Ok(d) = target.cast::<Dag>() {
            d.clone().unbind()
        } else if let Ok(g) = target.cast::<PoaGraph>() {
            let snapshot = g
                .get()
                .read(py, |graph| graph.snapshot().map_err(failure))?;
            Py::new(py, Dag::from(snapshot))?
        } else {
            return Err(PyTypeError::new_err("expected a Dag or PoaGraph target"));
        };
        let source = Source::new(queries, limits.0, limits.1)?;
        let bounds = bounds.map(iterable).transpose()?.map(Bound::unbind);
        Ok(Self {
            state: Some(Stream {
                source,
                bounds,
                shared: scoring.bound,
                dag,
                worker,
                inputs: Default::default(),
                rows: match (output, policy) {
                    (Output::Scores, None) => Rows::Scores(Default::default()),
                    (Output::Paths, None) => Rows::Paths(Default::default()),
                    (Output::Scores, Some(p)) => Rows::StrandScores(p, Default::default()),
                    (Output::Paths, Some(p)) => Rows::StrandPaths(p, Default::default()),
                },
            }),
            busy: false,
        })
    }

    pub(super) fn collect(self, py: Python<'_>) -> PyResult<Py<PyList>> {
        let mut stream = self.state.unwrap();
        let out = PyList::empty(py);
        while let Some(value) = stream.next(py)? {
            out.append(value)?;
        }
        Ok(out.unbind())
    }
}

#[pymethods]
impl GraphIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__<'py>(slf: &Bound<'py, Self>) -> PyResult<Option<Bound<'py, PyAny>>> {
        // Release the Python borrow before callbacks, finalizers or detaching.
        // Recursive next() must not start a second chunk.
        let mut stream = {
            let mut this = slf.try_borrow_mut()?;
            if this.busy {
                return Err(PyRuntimeError::new_err("graph iterator is already running"));
            }
            let Some(stream) = this.state.take() else {
                return Ok(None);
            };
            this.busy = true;
            stream
        };
        let result = stream.next(slf.py());
        let mut this = slf.try_borrow_mut()?;
        this.busy = false;
        if matches!(result, Ok(Some(_))) {
            this.state = Some(stream);
        }
        result
    }

    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(stream) = &self.state {
            stream.source.traverse(visit)?;
            visit.call(&stream.dag)?;
            visit.call(&stream.bounds)?;
            for item in stream.inputs.as_slice() {
                match &item.query {
                    Sequence::Bytes(b) => visit.call(b)?,
                    Sequence::Text(s) => visit.call(s.as_py_str())?,
                }
            }
        }
        Ok(())
    }

    fn __clear__(&mut self) {
        self.state = None;
    }
}
