//! Progressive graphs. Mutations use the Rust update once. Python gets
//! its own copy of the new read path and an owned prior alignment.

mod selection;
pub(crate) use selection::ConsensusEvidence;

use crate::{
    aligner::workspace,
    graph::{Dag, GraphAligner, GraphAlignment, copy_items, failure},
    iterable, sequence,
};
use bitfront::{
    graph::{Alignment, Error},
    poa,
};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyBytes;
use std::sync::Mutex;

/// Supported path at the time of extraction. Counts have no confidence calibration.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct Consensus(poa::Consensus);

#[pymethods]
impl Consensus {
    #[getter]
    fn sequence<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        PyBytes::new_with(py, self.0.sequence.len(), |data| {
            data.copy_from_slice(&self.0.sequence);
            Ok(())
        })
    }

    #[getter]
    fn walk(&self) -> &[usize] {
        &self.0.walk
    }

    /// Traversal counts in path order, including both endpoint edges.
    #[getter]
    fn edge_support(&self) -> &[usize] {
        &self.0.edge_support
    }

    #[getter]
    fn total_support(&self) -> u128 {
        self.0.total_support
    }
}

/// One observed byte, its stable alignment column ID and read count.
#[pyclass(module = "bitfront", frozen, get_all)]
pub(super) struct PoaNode {
    byte: u8,
    column: usize,
    support: usize,
}

/// The previous alignment and newly recorded path for a single addition.
#[pyclass(module = "bitfront")]
pub(super) struct PoaAddition {
    /// Alignment against the graph before the read was added.
    #[pyo3(get)]
    alignment: Py<GraphAlignment>,
    read_path: Vec<usize>,
}

#[pymethods]
impl PoaAddition {
    /// One node per read byte, including inserted bytes and omitting deletions.
    #[getter]
    fn read_path(&self) -> &[usize] {
        &self.read_path
    }
}

/// A progressive graph seeded with one read. Read order can affect the result.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct PoaGraph(Mutex<poa::Graph>);

impl PoaGraph {
    pub(super) fn read<T: Send>(
        &self,
        py: Python<'_>,
        operation: impl FnOnce(&poa::Graph) -> PyResult<T> + Send,
    ) -> PyResult<T> {
        py.detach(|| {
            let g = workspace(&self.0)?;
            operation(&g)
        })
    }
}

#[pymethods]
impl PoaGraph {
    #[new]
    fn new(read: &Bound<'_, PyAny>) -> PyResult<Self> {
        let bytes = sequence(read)?;
        let g = read
            .py()
            .detach(|| poa::Graph::from_read(bytes))
            .map_err(failure)?;
        Ok(Self(Mutex::new(g)))
    }

    /// Consume a nonempty iterable once, in order. Individual reads may be empty.
    #[staticmethod]
    fn from_reads(reads: &Bound<'_, PyAny>, aligner: &GraphAligner) -> PyResult<Self> {
        let py = reads.py();
        py.detach(|| aligner.single(|_| Ok(())))?;
        let mut it = iterable(reads)?;
        let first = it
            .next()
            .ok_or_else(|| PyValueError::new_err("expected at least one read"))??;
        let bytes = sequence(&first)?;
        let mut g = py
            .detach(|| poa::Graph::from_read(bytes))
            .map_err(failure)?;
        drop(first);
        for item in it {
            let item = item?;
            let bytes = sequence(&item)?;
            py.detach(|| aligner.single(|a| g.add(a, bytes).map(drop)))?;
        }
        Ok(Self(Mutex::new(g)))
    }

    /// Align once to the previous graph, then record the read. Requires one gap penalty.
    fn add(&self, aligner: &GraphAligner, read: &Bound<'_, PyAny>) -> PyResult<Py<PoaAddition>> {
        let py = read.py();
        let bytes = sequence(read)?;
        // Reserve both Python objects and the owned path before updating.
        // Neither result is visible to the caller until both are complete.
        let slot = GraphAlignment::global(Alignment {
            score: 0,
            query: 0..0,
            walk: Vec::new(),
            runs: Vec::new(),
        });
        let alignment = Py::new(py, slot)?;
        let result = Py::new(
            py,
            PoaAddition {
                alignment,
                read_path: Vec::new(),
            },
        )?;
        let (hit, path) = py.detach(|| {
            let mut g = workspace(&self.0)?;
            aligner.single(|a| {
                let mut path = Vec::new();
                path.try_reserve_exact(bytes.len())
                    .map_err(|_| Error::InputTooLong)?;
                let added = g.add_with_path(a, bytes)?;
                path.extend_from_slice(added.read_path);
                Ok((GraphAlignment::global(added.alignment), path))
            })
        })?;
        {
            let mut added = result.borrow_mut(py);
            *added.alignment.borrow_mut(py) = hit;
            added.read_path = path;
        }
        Ok(result)
    }

    /// Copy the current alignment target, independent of later additions.
    fn snapshot(&self, py: Python<'_>) -> PyResult<Dag> {
        self.read(py, |g| g.snapshot().map(Dag::from).map_err(failure))
    }

    /// Export forward GFA with one path per input index where representable.
    fn to_gfa<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, pyo3::types::PyString>> {
        let mut out = crate::graph::io::Buffer::default();
        self.read(py, |g| Ok(g.write_gfa(&mut out)))?
            .map_err(|e| crate::graph::io::error(py, e))?;
        out.text(py)
    }

    /// Stream the current DAG and its read paths to a binary file object.
    fn write_gfa(&self, file: &Bound<'_, PyAny>) -> PyResult<()> {
        let (dag, count) = self.read(file.py(), |g| {
            Ok((g.snapshot().map_err(failure)?, g.paths().len()))
        })?;
        crate::graph::io::write(file, |out| {
            dag.write_gfa(&mut *out)?;
            // Each addition only appends to the path list. Capture the
            // original prefix one row at a time, dropping the guard before
            // any file callback can add another read.
            let mut row = crate::graph::io::Buffer::default();
            for index in 0..count {
                workspace(&self.0)
                    .map_err(std::io::Error::other)?
                    .write_gfa_path(index, &mut row)?;
                row.drain(out)?;
            }
            Ok(())
        })
    }

    /// Byte, stable column ID and support, or None for an unknown ID or endpoint.
    fn node(&self, py: Python<'_>, id: usize) -> PyResult<Option<PoaNode>> {
        self.read(py, |g| {
            Ok(g.node(id).map(|n| PoaNode {
                byte: n.byte,
                column: n.column,
                support: n.support,
            }))
        })
    }

    /// Triples of predecessor ID, successor ID and traversal count.
    fn edges(&self, py: Python<'_>) -> PyResult<Vec<(usize, usize, usize)>> {
        self.read(py, |g| {
            copy_items(g.edges().iter().map(|e| (e.from, e.to, e.support)))
        })
    }

    /// Stable column IDs in current alignment order.
    fn columns(&self, py: Python<'_>) -> PyResult<Vec<usize>> {
        self.read(py, |g| copy_items(g.columns().iter().copied()))
    }

    /// Copy the path of every read in input order.
    fn paths(&self, py: Python<'_>) -> PyResult<Vec<Vec<usize>>> {
        self.read(py, |g| {
            let mut paths = Vec::new();
            paths
                .try_reserve_exact(g.paths().len())
                .map_err(|_| failure(Error::InputTooLong))?;
            for path in g.paths() {
                paths.push(copy_items(path.iter().copied())?);
            }
            Ok(paths)
        })
    }

    /// Iterate over rows of byte values with None for gaps. Adding a read invalidates the iterator.
    fn msa(slf: Py<Self>, py: Python<'_>) -> PyResult<Rows> {
        let count = slf.get().read(py, |g| Ok(g.paths().len()))?;
        Ok(Rows {
            graph: Some(slf),
            next: 0,
            count,
        })
    }

    /// Capture a graph-bound version and its edge counts for use across calls.
    fn consensus_evidence(slf: Py<Self>, py: Python<'_>) -> PyResult<ConsensusEvidence> {
        Self::evidence(slf, py)
    }

    /// Validate stable byte IDs, including both implied endpoint transitions.
    /// Pass evidence to reject any additions since it was captured.
    #[pyo3(signature = (ids, *, evidence=None))]
    fn consensus_from_walk(
        &self,
        ids: &Bound<'_, PyAny>,
        evidence: Option<&ConsensusEvidence>,
    ) -> PyResult<Consensus> {
        self.validate_ids(ids, evidence)
    }

    /// Select by incoming edge priority (default), heaviest_path, weighted or robust.
    /// Robust estimates a single word from read histories. It can be much slower
    /// and raises OverflowError on inputs beyond its size or storage limits.
    /// Only weighted accepts edge_weight (1), node_weight (0) and min_edge_support (0).
    #[pyo3(signature = (*, method="incoming", edge_weight=None, node_weight=None, min_edge_support=None))]
    fn consensus(
        &self,
        py: Python<'_>,
        method: &str,
        edge_weight: Option<&Bound<'_, PyAny>>,
        node_weight: Option<&Bound<'_, PyAny>>,
        min_edge_support: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Consensus> {
        self.named(py, method, edge_weight, node_weight, min_edge_support)
    }

    /// Maximize the sum of scorer(src, dst, count), called once per edge
    /// in sorted (src, dst) order. Return an integer or None to exclude.
    #[pyo3(signature = (scorer, *, evidence=None))]
    fn consensus_by(
        &self,
        scorer: &Bound<'_, PyAny>,
        evidence: Option<&ConsensusEvidence>,
    ) -> PyResult<Consensus> {
        self.callback(scorer, evidence)
    }

    /// Use a mapping or ((src, dst), score) pairs. Supply every edge once,
    /// including excluded edges (None). An addition invalidates the call.
    #[pyo3(signature = (scores, *, evidence=None))]
    fn consensus_from_scores(
        &self,
        scores: &Bound<'_, PyAny>,
        evidence: Option<&ConsensusEvidence>,
    ) -> PyResult<Consensus> {
        self.bulk(scores, evidence)
    }
}

// Keep the owning graph alive, borrowing it for just one row per pull.
#[pyclass(module = "bitfront", name = "_PoaRows")]
struct Rows {
    graph: Option<Py<PoaGraph>>,
    next: usize,
    count: usize,
}

#[pymethods]
impl Rows {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<Vec<Option<u8>>>> {
        let Some(graph) = self.graph.take() else {
            return Ok(None);
        };
        let (index, count) = (self.next, self.count);
        let row = graph.get().read(py, |g| {
            if g.paths().len() != count {
                return Err(PyRuntimeError::new_err(
                    "graph changed during MSA iteration",
                ));
            }
            g.msa().nth(index).map(copy_items).transpose()
        })?;
        self.next += 1;
        if self.next < count {
            self.graph = Some(graph);
        }
        Ok(row)
    }
}
