//! Capture the version before any Python iteration or scoring. An add
//! always appends a path, even when it only changes support counts.
use super::{Consensus, PoaGraph};
use crate::graph::{copy_items, failure};
use bitfront::{graph::Error, poa};
use pyo3::{
    exceptions::{PyOverflowError, PyRuntimeError, PyTypeError, PyValueError},
    prelude::*,
    types::{PyBool, PyInt},
};

type Triple = (usize, usize, usize);

/// Graph-bound edge counts at one version. The edges property returns a copy.
#[pyclass(module = "bitfront", frozen)]
pub(crate) struct ConsensusEvidence {
    owner: Py<PoaGraph>,
    #[pyo3(get)]
    read_count: usize,
    edges: Vec<Triple>,
}

#[pymethods]
impl ConsensusEvidence {
    #[getter]
    fn edges(&self) -> PyResult<Vec<Triple>> {
        copy_items(self.edges.iter().copied())
    }
}

fn changed() -> PyErr {
    PyRuntimeError::new_err("graph changed since consensus evidence was captured")
}

pub(super) fn selection_error<E: std::fmt::Display>(error: poa::ConsensusError<E>) -> PyErr {
    match error {
        poa::ConsensusError::Construction(e) => crate::graph::failure(e),
        poa::ConsensusError::InputTooLong
        | poa::ConsensusError::RobustLimit { .. }
        | poa::ConsensusError::ScoreOverflow => PyOverflowError::new_err(error.to_string()),
        _ => PyValueError::new_err(error.to_string()),
    }
}

fn node_id(id: &Bound<'_, PyAny>, position: usize) -> PyResult<usize> {
    if id.is_instance_of::<PyBool>() {
        return Err(PyTypeError::new_err(format!(
            "boolean ID at position {position}"
        )));
    }
    id.extract().map_err(|e: PyErr| {
        if id.is_instance_of::<PyInt>() && e.is_instance_of::<PyOverflowError>(id.py()) {
            PyOverflowError::new_err(format!("node ID out of range at position {position}"))
        } else {
            e
        }
    })
}

impl PoaGraph {
    pub(super) fn evidence(owner: Py<Self>, py: Python<'_>) -> PyResult<ConsensusEvidence> {
        let (read_count, edges) = owner.get().read(py, |g| {
            let edges = copy_items(g.edges().iter().map(|e| (e.from, e.to, e.support)))?;
            Ok((g.paths().len(), edges))
        })?;
        Ok(ConsensusEvidence {
            owner,
            read_count,
            edges,
        })
    }

    fn capture<T: Send>(
        &self,
        py: Python<'_>,
        evidence: Option<&ConsensusEvidence>,
        take: impl FnOnce(&poa::Graph) -> PyResult<T> + Send,
    ) -> PyResult<(usize, T)> {
        if evidence.is_some_and(|e| !std::ptr::eq(self, e.owner.get())) {
            return Err(PyValueError::new_err("evidence belongs to another graph"));
        }
        let expected = evidence.map(|e| e.read_count);
        self.read(py, |g| {
            let version = g.paths().len();
            if expected.is_some_and(|n| n != version) {
                return Err(changed());
            }
            Ok((version, take(g)?))
        })
    }

    fn finish(
        &self,
        py: Python<'_>,
        version: usize,
        select: impl FnOnce(&poa::Graph) -> PyResult<poa::Consensus> + Send,
    ) -> PyResult<Consensus> {
        self.read(py, |g| {
            if g.paths().len() != version {
                return Err(changed());
            }
            select(g).map(Consensus)
        })
    }

    pub(super) fn validate_ids(
        &self,
        ids: &Bound<'_, PyAny>,
        evidence: Option<&ConsensusEvidence>,
    ) -> PyResult<Consensus> {
        let py = ids.py();
        let (version, bound) = self.capture(py, evidence, |g| Ok(g.dag().nodes().len()))?;
        let mut path = Vec::new();
        // Ignore length hints. Never ask for more than one excess ID.
        for item in ids.try_iter()? {
            let item = item?;
            let position = path.len();
            let id = node_id(&item, position)?;
            if position == bound {
                return Err(PyValueError::new_err(format!(
                    "too many walk IDs, excess node {id} at position {position}"
                )));
            }
            path.try_reserve(1)
                .map_err(|_| failure(Error::InputTooLong))?;
            path.push(id);
        }
        self.finish(py, version, |g| {
            g.consensus_from_walk(&path).map_err(selection_error)
        })
    }
}

type Pair = (usize, usize);
type Entry = (Pair, Option<i128>);

fn integer<'py, T: pyo3::conversion::FromPyObjectOwned<'py>>(
    obj: &Bound<'py, PyAny>,
) -> PyResult<T> {
    if obj.is_instance_of::<PyBool>() {
        return Err(PyTypeError::new_err("expected an integer, got a boolean"));
    }
    obj.extract().map_err(Into::into)
}

fn score(value: &Bound<'_, PyAny>) -> PyResult<Option<i128>> {
    if value.is_none() {
        return Ok(None);
    }
    if value.is_exact_instance_of::<PyInt>() {
        return value.extract().map(Some);
    }
    if value.is_instance_of::<PyBool>() {
        return Err(PyTypeError::new_err("expected an integer, got a boolean"));
    }
    // ABI3 i128 conversion can shift the original object to get its high
    // bits. Normalize exactly once, before extracting either half. This
    // also avoids overridable shifts on int subclasses.
    let n = value
        .py()
        .import("operator")?
        .call_method1("index", (value,))?;
    n.cast_exact::<PyInt>()?.extract().map(Some)
}

// An entry and its key must each be a pair. Tuple extraction does not
// consume arbitrary nested iterables or trust their length hints.
fn table(obj: &Bound<'_, PyAny>, count: usize) -> PyResult<Vec<Entry>> {
    let items = match obj.getattr_opt("items")? {
        Some(items) => items.call0()?,
        None => obj.clone(),
    };
    let mut entries = Vec::new();
    entries
        .try_reserve_exact(count)
        .map_err(|_| failure(Error::InputTooLong))?;
    for item in items.try_iter()? {
        let item = item?;
        if entries.len() == count {
            return Err(PyValueError::new_err("extra consensus score entry"));
        }
        let ((from, to), value) =
            item.extract::<((Bound<'_, PyAny>, Bound<'_, PyAny>), Bound<'_, PyAny>)>()?;
        let pair = (node_id(&from, entries.len())?, node_id(&to, entries.len())?);
        entries.push((pair, score(&value)?));
    }
    // Sort by identity, never by the storage order of Graph::edges().
    entries.sort_unstable_by_key(|entry| entry.0);
    for w in entries.windows(2) {
        if w[0].0 == w[1].0 {
            return Err(PyValueError::new_err(format!(
                "duplicate score for edge {:?}",
                w[0].0
            )));
        }
    }
    if entries.len() != count {
        return Err(PyValueError::new_err(format!(
            "expected {count} edge scores, received {}",
            entries.len()
        )));
    }
    Ok(entries)
}

impl PoaGraph {
    pub(super) fn named(
        &self,
        py: Python<'_>,
        method: &str,
        edge_weight: Option<&Bound<'_, PyAny>>,
        node_weight: Option<&Bound<'_, PyAny>>,
        min_edge_support: Option<&Bound<'_, PyAny>>,
        threads: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Consensus> {
        use poa::ConsensusMethod::*;
        if threads.is_some() && method != "robust" {
            return Err(PyValueError::new_err("threads requires method='robust'"));
        }
        if method == "weighted" {
            let (version, ()) = self.capture(py, None, |_| Ok(()))?;
            let default = poa::ConsensusWeights::default();
            let weights = poa::ConsensusWeights {
                edge_weight: edge_weight
                    .map(integer)
                    .transpose()?
                    .unwrap_or(default.edge_weight),
                node_weight: node_weight
                    .map(integer)
                    .transpose()?
                    .unwrap_or(default.node_weight),
                min_edge_support: min_edge_support
                    .map(integer)
                    .transpose()?
                    .unwrap_or(default.min_edge_support),
            };
            return self.finish(py, version, |g| {
                g.consensus_with(Weighted(weights)).map_err(selection_error)
            });
        }
        let choice = match method {
            "incoming" => Incoming,
            "heaviest_path" => HeaviestPath,
            "robust" => Robust,
            _ => {
                return Err(PyValueError::new_err(
                    "expected incoming, heaviest_path, weighted or robust",
                ));
            }
        };
        if edge_weight.is_some() || node_weight.is_some() || min_edge_support.is_some() {
            return Err(PyValueError::new_err(
                "weights and min_edge_support require method='weighted'",
            ));
        }
        if matches!(choice, Robust) {
            let estimator = super::estimator(py, threads)?;
            return self.read(py, |g| {
                estimator.robust(g).map(Consensus).map_err(selection_error)
            });
        }
        self.read(py, |g| match choice {
            Incoming => g.consensus().map(Consensus).map_err(failure),
            _ => g
                .consensus_with(choice)
                .map(Consensus)
                .map_err(selection_error),
        })
    }

    pub(super) fn callback(
        &self,
        scorer: &Bound<'_, PyAny>,
        evidence: Option<&ConsensusEvidence>,
    ) -> PyResult<Consensus> {
        let py = scorer.py();
        let (version, mut edges) = self.capture(py, evidence, |g| {
            copy_items(g.edges().iter().map(|e| (e.from, e.to, e.support)))
        })?;
        edges.sort_unstable();
        let mut entries = Vec::new();
        entries
            .try_reserve_exact(edges.len())
            .map_err(|_| failure(Error::InputTooLong))?;
        for (from, to, n) in edges {
            let value = scorer.call1((from, to, n))?;
            entries.push(((from, to), score(&value)?));
        }
        self.scored(py, version, &entries)
    }

    pub(super) fn bulk(
        &self,
        scores: &Bound<'_, PyAny>,
        evidence: Option<&ConsensusEvidence>,
    ) -> PyResult<Consensus> {
        let py = scores.py();
        let (version, count) = self.capture(py, evidence, |g| Ok(g.edges().len()))?;
        let entries = table(scores, count)?;
        self.scored(py, version, &entries)
    }

    fn scored(&self, py: Python<'_>, version: usize, entries: &[Entry]) -> PyResult<Consensus> {
        self.finish(py, version, |g| {
            // A successful native pass visits every edge. Equal cardinality,
            // unique keys and the lookup below prove exact coverage.
            g.try_consensus_by(|e| {
                entries
                    .binary_search_by_key(&(e.from, e.to), |item| item.0)
                    .map(|i| entries[i].1)
                    .map_err(|_| "missing score")
            })
            .map_err(selection_error)
        })
    }
}
