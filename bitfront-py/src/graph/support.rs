//! A table retains the exact Dag instance for as long as it can be updated.
//! No Python callback or allocation runs under a counter lock.
use super::{
    Dag, GraphAlignment, copy_items,
    evidence::{GraphAlignmentEvidence, GraphEvidence, GraphWalkResult, policy},
    strands,
};
use crate::{aligner::workspace, iterable, sequence, stream::indexed};
use bitfront::graph::{
    self,
    support::{Error, Filter, Support, Totals},
};
use pyo3::{
    exceptions::{PyOverflowError, PyTypeError, PyValueError},
    prelude::*,
};
use std::{ops::Deref, sync::Mutex};

// Both classes are frozen. Dereferencing the owning handle never changes
// the graph and needs neither a Python attachment nor another graph index.
struct Owner(Py<Dag>);

impl Deref for Owner {
    type Target = graph::Dag;
    fn deref(&self) -> &Self::Target {
        self.0.get().0.dag()
    }
}

fn error(e: Error) -> PyErr {
    match e {
        Error::Alignment(e) => strands::error(e),
        Error::Overflow => PyOverflowError::new_err(e.to_string()),
        _ => PyValueError::new_err(e.to_string()),
    }
}

fn filter(name: &str) -> PyResult<Filter> {
    match name {
        "canonical" => Ok(Filter::Canonical),
        "exclude_strand_ties" => Ok(Filter::ExcludeStrandTies),
        "exclude_walk_ties" => Ok(Filter::ExcludeWalkTies),
        "exclude_ties" => Ok(Filter::ExcludeTies),
        _ => Err(PyValueError::new_err(
            "filter must be 'canonical', 'exclude_strand_ties', 'exclude_walk_ties' or 'exclude_ties'",
        )),
    }
}

/// Snapshot of the counts. Misses, unpaired, excluded and accepted are
/// disjoint. The two tie diagnostics can overlap and include unpaired hits.
#[pyclass(module = "bitfront", frozen, get_all, eq)]
#[derive(PartialEq)]
pub(crate) struct GraphSupportTotals {
    reads: u64,
    accepted: u64,
    misses: u64,
    unpaired: u64,
    excluded: u64,
    visits: u64,
    traversals: u64,
    strand_ties: Option<u64>,
    walk_ties: Option<u64>,
}

impl From<Totals> for GraphSupportTotals {
    fn from(t: Totals) -> Self {
        Self {
            reads: t.reads,
            accepted: t.accepted,
            misses: t.misses,
            unpaired: t.unpaired,
            excluded: t.excluded,
            visits: t.visits,
            traversals: t.traversals,
            strand_ties: t.strand_ties,
            walk_ties: t.walk_ties,
        }
    }
}

/// Support for independent reads on a fixed Dag. Create with GraphEvidence.support.
/// A failed update leaves the valid prefix available. Keep disjoint read sets
/// when merging tables.
#[pyclass(module = "bitfront", frozen)]
pub(crate) struct GraphSupport {
    view: Py<GraphEvidence>,
    filter: Filter,
    table: Mutex<Support<Owner>>,
}

impl GraphSupport {
    pub(super) fn build(view: &Bound<'_, GraphEvidence>, name: &str) -> PyResult<Self> {
        let filter = filter(name)?;
        let py = view.py();
        let owner = Owner(view.get().dag.clone_ref(py));
        let policy = view.get().policy;
        let table = py
            .detach(|| Support::new(owner, policy, filter))
            .map_err(error)?;
        Ok(Self {
            view: view.clone().unbind(),
            filter,
            table: Mutex::new(table),
        })
    }
}

#[pymethods]
impl GraphSupport {
    #[getter]
    fn target(&self, py: Python<'_>) -> Py<Dag> {
        self.view.get().dag.clone_ref(py)
    }
    #[getter]
    fn strand(&self) -> &'static str {
        policy(self.view.get().policy)
    }
    #[getter]
    fn filter(&self) -> &'static str {
        match self.filter {
            Filter::Canonical => "canonical",
            Filter::ExcludeStrandTies => "exclude_strand_ties",
            Filter::ExcludeWalkTies => "exclude_walk_ties",
            Filter::ExcludeTies => "exclude_ties",
        }
    }

    #[getter]
    fn totals(&self, py: Python<'_>) -> PyResult<GraphSupportTotals> {
        py.detach(|| Ok(workspace(&self.table)?.totals().into()))
    }

    /// Sorted (ID, matches, mismatches, deletions) rows including zeros.
    fn vertices(&self, py: Python<'_>) -> PyResult<Vec<(usize, u64, u64, u64)>> {
        py.detach(|| {
            let table = workspace(&self.table)?;
            copy_items(
                table
                    .vertices()
                    .map(|v| (v.id, v.matches, v.mismatches, v.deletions)),
            )
        })
    }

    /// Sorted (from, to, traversals) rows, excluding artificial endpoints.
    fn edges(&self, py: Python<'_>) -> PyResult<Vec<(usize, usize, u64)>> {
        py.detach(|| {
            let table = workspace(&self.table)?;
            copy_items(table.edges().map(|e| (e.from, e.to, e.traversals)))
        })
    }

    /// Count one precomputed placement or report after replay against the
    /// full original query. A filter needs its evidence even for a miss.
    fn observe(&self, query: &Bound<'_, PyAny>, result: &Bound<'_, PyAny>) -> PyResult<()> {
        let py = query.py();
        let q = sequence(query)?;
        // Borrow the existing Python result(s) before detaching. The
        // counters see only immutable Rust placements during replay.
        let (hit, alt, evidence, walks) = if result.is_none() {
            (None, None, None, None)
        } else if let Ok(report) = result.cast::<GraphWalkResult>() {
            let r = report.get();
            let hit = r.winner.as_ref().map(|h| h.try_borrow(py)).transpose()?;
            let alt = r
                .alternative
                .as_ref()
                .map(|h| h.try_borrow(py))
                .transpose()?;
            (hit, alt, r.evidence, Some(r.walks))
        } else if let Ok(report) = result.cast::<GraphAlignmentEvidence>() {
            let r = report.get();
            let hit = r.winner.as_ref().map(|h| h.try_borrow(py)).transpose()?;
            (hit, None, Some(r.evidence), None)
        } else if let Ok(hit) = result.cast::<GraphAlignment>() {
            (Some(hit.try_borrow()?), None, None, None)
        } else {
            return Err(PyTypeError::new_err(
                "expected GraphAlignment, GraphAlignmentEvidence, GraphWalkResult or None",
            ));
        };
        let winner = hit.as_ref().map(|h| &h.0);
        let other = alt.as_ref().map(|h| &h.0);
        py.detach(|| {
            let mut table = workspace(&self.table)?;
            match walks {
                Some(w) => table.observe_parts(q, winner, other, w, evidence),
                None => table.observe(q, winner, evidence),
            }
            .map_err(error)
        })
    }

    /// Consume (original query, result) pairs one at a time, without realignment.
    fn observe_many(&self, pairs: &Bound<'_, PyAny>) -> PyResult<()> {
        let py = pairs.py();
        for (i, item) in iterable(pairs)?.enumerate() {
            let item = item?;
            let (query, result) = item
                .extract::<(Bound<'_, PyAny>, Bound<'_, PyAny>)>()
                .map_err(|_| {
                    PyTypeError::new_err(format!("item {i}: expected a (query, result) tuple"))
                })?;
            self.observe(&query, &result)
                .map_err(|e| indexed(py, e, i as u64, ""))?;
        }
        Ok(())
    }

    /// Align and count one original query directly, without a replay pass.
    fn align(&self, query: &Bound<'_, PyAny>) -> PyResult<()> {
        let q = sequence(query)?;
        query.py().detach(|| {
            let mut worker = workspace(&self.view.get().worker)?;
            workspace(&self.table)?.align(&mut worker, q).map_err(error)
        })
    }

    /// Align and count a bounded stream. Earlier updates survive an indexed error.
    #[pyo3(signature = (queries, *, bounds=None, batch_size=1024, batch_bytes=1048576))]
    fn align_many(
        &self,
        queries: &Bound<'_, PyAny>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<()> {
        let stream = self
            .view
            .get()
            .stream(queries, bounds, (batch_size, batch_bytes), ())?;
        let py = queries.py();
        stream.consume(py, |start, worker, input| {
            let result = py.detach(|| {
                let mut table = workspace(&self.table)?;
                Ok::<_, PyErr>(table.align_batch(worker, input))
            })?;
            result.map_err(|e| indexed(py, error(e.error), start + e.index, ""))
        })
    }

    /// Add a disjoint table with the very same target and policies.
    fn merge(&self, py: Python<'_>, other: &Self) -> PyResult<()> {
        if std::ptr::eq(self, other) {
            return Err(PyValueError::new_err("cannot merge a table with itself"));
        }
        py.detach(|| {
            // A concurrent merge in the opposite direction takes the same lock first.
            let (mut dst, src) = if std::ptr::from_ref(self) < std::ptr::from_ref(other) {
                (workspace(&self.table)?, workspace(&other.table)?)
            } else {
                let src = workspace(&other.table)?;
                (workspace(&self.table)?, src)
            };
            dst.merge(&src).map_err(error)
        })
    }

    /// Reset all counters, retaining the graph and table storage.
    fn clear(&self, py: Python<'_>) -> PyResult<()> {
        py.detach(|| {
            workspace(&self.table)?.clear();
            Ok(())
        })
    }
}
