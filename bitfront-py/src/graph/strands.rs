//! Opt-in graph query orientation. Keep ordinary integer scores and
//! progressive alignment on the existing workers.

use super::{GraphAlignment, failure, on_graph, overlap_error};
use bitfront::graph::{
    Dag, Strand, StrandError, StrandPolicy, StrandScore,
    batch::{Aligner, Mode, Request, Scoring, Strands},
};
use pyo3::{exceptions::PyValueError, prelude::*};
use std::sync::Mutex;

pub(super) fn policy(name: Option<&str>) -> PyResult<Option<StrandPolicy>> {
    Ok(match name {
        None => None,
        Some("forward") => Some(StrandPolicy::Forward),
        Some("reverse") => Some(StrandPolicy::Reverse),
        Some("both") => Some(StrandPolicy::Both),
        _ => {
            return Err(PyValueError::new_err(
                "strand must be 'forward', 'reverse' or 'both'",
            ));
        }
    })
}

pub(super) fn error(e: StrandError) -> PyErr {
    match e {
        StrandError::InvalidDna { .. } => PyValueError::new_err(e.to_string()),
        StrandError::Alignment(e) => overlap_error(e),
    }
}

pub(super) fn sign(strand: Strand) -> &'static str {
    match strand {
        Strand::Forward => "+",
        Strand::Reverse => "-",
    }
}

/// Winning graph cost or local similarity and query strand, without traceback.
#[pyclass(module = "bitfront", frozen, eq)]
#[derive(PartialEq)]
pub(crate) struct GraphScore(pub(super) StrandScore);

#[pymethods]
impl GraphScore {
    #[getter]
    fn score(&self) -> usize {
        self.0.score
    }

    /// '+' for the input query, '-' for its reverse complement.
    #[getter]
    fn strand(&self) -> &'static str {
        sign(self.0.strand)
    }
}

#[derive(IntoPyObject)]
pub(super) enum Score {
    #[pyo3(transparent)]
    Value(usize),
    #[pyo3(transparent)]
    Selected(GraphScore),
}

// Each Python object has fixed prices. Lazily reuse one scalar worker
// while the objective stays the same, even when the threshold changes.
// No Python references or graph data enter the cache.
#[derive(Default)]
pub(super) struct Scalar(Mutex<Option<(Mode, Aligner)>>);

impl Scalar {
    fn run<T: Send>(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        scoring: Scoring,
        policy: StrandPolicy,
        op: impl FnOnce(Strands<'_>, Request<&[u8]>, &Dag) -> Result<Option<T>, StrandError> + Send,
    ) -> PyResult<Option<T>> {
        on_graph(&self.0, query, target, |cache, q, dag| {
            if cache.as_ref().is_none_or(|(mode, _)| *mode != scoring.mode) {
                *cache = Some((scoring.mode, Aligner::new(scoring).map_err(failure)?));
            }
            let (_, worker) = cache.as_mut().unwrap();
            op(worker.strands(policy), Request::new(q, scoring.bound), dag).map_err(error)
        })
    }

    pub(super) fn score(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        scoring: Scoring,
        policy: StrandPolicy,
    ) -> PyResult<Option<Score>> {
        let hit = self.run(query, target, scoring, policy, |mut w, q, dag| {
            w.score(q, dag)
        })?;
        Ok(hit.map(GraphScore).map(Score::Selected))
    }

    pub(super) fn align(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        scoring: Scoring,
        policy: StrandPolicy,
    ) -> PyResult<Option<GraphAlignment>> {
        let hit = self.run(query, target, scoring, policy, |mut w, q, dag| {
            w.align(q, dag)
        })?;
        Ok(hit.map(GraphAlignment))
    }
}
