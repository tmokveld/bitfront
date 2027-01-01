//! Explicit fixed-target view. Keep all optional rows and worker state out
//! of GraphAligner, GraphLocalAligner and the original result classes.
use super::{
    Dag, GraphAlignment, GraphScore, failure, strands,
    stream::{self, Delivery, EvidenceIter, Stream},
    support::GraphSupport,
};
use crate::{aligner::workspace, sequence, stream::indexed};
use bitfront::graph::{
    self, Selection, StrandError, StrandEvidence, StrandOutcome, StrandPlacement, StrandPolicy,
    StrandScore, WalkEvidence, WalkOutcome, WalkResult,
    batch::{self, Aligner, Request, Scoring, Strands},
};
use pyo3::{IntoPyObjectExt, prelude::*, types::PyList};
use std::sync::Mutex;

pub(super) fn policy(p: StrandPolicy) -> &'static str {
    match p {
        StrandPolicy::Forward => "forward",
        StrandPolicy::Reverse => "reverse",
        StrandPolicy::Both => "both",
    }
}

fn status(result: StrandOutcome) -> &'static str {
    match result {
        StrandOutcome::NotRequested => "not_requested",
        StrandOutcome::Miss => "miss",
        StrandOutcome::Score(_) => "hit",
    }
}

fn score(result: StrandOutcome) -> Option<usize> {
    match result {
        StrandOutcome::Score(n) => Some(n),
        _ => None,
    }
}

/// The original comparison, including unrequested strands and cutoff misses.
#[pyclass(module = "bitfront", frozen, eq)]
#[derive(PartialEq)]
pub(crate) struct GraphStrandEvidence(StrandEvidence);

#[pymethods]
impl GraphStrandEvidence {
    #[getter]
    fn policy(&self) -> &'static str {
        policy(self.0.policy())
    }
    #[getter]
    fn forward_status(&self) -> &'static str {
        status(self.0.forward())
    }
    #[getter]
    fn reverse_status(&self) -> &'static str {
        status(self.0.reverse())
    }
    #[getter]
    fn forward_score(&self) -> Option<usize> {
        score(self.0.forward())
    }
    #[getter]
    fn reverse_score(&self) -> Option<usize> {
        score(self.0.reverse())
    }
    /// None without two requested orientations and a winner.
    #[getter]
    fn tied(&self) -> Option<bool> {
        self.0.tied()
    }
    /// Extra cost or lost similarity. None unless both scores are exact.
    #[getter]
    fn margin(&self) -> Option<usize> {
        self.0.margin()
    }
}

/// Score-only selection. Both misses still have strand evidence.
#[pyclass(module = "bitfront", frozen)]
pub(crate) struct GraphScoreEvidence(Selection<StrandScore>);

#[pymethods]
impl GraphScoreEvidence {
    #[getter]
    fn winner(&self) -> Option<GraphScore> {
        self.0.winner().copied().map(GraphScore)
    }
    #[getter]
    fn strands(&self) -> GraphStrandEvidence {
        GraphStrandEvidence(self.0.evidence())
    }
}

fn path(py: Python<'_>, hit: Option<StrandPlacement>) -> PyResult<Option<Py<GraphAlignment>>> {
    hit.map(|p| Py::new(py, GraphAlignment(p))).transpose()
}

/// Only the winning path is retained.
#[pyclass(module = "bitfront", frozen)]
pub(crate) struct GraphAlignmentEvidence {
    #[pyo3(get)]
    pub(super) winner: Option<Py<GraphAlignment>>,
    pub(super) evidence: StrandEvidence,
}

impl GraphAlignmentEvidence {
    fn build(py: Python<'_>, result: Selection<StrandPlacement>) -> PyResult<Self> {
        let (winner, evidence) = result.into_parts();
        Ok(Self {
            winner: path(py, winner)?,
            evidence,
        })
    }
}

#[pymethods]
impl GraphAlignmentEvidence {
    #[getter]
    fn strands(&self) -> GraphStrandEvidence {
        GraphStrandEvidence(self.evidence)
    }
}

/// Compare the winner with the best placement on a different charged ID list.
/// A unique walk can still have multiple optimal edit scripts.
#[pyclass(module = "bitfront", frozen)]
pub(crate) struct GraphWalkResult {
    #[pyo3(get)]
    pub(super) winner: Option<Py<GraphAlignment>>,
    #[pyo3(get)]
    pub(super) alternative: Option<Py<GraphAlignment>>,
    pub(super) walks: WalkEvidence,
    pub(super) evidence: Option<StrandEvidence>,
}

impl GraphWalkResult {
    fn build(py: Python<'_>, result: WalkResult) -> PyResult<Self> {
        let (winner, alternative, walks, evidence) = result.into_parts();
        Ok(Self {
            winner: path(py, winner)?,
            alternative: path(py, alternative)?,
            walks,
            evidence,
        })
    }
}

#[pymethods]
impl GraphWalkResult {
    #[getter]
    fn policy(&self) -> &'static str {
        policy(self.walks.policy())
    }
    /// 'no_hit' without a primary, 'miss' under a bound, 'absent' if
    /// unbounded and no other walk exists, or 'hit' with a witness.
    #[getter]
    fn status(&self) -> &'static str {
        match self.walks.outcome() {
            WalkOutcome::NoHit => "no_hit",
            WalkOutcome::Miss => "miss",
            WalkOutcome::Absent => "absent",
            WalkOutcome::Hit(_) => "hit",
        }
    }
    #[getter]
    fn tied(&self) -> Option<bool> {
        self.walks.tied()
    }
    #[getter]
    fn margin(&self) -> Option<usize> {
        self.walks.margin()
    }
    /// The primary strand comparison, only with strand_evidence=True.
    #[getter]
    fn strands(&self) -> Option<GraphStrandEvidence> {
        self.evidence.map(GraphStrandEvidence)
    }
}

/// A reusable view of one fixed target and scoring policy. Create with
/// GraphAligner.evidence or GraphLocalAligner.evidence. No solve until use.
#[pyclass(module = "bitfront", frozen)]
pub(crate) struct GraphEvidence {
    pub(super) dag: Py<Dag>,
    pub(super) scoring: Scoring,
    pub(super) policy: StrandPolicy,
    pub(super) worker: Mutex<Aligner>,
}

impl GraphEvidence {
    pub(super) fn new(target: &Bound<'_, PyAny>, scoring: Scoring, strand: &str) -> PyResult<Self> {
        let policy = strands::policy(Some(strand))?.unwrap();
        let worker = Mutex::new(Aligner::new(scoring).map_err(failure)?);
        Ok(Self {
            dag: stream::snapshot(target)?,
            scoring,
            policy,
            worker,
        })
    }

    fn scalar<T: Send>(
        &self,
        query: &Bound<'_, PyAny>,
        f: impl FnOnce(Strands<'_>, &[u8], &graph::Dag) -> Result<T, StrandError> + Send,
    ) -> PyResult<T> {
        let q = sequence(query)?;
        query.py().detach(|| {
            let mut a = workspace(&self.worker)?;
            f(a.strands(self.policy), q, self.dag.get().0.dag()).map_err(strands::error)
        })
    }

    pub(super) fn stream<R>(
        &self,
        queries: &Bound<'_, PyAny>,
        bounds: Option<&Bound<'_, PyAny>>,
        limits: (isize, isize),
        rows: R,
    ) -> PyResult<Stream<R>> {
        Stream::new(
            queries,
            self.dag.bind(queries.py()).as_any(),
            self.scoring,
            bounds,
            limits,
            rows,
        )
    }
}

#[pymethods]
impl GraphEvidence {
    /// The original immutable Dag or a single snapshot of the supplied PoaGraph.
    #[getter]
    fn target(&self, py: Python<'_>) -> Py<Dag> {
        self.dag.clone_ref(py)
    }
    #[getter]
    fn strand(&self) -> &'static str {
        policy(self.policy)
    }
    #[getter]
    fn bound(&self) -> Option<usize> {
        self.scoring.bound
    }

    /// Compare the requested scores without traceback.
    fn score(&self, query: &Bound<'_, PyAny>) -> PyResult<GraphScoreEvidence> {
        self.scalar(query, |a, q, d| a.evidence().score(q, d))
            .map(GraphScoreEvidence)
    }

    /// Return strand evidence and the ordinary winning placement.
    fn align(&self, query: &Bound<'_, PyAny>) -> PyResult<GraphAlignmentEvidence> {
        let result = self.scalar(query, |a, q, d| a.evidence().align(q, d))?;
        GraphAlignmentEvidence::build(query.py(), result)
    }

    /// Also find the best different walk, including on the winning strand.
    /// Set strand_evidence=True to keep both primary orientation outcomes.
    #[pyo3(signature = (query, *, strand_evidence=false))]
    fn alternatives(
        &self,
        query: &Bound<'_, PyAny>,
        strand_evidence: bool,
    ) -> PyResult<GraphWalkResult> {
        let result = self.scalar(query, |a, q, d| {
            if strand_evidence {
                a.evidence().alternatives().align(q, d)
            } else {
                a.alternatives().align(q, d)
            }
        })?;
        GraphWalkResult::build(query.py(), result)
    }

    /// Stream scores in order, with optional per-item bounds on an unbounded view.
    #[pyo3(signature = (queries, *, bounds=None, batch_size=1024, batch_bytes=1048576))]
    fn score_iter(
        &self,
        queries: &Bound<'_, PyAny>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<EvidenceIter> {
        let rows = Reports::Scores(self.policy, Default::default());
        self.stream(queries, bounds, (batch_size, batch_bytes), rows)
            .map(EvidenceIter::from_stream)
    }

    /// Collect score_iter into a list.
    #[pyo3(signature = (queries, *, bounds=None, batch_size=1024, batch_bytes=1048576))]
    fn score_many(
        &self,
        queries: &Bound<'_, PyAny>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<Py<PyList>> {
        self.score_iter(queries, bounds, batch_size, batch_bytes)?
            .collect(queries.py())
    }

    /// Stream ordinary placements with strand evidence, including double misses.
    #[pyo3(signature = (queries, *, bounds=None, batch_size=1024, batch_bytes=1048576))]
    fn align_iter(
        &self,
        queries: &Bound<'_, PyAny>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<EvidenceIter> {
        let rows = Reports::Paths(self.policy, Default::default());
        self.stream(queries, bounds, (batch_size, batch_bytes), rows)
            .map(EvidenceIter::from_stream)
    }

    /// Collect align_iter into a list.
    #[pyo3(signature = (queries, *, bounds=None, batch_size=1024, batch_bytes=1048576))]
    fn align_many(
        &self,
        queries: &Bound<'_, PyAny>,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<Py<PyList>> {
        self.align_iter(queries, bounds, batch_size, batch_bytes)?
            .collect(queries.py())
    }

    /// Stream winners and competitors in order with a two-witness delivery window.
    #[pyo3(signature = (queries, *, strand_evidence=false, bounds=None, batch_size=1024, batch_bytes=1048576))]
    fn alternatives_iter(
        &self,
        queries: &Bound<'_, PyAny>,
        strand_evidence: bool,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<EvidenceIter> {
        let rows = Reports::Walks(self.policy, strand_evidence, Default::default());
        self.stream(queries, bounds, (batch_size, batch_bytes), rows)
            .map(EvidenceIter::from_stream)
    }

    /// Collect alternatives_iter into a list, retaining all witnesses.
    #[pyo3(signature = (queries, *, strand_evidence=false, bounds=None, batch_size=1024, batch_bytes=1048576))]
    fn alternatives_many(
        &self,
        queries: &Bound<'_, PyAny>,
        strand_evidence: bool,
        bounds: Option<&Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<Py<PyList>> {
        self.alternatives_iter(queries, strand_evidence, bounds, batch_size, batch_bytes)?
            .collect(queries.py())
    }

    /// Start a zeroed table for this target. Canonical counting requires no
    /// evidence. Only walk filters request a second search.
    #[pyo3(signature = (*, filter="canonical"))]
    fn support(slf: &Bound<'_, Self>, filter: &str) -> PyResult<GraphSupport> {
        GraphSupport::build(slf, filter)
    }
}

type Slots<T> = std::vec::IntoIter<Result<T, StrandError>>;
pub(super) enum Reports {
    Scores(StrandPolicy, Slots<Selection<StrandScore>>),
    Paths(StrandPolicy, Slots<Selection<StrandPlacement>>),
    Walks(StrandPolicy, bool, Slots<WalkResult>),
}

impl Delivery for Reports {
    fn limit(&self, py: Python<'_>, dag: &graph::Dag, n: usize) -> usize {
        if n < 2 {
            return n;
        }
        match self {
            Self::Scores(..) => n,
            Self::Paths(..) => n.min(py.detach(|| batch::placement_window(dag))),
            Self::Walks(..) => n.min(py.detach(|| batch::alternative_window(dag))),
        }
    }

    fn compute(
        &mut self,
        py: Python<'_>,
        worker: &mut Aligner,
        q: &[Request<&[u8]>],
        d: &graph::Dag,
    ) {
        py.detach(|| match self {
            Self::Scores(p, rows) => {
                *rows = worker.strands(*p).evidence().score_batch(q, d).into_iter()
            }
            Self::Paths(p, rows) => {
                *rows = worker.strands(*p).evidence().align_batch(q, d).into_iter()
            }
            Self::Walks(p, keep, rows) => {
                let a = worker.strands(*p);
                *rows = if *keep {
                    a.evidence().alternatives().align_batch(q, d)
                } else {
                    a.alternatives().align_batch(q, d)
                }
                .into_iter();
            }
        })
    }

    fn remaining(&self) -> usize {
        match self {
            Self::Scores(_, rows) => rows.len(),
            Self::Paths(_, rows) => rows.len(),
            Self::Walks(_, _, rows) => rows.len(),
        }
    }

    fn pop<'py>(&mut self, py: Python<'py>, index: u64) -> PyResult<Bound<'py, PyAny>> {
        let err = |e| indexed(py, strands::error(e), index, "");
        match self {
            Self::Scores(_, rows) => {
                GraphScoreEvidence(rows.next().unwrap().map_err(err)?).into_bound_py_any(py)
            }
            Self::Paths(_, rows) => {
                GraphAlignmentEvidence::build(py, rows.next().unwrap().map_err(err)?)?
                    .into_bound_py_any(py)
            }
            Self::Walks(_, _, rows) => {
                GraphWalkResult::build(py, rows.next().unwrap().map_err(err)?)?
                    .into_bound_py_any(py)
            }
        }
    }
}
