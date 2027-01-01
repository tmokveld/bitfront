//! Python owns borrowed inputs for each call. Detached computations and
//! Rayon workers use immutable byte slices and Rust data. Shared graph
//! updates and aligner workspaces lock only while detached.
#![forbid(unsafe_code)]

mod aligner;
mod graph;
mod pairwise;
mod poa;
mod search;
mod stream;

use bitfront::{Cigar, CigarFormat, Op, Run};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyBytes, PyIterator, PyString};
use std::ops::Range;

fn ascii(text: &str) -> PyResult<&[u8]> {
    if !text.is_ascii() {
        return Err(PyValueError::new_err(
            "expected ASCII str; use bytes for non-ASCII input",
        ));
    }
    Ok(text.as_bytes())
}

fn sequence<'a>(obj: &'a Bound<'_, PyAny>) -> PyResult<&'a [u8]> {
    if let Ok(bytes) = obj.cast::<PyBytes>() {
        return Ok(bytes.as_bytes());
    }
    let text = obj
        .cast::<PyString>()
        .map_err(|_| PyTypeError::new_err("expected bytes or an ASCII str"))?;
    ascii(text.to_str()?)
}

fn is_sequence(obj: &Bound<'_, PyAny>) -> bool {
    obj.is_instance_of::<PyString>() || obj.is_instance_of::<PyBytes>()
}

fn iterable<'py>(obj: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyIterator>> {
    if is_sequence(obj) {
        return Err(PyTypeError::new_err(
            "expected an iterable of sequences, not one sequence",
        ));
    }
    obj.try_iter()
}

// Collect strong references before borrowing the data, including for generators
// that drop each record as soon as the iterator advances.
fn sequences<'py>(obj: &Bound<'py, PyAny>) -> PyResult<Vec<Bound<'py, PyAny>>> {
    iterable(obj)?.collect()
}

fn views<'a>(items: &'a [Bound<'_, PyAny>]) -> PyResult<Vec<&'a [u8]>> {
    items.iter().map(sequence).collect()
}

fn pair<T: Send>(
    query: &Bound<'_, PyAny>,
    target: &Bound<'_, PyAny>,
    compute: impl FnOnce(&[u8], &[u8]) -> PyResult<T> + Send,
) -> PyResult<T> {
    let py = query.py();
    let (q, t) = (sequence(query)?, sequence(target)?);
    py.detach(|| compute(q, t))
}

type Span = (usize, usize);

/// One optimal placement without a traceback. Ranges are zero-based and end-exclusive.
#[pyclass(module = "bitfront", frozen, get_all)]
struct Location {
    score: usize,
    query: Span,
    target: Span,
}

impl Location {
    fn new(score: usize, q: Range<usize>, t: Range<usize>) -> Self {
        Self {
            score,
            query: (q.start, q.end),
            target: (t.start, t.end),
        }
    }
}

/// Counts on one path, with identity and full-input coverage as fractions.
#[pyclass(module = "bitfront", frozen, get_all)]
struct AlignmentStats {
    matches: usize,
    mismatches: usize,
    insertions: usize,
    deletions: usize,
    edits: usize,
    aligned_columns: usize,
    gap_opens: usize,
    insertion_runs: usize,
    deletion_runs: usize,
    identity: Option<f64>,
    query_coverage: Option<f64>,
    target_coverage: Option<f64>,
}

impl From<bitfront::AlignmentStats> for AlignmentStats {
    fn from(s: bitfront::AlignmentStats) -> Self {
        Self {
            matches: s.matches,
            mismatches: s.mismatches,
            insertions: s.insertions,
            deletions: s.deletions,
            edits: s.edits,
            aligned_columns: s.aligned_columns,
            gap_opens: s.gap_opens,
            insertion_runs: s.insertion_runs,
            deletion_runs: s.deletion_runs,
            identity: s.identity,
            query_coverage: s.query_coverage,
            target_coverage: s.target_coverage,
        }
    }
}

/// One optimal alignment. Query and target are half-open ranges in the original inputs.
#[pyclass(module = "bitfront", frozen)]
struct Alignment {
    #[pyo3(get)]
    score: usize,
    #[pyo3(get)]
    query: Span,
    #[pyo3(get)]
    target: Span,
    runs: Vec<Run>,
    lengths: (usize, usize),
    stats: PyOnceLock<Py<AlignmentStats>>,
}

impl Alignment {
    fn new(
        score: usize,
        q: Range<usize>,
        t: Range<usize>,
        runs: Vec<Run>,
        lengths: (usize, usize),
    ) -> Self {
        Self {
            score,
            query: (q.start, q.end),
            target: (t.start, t.end),
            runs,
            lengths,
            stats: PyOnceLock::new(),
        }
    }
}

#[pymethods]
impl Alignment {
    /// Extended CIGAR: = match, X mismatch, I query-only, D target-only.
    #[getter]
    fn cigar(&self) -> String {
        Cigar::from_runs(&self.runs, CigarFormat::Extended).to_string()
    }

    /// Number of mismatches and gap bytes on this path, independent of scoring.
    #[getter]
    fn edits(&self, py: Python<'_>) -> usize {
        if let Some(stats) = self.stats.get(py) {
            return stats.get().edits;
        }
        self.runs
            .iter()
            .filter(|run| run.op != Op::Match)
            .map(|run| run.len)
            .sum()
    }

    /// Path counts, identity and coverage. A zero denominator gives None.
    #[getter]
    fn stats(&self, py: Python<'_>) -> PyResult<Py<AlignmentStats>> {
        let stats = self.stats.get_or_try_init(py, || {
            let (q, t) = self.lengths;
            let counts = py.detach(|| bitfront::AlignmentStats::from_runs(&self.runs, q, t));
            Py::new(py, AlignmentStats::from(counts))
        })?;
        Ok(stats.clone_ref(py))
    }
}

/// Whether this processor and operating system can run the wheel's AVX2 build.
#[pyfunction]
fn _runs_v3() -> bool {
    #[cfg(target_arch = "x86_64")]
    return is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma")
        && is_x86_feature_detected!("bmi1") && is_x86_feature_detected!("bmi2")
        && is_x86_feature_detected!("lzcnt") && is_x86_feature_detected!("movbe")
        && is_x86_feature_detected!("f16c");
    #[cfg(not(target_arch = "x86_64"))]
    false
}

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    // Unlike `add`, `setattr` keeps these private names out of `__all__`.
    m.setattr("_AVX2", cfg!(target_feature = "avx2"))?;
    m.setattr("_runs_v3", wrap_pyfunction!(_runs_v3, m)?)?;
    m.add_class::<Location>()?;
    m.add_class::<Alignment>()?;
    m.add_class::<AlignmentStats>()?;
    m.add_class::<aligner::AffineAligner>()?;
    m.add_class::<aligner::LocalAligner>()?;
    m.add(
        "GraphFormatError",
        m.py().get_type::<graph::io::GraphFormatError>(),
    )?;
    m.add_class::<graph::Dag>()?;
    m.add_class::<graph::DagBuilder>()?;
    m.add_class::<graph::DagSegment>()?;
    m.add_class::<graph::GraphAligner>()?;
    m.add_class::<graph::GraphAlignment>()?;
    m.add_class::<graph::GraphScore>()?;
    m.add_class::<graph::evidence::GraphEvidence>()?;
    m.add_class::<graph::evidence::GraphStrandEvidence>()?;
    m.add_class::<graph::evidence::GraphScoreEvidence>()?;
    m.add_class::<graph::evidence::GraphAlignmentEvidence>()?;
    m.add_class::<graph::evidence::GraphWalkResult>()?;
    m.add_class::<graph::support::GraphSupport>()?;
    m.add_class::<graph::support::GraphSupportTotals>()?;
    m.add_class::<graph::GraphLocalAligner>()?;
    m.add_class::<poa::Consensus>()?;
    m.add_class::<poa::ConsensusEvidence>()?;
    m.add_class::<poa::PoaAddition>()?;
    m.add_class::<poa::PoaGraph>()?;
    m.add_function(wrap_pyfunction!(poa::estimate_template, m)?)?;
    m.add_class::<poa::PoaNode>()?;
    m.add_class::<search::Searcher>()?;
    m.add_class::<search::Hit>()?;
    m.add_function(wrap_pyfunction!(pairwise::distance, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::locate, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::align, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::distance_many, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::align_many, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::distance_iter, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::align_iter, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::local_score, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::local_locate, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::local_align, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::local_score_iter, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::local_align_iter, m)?)?;
    Ok(())
}
