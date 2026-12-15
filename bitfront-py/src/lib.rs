//! Python owns the inputs for the duration of a call. Only immutable slices,
//! not Python handles, cross into detached computations and Rayon workers.
#![forbid(unsafe_code)]

mod aligner;
mod pairwise;
mod search;

use bitfront::{Cigar, CigarFormat, Op, Run};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyString};
use std::ops::Range;

fn sequence<'a>(obj: &'a Bound<'_, PyAny>) -> PyResult<&'a [u8]> {
    if let Ok(bytes) = obj.cast::<PyBytes>() {
        return Ok(bytes.as_bytes());
    }
    let text = obj
        .cast::<PyString>()
        .map_err(|_| PyTypeError::new_err("expected bytes or an ASCII str"))?
        .to_str()?;
    if !text.is_ascii() {
        return Err(PyValueError::new_err(
            "expected ASCII str; use bytes for non-ASCII input",
        ));
    }
    Ok(text.as_bytes())
}

// Collect strong references before borrowing the data, including for generators
// that drop each record as soon as the iterator advances.
fn sequences<'py>(obj: &Bound<'py, PyAny>) -> PyResult<Vec<Bound<'py, PyAny>>> {
    if obj.is_instance_of::<PyString>() || obj.is_instance_of::<PyBytes>() {
        return Err(PyTypeError::new_err(
            "expected an iterable of sequences, not one sequence",
        ));
    }
    obj.try_iter()?.collect()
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
}

impl Alignment {
    fn new(score: usize, q: Range<usize>, t: Range<usize>, runs: Vec<Run>) -> Self {
        Self {
            score,
            query: (q.start, q.end),
            target: (t.start, t.end),
            runs,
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
    fn edits(&self) -> usize {
        self.runs
            .iter()
            .filter(|run| run.op != Op::Match)
            .map(|run| run.len)
            .sum()
    }
}

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_class::<Location>()?;
    m.add_class::<Alignment>()?;
    m.add_class::<aligner::AffineAligner>()?;
    m.add_class::<aligner::LocalAligner>()?;
    m.add_class::<search::Searcher>()?;
    m.add_class::<search::Hit>()?;
    m.add_function(wrap_pyfunction!(pairwise::distance, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::locate, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::align, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::distance_many, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::align_many, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::local_score, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::local_locate, m)?)?;
    m.add_function(wrap_pyfunction!(pairwise::local_align, m)?)?;
    Ok(())
}
