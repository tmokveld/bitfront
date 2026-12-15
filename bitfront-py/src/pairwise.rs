use crate::{Alignment, Location, pair, sequence, sequences, views};
use bitfront::{Error, local};
use pyo3::exceptions::{PyOverflowError, PyValueError};
use pyo3::prelude::*;
use rayon::prelude::*;

fn overflow(error: Error) -> PyErr {
    PyOverflowError::new_err(error.to_string())
}

pub(super) fn invalid_mode() -> PyErr {
    PyValueError::new_err("mode must be 'global', 'prefix', 'suffix' or 'infix'")
}

// Select once per batch. An unlimited edit budget is safe because the
// Levenshtein distance never exceeds the length of the longer input.
type Bounded<T> = fn(&[u8], &[u8], usize) -> Result<Option<T>, Error>;

fn scoring(mode: &str) -> PyResult<Bounded<usize>> {
    Ok(match mode {
        "global" => bitfront::distance_at_most,
        "prefix" => bitfront::prefix_distance_at_most,
        "suffix" => bitfront::suffix_distance_at_most,
        "infix" => bitfront::infix_distance_at_most,
        _ => return Err(invalid_mode()),
    })
}

fn traceback(mode: &str) -> PyResult<Bounded<bitfront::Alignment>> {
    Ok(match mode {
        "global" => bitfront::align_at_most,
        "prefix" => bitfront::prefix_align_at_most,
        "suffix" => bitfront::suffix_align_at_most,
        "infix" => bitfront::infix_align_at_most,
        _ => return Err(invalid_mode()),
    })
}

fn path(query_len: usize, hit: bitfront::Alignment) -> Alignment {
    Alignment::new(hit.score, 0..query_len, hit.target, hit.runs)
}

/// Minimum edit count, or None if it exceeds max_distance.
#[pyfunction(signature = (query, target, *, mode="global", max_distance=None))]
pub(super) fn distance(
    query: &Bound<'_, PyAny>,
    target: &Bound<'_, PyAny>,
    mode: &str,
    max_distance: Option<usize>,
) -> PyResult<Option<usize>> {
    let score = scoring(mode)?;
    pair(query, target, |q, t| {
        score(q, t, max_distance.unwrap_or(usize::MAX)).map_err(overflow)
    })
}

/// Find an optimal placement of the full query without constructing an edit path.
#[pyfunction(signature = (query, target, *, mode="global", max_distance=None))]
pub(super) fn locate(
    query: &Bound<'_, PyAny>,
    target: &Bound<'_, PyAny>,
    mode: &str,
    max_distance: Option<usize>,
) -> PyResult<Option<Location>> {
    let k = max_distance.unwrap_or(usize::MAX);
    pair(query, target, |q, t| {
        let hit = match mode {
            "global" => bitfront::distance_at_most(q, t, k).map(|d| {
                d.map(|score| bitfront::Location {
                    score,
                    target: 0..t.len(),
                })
            }),
            "prefix" => bitfront::prefix_locate_at_most(q, t, k),
            "suffix" => bitfront::suffix_locate_at_most(q, t, k),
            "infix" => bitfront::infix_locate_at_most(q, t, k),
            _ => return Err(invalid_mode()),
        }
        .map_err(overflow)?;
        Ok(hit.map(|h| Location::new(h.score, 0..q.len(), h.target)))
    })
}

/// Return one minimum-edit path in global, prefix, suffix or infix mode.
#[pyfunction(signature = (query, target, *, mode="global", max_distance=None))]
pub(super) fn align(
    query: &Bound<'_, PyAny>,
    target: &Bound<'_, PyAny>,
    mode: &str,
    max_distance: Option<usize>,
) -> PyResult<Option<Alignment>> {
    let trace = traceback(mode)?;
    pair(query, target, |q, t| {
        let hit = trace(q, t, max_distance.unwrap_or(usize::MAX)).map_err(overflow)?;
        Ok(hit.map(|h| path(q.len(), h)))
    })
}

fn batch<T, U: Send>(
    query: &Bound<'_, PyAny>,
    targets: &Bound<'_, PyAny>,
    limit: Option<usize>,
    compute: Bounded<T>,
    convert: impl Fn(usize, T) -> U + Send + Sync,
) -> PyResult<Vec<Option<U>>> {
    let q = sequence(query)?;
    let records = sequences(targets)?;
    let texts = views(&records)?;
    let k = limit.unwrap_or(usize::MAX);
    query
        .py()
        .detach(|| {
            texts
                .par_iter()
                .map(|t| compute(q, t, k).map(|hit| hit.map(|h| convert(q.len(), h))))
                .collect::<Result<_, _>>()
        })
        .map_err(overflow)
}

/// Score one query against independent targets in parallel, retaining order and misses.
#[pyfunction(signature = (query, targets, *, mode="global", max_distance=None))]
pub(super) fn distance_many(
    query: &Bound<'_, PyAny>,
    targets: &Bound<'_, PyAny>,
    mode: &str,
    max_distance: Option<usize>,
) -> PyResult<Vec<Option<usize>>> {
    batch(query, targets, max_distance, scoring(mode)?, |_, d| d)
}

/// Align one query against independent targets in parallel, retaining order and misses.
#[pyfunction(signature = (query, targets, *, mode="global", max_distance=None))]
pub(super) fn align_many(
    query: &Bound<'_, PyAny>,
    targets: &Bound<'_, PyAny>,
    mode: &str,
    max_distance: Option<usize>,
) -> PyResult<Vec<Option<Alignment>>> {
    batch(query, targets, max_distance, traceback(mode)?, path)
}

/// Maximum local similarity (+2 match, -1 mismatch, -2 per gap byte).
#[pyfunction(signature = (query, target, *, min_score=0))]
pub(super) fn local_score(
    query: &Bound<'_, PyAny>,
    target: &Bound<'_, PyAny>,
    min_score: usize,
) -> PyResult<Option<usize>> {
    pair(query, target, |q, t| {
        local::score_at_least(q, t, min_score).map_err(overflow)
    })
}

/// Locate the most similar substrings without traceback.
#[pyfunction(signature = (query, target, *, min_score=0))]
pub(super) fn local_locate(
    query: &Bound<'_, PyAny>,
    target: &Bound<'_, PyAny>,
    min_score: usize,
) -> PyResult<Option<Location>> {
    pair(query, target, |q, t| {
        let hit = local::locate_at_least(q, t, min_score).map_err(overflow)?;
        Ok(hit.map(|h| Location::new(h.score, h.query, h.target)))
    })
}

/// Align two substrings, returning None below the inclusive minimum similarity.
#[pyfunction(signature = (query, target, *, min_score=0))]
pub(super) fn local_align(
    query: &Bound<'_, PyAny>,
    target: &Bound<'_, PyAny>,
    min_score: usize,
) -> PyResult<Option<Alignment>> {
    pair(query, target, |q, t| {
        let hit = local::align_at_least(q, t, min_score).map_err(overflow)?;
        Ok(hit.map(|h| Alignment::new(h.score, h.query, h.target, h.runs)))
    })
}
