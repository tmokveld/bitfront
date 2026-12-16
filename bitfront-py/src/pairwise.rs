use crate::{
    Alignment, Location,
    aligner::mode_or_ends,
    pair, sequence, sequences,
    stream::{Output, PairIter, Source},
    views,
};
use bitfront::{Error, batch::Scoring, local};
use pyo3::exceptions::{PyOverflowError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyList;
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

fn path(lengths: (usize, usize), hit: bitfront::Alignment) -> Alignment {
    Alignment::new(hit.score, 0..lengths.0, hit.target, hit.runs, lengths)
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
        Ok(hit.map(|h| path((q.len(), t.len()), h)))
    })
}

/// Score one query against independent targets in parallel, retaining order and misses.
#[pyfunction(signature = (query, targets, *, mode="global", max_distance=None))]
pub(super) fn distance_many(
    query: &Bound<'_, PyAny>,
    targets: &Bound<'_, PyAny>,
    mode: &str,
    max_distance: Option<usize>,
) -> PyResult<Vec<Option<usize>>> {
    let score = scoring(mode)?;
    let q = sequence(query)?;
    let records = sequences(targets)?;
    let texts = views(&records)?;
    let k = max_distance.unwrap_or(usize::MAX);
    query
        .py()
        .detach(|| {
            texts
                .par_iter()
                .map(|t| score(q, t, k))
                .collect::<Result<_, _>>()
        })
        .map_err(overflow)
}

/// Align one query against independent targets in parallel, retaining order and misses.
#[pyfunction(signature = (query, targets, *, mode="global", max_distance=None))]
pub(super) fn align_many<'py>(
    query: &Bound<'py, PyAny>,
    targets: &Bound<'_, PyAny>,
    mode: &str,
    max_distance: Option<usize>,
) -> PyResult<Bound<'py, PyList>> {
    let trace = traceback(mode)?;
    let q = sequence(query)?;
    let records = sequences(targets)?;
    let texts = views(&records)?;
    let k = max_distance.unwrap_or(usize::MAX);
    let py = query.py();
    let list = PyList::empty(py);
    // Amortize Rayon joins and GIL transitions over up to 1 MiB of result slots.
    // Runs move directly into the Python list; only the slots are recycled.
    const BLOCK: usize = (1 << 20) / size_of::<Result<Option<bitfront::Alignment>, Error>>();
    let mut hits = Vec::new();
    for block in texts.chunks(BLOCK) {
        py.detach(|| {
            block
                .par_iter()
                .map(|t| trace(q, t, k))
                .collect_into_vec(&mut hits)
        });
        for (hit, t) in hits.drain(..).zip(block) {
            list.append(hit.map_err(overflow)?.map(|h| path((q.len(), t.len()), h)))?;
        }
    }
    Ok(list)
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
        Ok(hit.map(|h| Alignment::new(h.score, h.query, h.target, h.runs, (q.len(), t.len()))))
    })
}

/// Stream minimum edit counts for pairs, or for queries against one reference.
#[pyfunction(
    signature = (pairs, *, mode="global", max_distance=None, reference=None, batch_size=Source::DEFAULT_BATCH_SIZE, batch_bytes=Source::DEFAULT_BATCH_BYTES),
    text_signature = r#"(pairs, *, mode="global", max_distance=None, reference=None, batch_size=1024, batch_bytes=1048576)"#
)]
pub(super) fn distance_iter(
    pairs: &Bound<'_, PyAny>,
    mode: &str,
    max_distance: Option<usize>,
    reference: Option<Bound<'_, PyAny>>,
    batch_size: isize,
    batch_bytes: isize,
) -> PyResult<PairIter> {
    let scoring = Scoring::Levenshtein {
        mode: mode_or_ends(Some(mode), None)?,
        max_distance,
    };
    PairIter::new(
        pairs,
        scoring,
        Output::Scores,
        reference,
        batch_size,
        batch_bytes,
    )
}

/// Stream optimal edit paths in input order, yielding None above max_distance.
#[pyfunction(
    signature = (pairs, *, mode="global", max_distance=None, reference=None, batch_size=Source::DEFAULT_BATCH_SIZE, batch_bytes=Source::DEFAULT_BATCH_BYTES),
    text_signature = r#"(pairs, *, mode="global", max_distance=None, reference=None, batch_size=1024, batch_bytes=1048576)"#
)]
pub(super) fn align_iter(
    pairs: &Bound<'_, PyAny>,
    mode: &str,
    max_distance: Option<usize>,
    reference: Option<Bound<'_, PyAny>>,
    batch_size: isize,
    batch_bytes: isize,
) -> PyResult<PairIter> {
    let scoring = Scoring::Levenshtein {
        mode: mode_or_ends(Some(mode), None)?,
        max_distance,
    };
    PairIter::new(
        pairs,
        scoring,
        Output::Paths,
        reference,
        batch_size,
        batch_bytes,
    )
}

/// Stream maximum local similarities without traceback, yielding None below min_score.
#[pyfunction(
    signature = (pairs, *, min_score=0, reference=None, batch_size=Source::DEFAULT_BATCH_SIZE, batch_bytes=Source::DEFAULT_BATCH_BYTES),
    text_signature = "(pairs, *, min_score=0, reference=None, batch_size=1024, batch_bytes=1048576)"
)]
pub(super) fn local_score_iter(
    pairs: &Bound<'_, PyAny>,
    min_score: usize,
    reference: Option<Bound<'_, PyAny>>,
    batch_size: isize,
    batch_bytes: isize,
) -> PyResult<PairIter> {
    PairIter::new(
        pairs,
        Scoring::Local { min_score },
        Output::Scores,
        reference,
        batch_size,
        batch_bytes,
    )
}

/// Stream local alignments for pairs, or for queries against one reference.
#[pyfunction(
    signature = (pairs, *, min_score=0, reference=None, batch_size=Source::DEFAULT_BATCH_SIZE, batch_bytes=Source::DEFAULT_BATCH_BYTES),
    text_signature = "(pairs, *, min_score=0, reference=None, batch_size=1024, batch_bytes=1048576)"
)]
pub(super) fn local_align_iter(
    pairs: &Bound<'_, PyAny>,
    min_score: usize,
    reference: Option<Bound<'_, PyAny>>,
    batch_size: isize,
    batch_bytes: isize,
) -> PyResult<PairIter> {
    PairIter::new(
        pairs,
        Scoring::Local { min_score },
        Output::Paths,
        reference,
        batch_size,
        batch_bytes,
    )
}
