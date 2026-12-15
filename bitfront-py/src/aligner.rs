use crate::{Alignment, Location, pair, pairwise::invalid_mode};
use bitfront::{
    affine::{self, Gap, Mode},
    local,
};
use pyo3::exceptions::{PyOverflowError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use std::sync::{Mutex, MutexGuard};

type FreeEnds = (usize, usize, usize, usize);
type SecondGap = (usize, usize);

fn mode_or_ends(mode: Option<&str>, ends: Option<FreeEnds>) -> PyResult<Mode> {
    match (mode, ends) {
        (None, Some((query_prefix, query_suffix, target_prefix, target_suffix))) => {
            Ok(Mode::EndsFree {
                query_prefix,
                query_suffix,
                target_prefix,
                target_suffix,
            })
        }
        (Some(_), Some(_)) => Err(PyValueError::new_err(
            "pass either mode or free_ends, not both",
        )),
        (None | Some("global"), None) => Ok(Mode::Global),
        (Some("prefix"), None) => Ok(Mode::Prefix),
        (Some("suffix"), None) => Ok(Mode::Suffix),
        (Some("infix"), None) => Ok(Mode::Infix),
        _ => Err(invalid_mode()),
    }
}

fn affine_error(error: affine::Error) -> PyErr {
    match error {
        affine::Error::InvalidPenalties | affine::Error::InvalidFreeEnds => {
            PyValueError::new_err(error.to_string())
        }
        affine::Error::InputTooLong | affine::Error::ScoreOverflow => {
            PyOverflowError::new_err(error.to_string())
        }
    }
}

fn local_error(error: local::AffineError) -> PyErr {
    match error {
        local::AffineError::InvalidScoring => PyValueError::new_err(error.to_string()),
        local::AffineError::InputTooLong | local::AffineError::ScoreOverflow => {
            PyOverflowError::new_err(error.to_string())
        }
    }
}

// Acquire and release only inside pair's detached closure. Calls sharing an
// aligner can wait for its scratch space without holding up Python threads.
fn workspace<T>(mutex: &Mutex<T>) -> PyResult<MutexGuard<'_, T>> {
    mutex
        .lock()
        .map_err(|_| PyRuntimeError::new_err("alignment workspace poisoned"))
}

/// Minimize affine edit cost. A length-n gap costs gap_open + n * gap_extend.
/// With second_gap=(open, extend) each whole gap uses the cheaper of the two costs.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct AffineAligner(Mutex<affine::Aligner>);

#[pymethods]
impl AffineAligner {
    #[new]
    #[pyo3(signature = (mismatch, gap_open, gap_extend, *, second_gap=None))]
    fn new(
        mismatch: usize,
        gap_open: usize,
        gap_extend: usize,
        second_gap: Option<SecondGap>,
    ) -> PyResult<Self> {
        let inner = match second_gap {
            None => affine::Aligner::new(mismatch, gap_open, gap_extend),
            Some((open, extend)) => affine::Aligner::two_piece(
                mismatch,
                Gap {
                    open: gap_open,
                    extend: gap_extend,
                },
                Gap { open, extend },
            ),
        }
        .map_err(affine_error)?;
        Ok(Self(Mutex::new(inner)))
    }

    /// Minimum cost without traceback. Free ends are (query prefix, query suffix, target prefix, target suffix).
    #[pyo3(signature = (query, target, *, mode=None, max_score=None, free_ends=None))]
    fn score(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
    ) -> PyResult<Option<usize>> {
        let mode = mode_or_ends(mode, free_ends)?;
        pair(query, target, |q, t| {
            let mut a = workspace(&self.0)?;
            match max_score {
                Some(k) => a.score_at_most(q, t, mode, k),
                None => a.score(q, t, mode).map(Some),
            }
            .map_err(affine_error)
        })
    }

    /// Find an optimal pair of ranges without reconstructing the path.
    #[pyo3(signature = (query, target, *, mode=None, max_score=None, free_ends=None))]
    fn locate(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
    ) -> PyResult<Option<Location>> {
        let mode = mode_or_ends(mode, free_ends)?;
        pair(query, target, |q, t| {
            let mut a = workspace(&self.0)?;
            let hit = match max_score {
                Some(k) => a.locate_at_most(q, t, mode, k),
                None => a.locate(q, t, mode).map(Some),
            }
            .map_err(affine_error)?;
            Ok(hit.map(|h| Location::new(h.score, h.query, h.target)))
        })
    }

    /// Return one optimal path, or None above max_score.
    #[pyo3(signature = (query, target, *, mode=None, max_score=None, free_ends=None))]
    fn align(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
    ) -> PyResult<Option<Alignment>> {
        let mode = mode_or_ends(mode, free_ends)?;
        pair(query, target, |q, t| {
            let mut a = workspace(&self.0)?;
            let hit = match max_score {
                Some(k) => a.align_at_most(q, t, mode, k),
                None => a.align(q, t, mode).map(Some),
            }
            .map_err(affine_error)?;
            Ok(hit.map(|h| Alignment::new(h.score, h.query, h.target, h.runs)))
        })
    }
}

/// Maximize local similarity with a match reward and one or two affine gap costs.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct LocalAligner(Mutex<local::Aligner>);

#[pymethods]
impl LocalAligner {
    #[new]
    #[pyo3(signature = (reward=2, mismatch=1, gap_open=0, gap_extend=2, *, second_gap=None))]
    fn new(
        reward: usize,
        mismatch: usize,
        gap_open: usize,
        gap_extend: usize,
        second_gap: Option<SecondGap>,
    ) -> PyResult<Self> {
        let inner = match second_gap {
            None => local::Aligner::new(reward, mismatch, gap_open, gap_extend),
            Some((open, extend)) => local::Aligner::two_piece(
                reward,
                mismatch,
                Gap {
                    open: gap_open,
                    extend: gap_extend,
                },
                Gap { open, extend },
            ),
        }
        .map_err(local_error)?;
        Ok(Self(Mutex::new(inner)))
    }

    /// Maximum local similarity, or None below min_score.
    #[pyo3(signature = (query, target, *, min_score=0))]
    fn score(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        min_score: usize,
    ) -> PyResult<Option<usize>> {
        pair(query, target, |q, t| {
            workspace(&self.0)?
                .score_at_least(q, t, min_score)
                .map_err(local_error)
        })
    }

    /// Find the optimal substrings without reconstructing a path.
    #[pyo3(signature = (query, target, *, min_score=0))]
    fn locate(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        min_score: usize,
    ) -> PyResult<Option<Location>> {
        pair(query, target, |q, t| {
            let hit = workspace(&self.0)?
                .locate_at_least(q, t, min_score)
                .map_err(local_error)?;
            Ok(hit.map(|h| Location::new(h.score, h.query, h.target)))
        })
    }

    /// Align two substrings, returning None below min_score.
    #[pyo3(signature = (query, target, *, min_score=0))]
    fn align(
        &self,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
        min_score: usize,
    ) -> PyResult<Option<Alignment>> {
        pair(query, target, |q, t| {
            let hit = workspace(&self.0)?
                .align_at_least(q, t, min_score)
                .map_err(local_error)?;
            Ok(hit.map(|h| Alignment::new(h.score, h.query, h.target, h.runs)))
        })
    }
}
