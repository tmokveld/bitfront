use crate::{
    Alignment, Location, pair,
    pairwise::invalid_mode,
    stream::{Output, PairIter, Source},
};
use bitfront::{
    affine::{self, Gap, Mode},
    batch::Scoring,
    local,
};
use pyo3::exceptions::{PyOverflowError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use std::sync::{Mutex, MutexGuard};

type FreeEnds = (usize, usize, usize, usize);
type SecondGap = (usize, usize);

pub(super) fn mode_or_ends(mode: Option<&str>, ends: Option<FreeEnds>) -> PyResult<Mode> {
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

pub(super) fn affine_error(error: affine::Error) -> PyErr {
    match error {
        affine::Error::InvalidPenalties | affine::Error::InvalidFreeEnds => {
            PyValueError::new_err(error.to_string())
        }
        affine::Error::InputTooLong | affine::Error::ScoreOverflow => {
            PyOverflowError::new_err(error.to_string())
        }
    }
}

pub(super) fn local_error(error: local::AffineError) -> PyErr {
    match error {
        local::AffineError::InvalidScoring => PyValueError::new_err(error.to_string()),
        local::AffineError::InputTooLong | local::AffineError::ScoreOverflow => {
            PyOverflowError::new_err(error.to_string())
        }
    }
}

// Acquire and release only inside a detached closure. Calls sharing an
// aligner can wait for its scratch space without holding up Python threads.
pub(super) fn workspace<T>(mutex: &Mutex<T>) -> PyResult<MutexGuard<'_, T>> {
    mutex
        .lock()
        .map_err(|_| PyRuntimeError::new_err("alignment workspace poisoned"))
}

// Keep the original, unnormalized penalties for independent stream engines.
struct Penalties {
    mismatch: usize,
    gap: Gap,
    second_gap: Option<Gap>,
}

impl Penalties {
    fn new(mismatch: usize, open: usize, extend: usize, second: Option<SecondGap>) -> Self {
        Self {
            mismatch,
            gap: Gap { open, extend },
            second_gap: second.map(|(open, extend)| Gap { open, extend }),
        }
    }
}

/// Minimize affine edit cost. A length-n gap costs gap_open + n * gap_extend.
/// With second_gap=(open, extend) each whole gap uses the cheaper of the two costs.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct AffineAligner {
    workspace: Mutex<affine::Aligner>,
    penalties: Penalties,
}

impl AffineAligner {
    fn scoring(&self, mode: Mode, max_score: Option<usize>) -> Scoring {
        Scoring::Affine {
            mode,
            mismatch: self.penalties.mismatch,
            gap: self.penalties.gap,
            second_gap: self.penalties.second_gap,
            max_score,
        }
    }
}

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
        let penalties = Penalties::new(mismatch, gap_open, gap_extend, second_gap);
        let inner = match penalties.second_gap {
            None => affine::Aligner::new(mismatch, gap_open, gap_extend),
            Some(second) => affine::Aligner::two_piece(mismatch, penalties.gap, second),
        }
        .map_err(affine_error)?;
        Ok(Self {
            workspace: Mutex::new(inner),
            penalties,
        })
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
            let mut a = workspace(&self.workspace)?;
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
            let mut a = workspace(&self.workspace)?;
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
            let mut a = workspace(&self.workspace)?;
            let hit = match max_score {
                Some(k) => a.align_at_most(q, t, mode, k),
                None => a.align(q, t, mode).map(Some),
            }
            .map_err(affine_error)?;
            Ok(hit.map(|h| Alignment::new(h.score, h.query, h.target, h.runs, (q.len(), t.len()))))
        })
    }

    /// Stream minimum costs, yielding None above max_score. Pass either mode or free_ends.
    #[allow(clippy::too_many_arguments)]
    #[pyo3(
        signature = (pairs, *, mode=None, max_score=None, free_ends=None, reference=None, batch_size=Source::DEFAULT_BATCH_SIZE, batch_bytes=Source::DEFAULT_BATCH_BYTES),
        text_signature = "($self, pairs, *, mode=None, max_score=None, free_ends=None, reference=None, batch_size=1024, batch_bytes=1048576)"
    )]
    fn score_iter(
        &self,
        pairs: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
        reference: Option<Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<PairIter> {
        let scoring = self.scoring(mode_or_ends(mode, free_ends)?, max_score);
        PairIter::new(
            pairs,
            scoring,
            Output::Scores,
            reference,
            batch_size,
            batch_bytes,
        )
    }

    /// Stream affine alignments for pairs, or for queries against one reference.
    #[allow(clippy::too_many_arguments)]
    #[pyo3(
        signature = (pairs, *, mode=None, max_score=None, free_ends=None, reference=None, batch_size=Source::DEFAULT_BATCH_SIZE, batch_bytes=Source::DEFAULT_BATCH_BYTES),
        text_signature = "($self, pairs, *, mode=None, max_score=None, free_ends=None, reference=None, batch_size=1024, batch_bytes=1048576)"
    )]
    fn align_iter(
        &self,
        pairs: &Bound<'_, PyAny>,
        mode: Option<&str>,
        max_score: Option<usize>,
        free_ends: Option<FreeEnds>,
        reference: Option<Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<PairIter> {
        let scoring = self.scoring(mode_or_ends(mode, free_ends)?, max_score);
        PairIter::new(
            pairs,
            scoring,
            Output::Paths,
            reference,
            batch_size,
            batch_bytes,
        )
    }
}

/// Maximize local similarity with a match reward and one or two affine gap costs.
#[pyclass(module = "bitfront", frozen)]
pub(super) struct LocalAligner {
    workspace: Mutex<local::Aligner>,
    reward: usize,
    penalties: Penalties,
}

impl LocalAligner {
    fn scoring(&self, min_score: usize) -> Scoring {
        Scoring::LocalAffine {
            reward: self.reward,
            mismatch: self.penalties.mismatch,
            gap: self.penalties.gap,
            second_gap: self.penalties.second_gap,
            min_score,
        }
    }
}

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
        let penalties = Penalties::new(mismatch, gap_open, gap_extend, second_gap);
        let inner = match penalties.second_gap {
            None => local::Aligner::new(reward, mismatch, gap_open, gap_extend),
            Some(second) => local::Aligner::two_piece(reward, mismatch, penalties.gap, second),
        }
        .map_err(local_error)?;
        Ok(Self {
            workspace: Mutex::new(inner),
            reward,
            penalties,
        })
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
            workspace(&self.workspace)?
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
            let hit = workspace(&self.workspace)?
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
            let hit = workspace(&self.workspace)?
                .align_at_least(q, t, min_score)
                .map_err(local_error)?;
            Ok(hit.map(|h| Alignment::new(h.score, h.query, h.target, h.runs, (q.len(), t.len()))))
        })
    }

    /// Stream maximum local similarities without traceback.
    #[pyo3(
        signature = (pairs, *, min_score=0, reference=None, batch_size=Source::DEFAULT_BATCH_SIZE, batch_bytes=Source::DEFAULT_BATCH_BYTES),
        text_signature = "($self, pairs, *, min_score=0, reference=None, batch_size=1024, batch_bytes=1048576)"
    )]
    fn score_iter(
        &self,
        pairs: &Bound<'_, PyAny>,
        min_score: usize,
        reference: Option<Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<PairIter> {
        PairIter::new(
            pairs,
            self.scoring(min_score),
            Output::Scores,
            reference,
            batch_size,
            batch_bytes,
        )
    }

    /// Stream local alignments, yielding None below min_score.
    #[pyo3(
        signature = (pairs, *, min_score=0, reference=None, batch_size=Source::DEFAULT_BATCH_SIZE, batch_bytes=Source::DEFAULT_BATCH_BYTES),
        text_signature = "($self, pairs, *, min_score=0, reference=None, batch_size=1024, batch_bytes=1048576)"
    )]
    fn align_iter(
        &self,
        pairs: &Bound<'_, PyAny>,
        min_score: usize,
        reference: Option<Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<PairIter> {
        PairIter::new(
            pairs,
            self.scoring(min_score),
            Output::Paths,
            reference,
            batch_size,
            batch_bytes,
        )
    }
}
