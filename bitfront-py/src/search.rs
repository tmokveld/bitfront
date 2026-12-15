use crate::{sequence, sequences, views};
use bitfront::CigarFormat;
use bitfront::search::{Alphabet, Error, Match, Mode, Options, Searcher as RustSearcher, Strand};
use pyo3::exceptions::{PyOverflowError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyList;

fn search_error(error: Error) -> PyErr {
    match error {
        Error::Alignment(_) => PyOverflowError::new_err(error.to_string()),
        _ => PyValueError::new_err(error.to_string()),
    }
}

/// A reusable panel of patterns for searching independent records.
/// max_distance is inclusive and must be smaller than every pattern length.
#[pyclass(frozen, module = "bitfront")]
pub(super) struct Searcher(RustSearcher<'static>);

#[pymethods]
impl Searcher {
    #[new]
    #[pyo3(
        signature = (patterns, max_distance=0, *, alphabet="iupac", mode="minima", reverse_complement=None, ignore_case=false, max_n_frac=0.2),
        text_signature = "(patterns, max_distance=0, *, alphabet='iupac', mode='minima', reverse_complement=None, ignore_case=False, max_n_frac=0.2)"
    )]
    fn new(
        patterns: &Bound<'_, PyAny>,
        max_distance: isize,
        alphabet: &str,
        mode: &str,
        reverse_complement: Option<bool>,
        ignore_case: bool,
        max_n_frac: f64,
    ) -> PyResult<Self> {
        let max_distance = usize::try_from(max_distance)
            .map_err(|_| PyValueError::new_err("max_distance must be non-negative"))?;
        let alphabet = match alphabet {
            "iupac" => Alphabet::Iupac,
            "dna" => Alphabet::Dna,
            "literal" => Alphabet::Literal,
            _ => {
                return Err(PyValueError::new_err(
                    "alphabet must be 'iupac', 'dna' or 'literal'",
                ));
            }
        };
        let mode = match mode {
            "minima" => Mode::Minima,
            "best" => Mode::Best,
            "all" => Mode::All,
            "alignments" => Mode::Alignments,
            _ => {
                return Err(PyValueError::new_err(
                    "mode must be 'minima', 'best', 'all' or 'alignments'",
                ));
            }
        };
        // Validate before rounding a Python float to the core's f32 threshold.
        if !(0.0..=1.0).contains(&max_n_frac) {
            return Err(search_error(Error::InvalidMaxNFrac));
        }
        let options = Options {
            alphabet,
            reverse_complement: reverse_complement.unwrap_or(alphabet != Alphabet::Literal),
            ignore_case,
            max_n_frac: max_n_frac as f32,
            mode,
            overhang: None,
        };
        let items = sequences(patterns)?;
        let bytes = views(&items)?;
        patterns
            .py()
            .detach(|| {
                RustSearcher::new(&bytes, max_distance, options).map(RustSearcher::into_owned)
            })
            .map(Self)
            .map_err(search_error)
    }

    /// Return hits in pattern order, forward strand before reverse.
    fn search<'py>(
        &self,
        py: Python<'py>,
        text: &Bound<'_, PyAny>,
    ) -> PyResult<Bound<'py, PyList>> {
        let text = sequence(text)?;
        let hits = py.detach(|| self.0.search(text)).map_err(search_error)?;
        PyList::new(py, hits.into_iter().map(Hit))
    }

    /// Search independent texts in parallel and return hits in input order.
    fn search_many<'py>(
        &self,
        py: Python<'py>,
        texts: &Bound<'_, PyAny>,
    ) -> PyResult<Bound<'py, PyList>> {
        let items = sequences(texts)?;
        let bytes = views(&items)?;
        let hits = py
            .detach(|| self.0.search_many(&bytes))
            .map_err(search_error)?;
        PyList::new(py, hits.into_iter().map(Hit))
    }

    /// Test for a match without collecting hits.
    fn contains(&self, py: Python<'_>, text: &Bound<'_, PyAny>) -> PyResult<bool> {
        let text = sequence(text)?;
        py.detach(|| self.0.contains(text)).map_err(search_error)
    }
}

/// A search result with zero-based indices and half-open byte ranges.
#[pyclass(frozen, module = "bitfront")]
pub(super) struct Hit(Match);

#[pymethods]
impl Hit {
    #[getter]
    fn pattern_index(&self) -> usize {
        self.0.pattern_index
    }

    #[getter]
    fn text_index(&self) -> usize {
        self.0.text_index
    }

    #[getter]
    fn strand(&self) -> &'static str {
        match self.0.strand {
            Strand::Forward => "+",
            Strand::Reverse => "-",
        }
    }

    /// Aligned range in the original pattern, even on the reverse strand.
    #[getter]
    fn pattern(&self) -> (usize, usize) {
        (self.0.pattern.start, self.0.pattern.end)
    }

    #[getter]
    fn start(&self) -> usize {
        self.0.alignment.target.start
    }

    #[getter]
    fn end(&self) -> usize {
        self.0.alignment.target.end
    }

    #[getter]
    fn score(&self) -> usize {
        self.0.alignment.score
    }

    /// Extended CIGAR in forward text order.
    #[getter]
    fn cigar(&self) -> String {
        self.0.alignment.cigar(CigarFormat::Extended).to_string()
    }
}
