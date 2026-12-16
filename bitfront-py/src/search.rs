use crate::{
    sequence, sequences,
    stream::{Source, pull},
    views,
};
use bitfront::CigarFormat;
use bitfront::search::{Alphabet, Error, Match, Mode, Options, Searcher as RustSearcher, Strand};
use pyo3::exceptions::{PyOverflowError, PyValueError};
use pyo3::prelude::*;
use pyo3::pyclass::{PyTraverseError, PyVisit};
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
        PyList::new(py, hits.into_iter().map(|hit| Hit::new(hit, 0)))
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
        PyList::new(py, hits.into_iter().map(|hit| Hit::new(hit, 0)))
    }

    /// Stream flat hits in record order. text_index counts records across batches.
    #[pyo3(
        signature = (records, *, batch_size=Source::DEFAULT_BATCH_SIZE, batch_bytes=Source::DEFAULT_BATCH_BYTES),
        text_signature = "($self, records, *, batch_size=1024, batch_bytes=1048576)"
    )]
    fn search_iter(
        slf: Py<Self>,
        records: &Bound<'_, PyAny>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<HitIter> {
        Ok(HitIter(Some(SearchStream {
            source: Source::new(records, batch_size, batch_bytes)?,
            panel: slf,
            hits: Default::default(),
            base: 0,
        })))
    }

    /// Test for a match without collecting hits.
    fn contains(&self, py: Python<'_>, text: &Bound<'_, PyAny>) -> PyResult<bool> {
        let text = sequence(text)?;
        py.detach(|| self.0.contains(text)).map_err(search_error)
    }
}

struct SearchStream {
    source: Source,
    panel: Py<Searcher>,
    hits: std::vec::IntoIter<Match>,
    base: u64,
}

// search_many is atomic. Only on a batch failure, isolate the failing
// record in input order. A smaller working set can also let every record
// succeed. Never publish partial hits from a record whose search failed.
fn search_chunk(panel: &RustSearcher<'_>, texts: &[&[u8]]) -> (Vec<Match>, Option<(usize, Error)>) {
    match panel.search_many(texts) {
        Ok(hits) => return (hits, None),
        Err(err) if texts.len() == 1 => return (Vec::new(), Some((0, err))),
        Err(_) => {}
    }
    let mut hits = Vec::new();
    for (index, text) in texts.iter().enumerate() {
        let mut record = match panel.search(text) {
            Ok(record) => record,
            Err(err) => return (hits, Some((index, err))),
        };
        for hit in &mut record {
            hit.text_index = index;
        }
        hits.append(&mut record);
    }
    (hits, None)
}

impl SearchStream {
    fn next(&mut self, py: Python<'_>) -> PyResult<Option<Hit>> {
        loop {
            if let Some(hit) = self.hits.next() {
                return Ok(Some(Hit::new(hit, self.base)));
            }
            // A dense report can dwarf the input. Release its allocation before
            // computing another batch, even when the iterator itself stays live.
            self.hits = Default::default();
            self.base = self.source.index;
            let records = self.source.sequences(py)?;
            if records.is_empty() {
                return Ok(None);
            }
            let texts: Vec<_> = records.iter().map(|r| r.bytes(py)).collect();
            let panel = self.panel.get();
            let (hits, failure) = py.detach(|| search_chunk(&panel.0, &texts));
            if let Some((index, err)) = failure {
                self.source
                    .fail_at(py, self.base + index as u64, search_error(err));
            }
            self.hits = hits.into_iter();
        }
    }
}

#[pyclass(module = "bitfront._native", name = "_HitIter")]
struct HitIter(Option<SearchStream>);

#[pymethods]
impl HitIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<Hit>> {
        pull(&mut self.0, |stream| stream.next(py))
    }

    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(stream) = &self.0 {
            stream.source.traverse(visit)?;
            visit.call(&stream.panel)?;
        }
        Ok(())
    }

    fn __clear__(&mut self) {
        self.0 = None;
    }
}

/// A search result with zero-based indices and half-open byte ranges.
#[pyclass(frozen, module = "bitfront")]
pub(super) struct Hit {
    #[pyo3(get)]
    pattern_index: usize,
    #[pyo3(get)]
    text_index: u64,
    strand: Strand,
    /// Aligned range in the original pattern, even on the reverse strand.
    #[pyo3(get)]
    pattern: (usize, usize),
    alignment: bitfront::Alignment,
}

impl Hit {
    fn new(hit: Match, base: u64) -> Self {
        Self {
            pattern_index: hit.pattern_index,
            // The native index is local to a bounded slice, not the stream.
            text_index: base + hit.text_index as u64,
            strand: hit.strand,
            pattern: (hit.pattern.start, hit.pattern.end),
            alignment: hit.alignment,
        }
    }
}

#[pymethods]
impl Hit {
    #[getter]
    fn strand(&self) -> &'static str {
        match self.strand {
            Strand::Forward => "+",
            Strand::Reverse => "-",
        }
    }

    #[getter]
    fn start(&self) -> usize {
        self.alignment.target.start
    }

    #[getter]
    fn end(&self) -> usize {
        self.alignment.target.end
    }

    #[getter]
    fn score(&self) -> usize {
        self.alignment.score
    }

    /// Extended CIGAR in forward text order.
    #[getter]
    fn cigar(&self) -> String {
        self.alignment.cigar(CigarFormat::Extended).to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stream_indices_cross_the_32_bit_boundary_without_wrapping() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let patterns = PyList::new(py, ["A"])?;
            let panel = Searcher::new(patterns.as_any(), 0, "literal", "all", None, false, 0.2)?;
            let records = PyList::new(py, ["", "A", "", "AA"])?;
            let panel = Py::new(py, panel)?;
            let mut stream = Searcher::search_iter(panel.clone_ref(py), records.as_any(), 2, 8)?;
            stream.0.as_mut().unwrap().source.index = u64::from(u32::MAX);
            let stream = Bound::new(py, stream)?;
            let indices = stream
                .try_iter()?
                .map(|hit| hit?.getattr("text_index")?.extract::<u64>())
                .collect::<PyResult<Vec<_>>>()?;
            let boundary = 1u64 << 32;
            assert_eq!(indices, [boundary, boundary + 2, boundary + 2]);

            // Exhausting the counter is an error, after the last valid hit.
            let records = PyList::new(py, ["A", "A"])?;
            let mut stream = Searcher::search_iter(panel, records.as_any(), 2, 8)?;
            stream.0.as_mut().unwrap().source.index = u64::MAX - 1;
            assert_eq!(stream.__next__(py)?.unwrap().text_index, u64::MAX - 1);
            assert!(
                matches!(stream.__next__(py), Err(e) if e.is_instance_of::<PyOverflowError>(py))
            );
            assert!(stream.__next__(py)?.is_none());
            Ok(())
        })
        .unwrap();
    }
}
