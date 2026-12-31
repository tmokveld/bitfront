//! One synchronous pull at a time. Input owners live through detached computation;
//! between pulls we retain only the source, a shared reference and owned results.

use crate::aligner::{affine_error, local_error};
use crate::{Alignment, ascii, is_sequence, iterable, pairwise::invalid_mode};
use bitfront::batch::{self, Aligner, Error, Scoring};
use pyo3::IntoPyObjectExt;
use pyo3::exceptions::{
    PyBaseException, PyOverflowError, PyStopIteration, PyTypeError, PyValueError,
};
use pyo3::prelude::*;
use pyo3::pybacked::PyBackedStr;
use pyo3::pyclass::{PyTraverseError, PyVisit};
use pyo3::types::{PyBytes, PyIterator, PyString, PyTuple, PyType};
use std::iter::Zip;
use std::vec::IntoIter;

// Validate ASCII once, including for a reference used in every batch. Neither
// variant copies the payload. PyBackedStr borrows Python's immutable UTF-8 data.
pub(super) enum Sequence {
    Bytes(Py<PyBytes>),
    Text(PyBackedStr),
}

impl Sequence {
    fn new(obj: Bound<'_, PyAny>) -> PyResult<Self> {
        let obj = match obj.cast_into::<PyBytes>() {
            Ok(bytes) => return Ok(Self::Bytes(bytes.unbind())),
            Err(err) => err.into_inner(),
        };
        let text = obj
            .cast_into::<PyString>()
            .map_err(|_| PyTypeError::new_err("expected bytes or an ASCII str"))?;
        let text = PyBackedStr::try_from(text)?;
        ascii(&text)?;
        Ok(Self::Text(text))
    }

    pub(super) fn bytes(&self, py: Python<'_>) -> &[u8] {
        match self {
            Self::Bytes(bytes) => bytes.as_bytes(py),
            Self::Text(text) => text.as_bytes(),
        }
    }

    pub(super) fn item(obj: Bound<'_, PyAny>, index: u64, name: &str) -> PyResult<Self> {
        let py = obj.py();
        Self::new(obj).map_err(|e| indexed(py, e, index, name))
    }
}

pub(super) fn indexed(py: Python<'_>, err: PyErr, index: u64, name: &str) -> PyErr {
    let message = format!("item {index}{name}: {}", err.value(py));
    if err.is_instance_of::<PyTypeError>(py) {
        PyTypeError::new_err(message)
    } else if err.is_instance_of::<PyValueError>(py) {
        PyValueError::new_err(message)
    } else if err.is_instance_of::<PyOverflowError>(py) {
        PyOverflowError::new_err(message)
    } else {
        err
    }
}

// Inspect only after iter(item) fails. Use type's own descriptors to read the
// actual MRO and namespaces, without invoking metaclass hooks or rebinding a
// user descriptor. An explicit __iter__ = None also disables inherited iteration.
fn missing_iter(item: &Bound<'_, PyAny>) -> PyResult<bool> {
    let slots = item.py().get_type::<PyType>().getattr("__dict__")?;
    let mro = slots
        .get_item("__mro__")?
        .call_method1("__get__", (item.get_type(),))?;
    let namespace = slots.get_item("__dict__")?;
    for base in mro.cast::<PyTuple>()?.iter() {
        let attrs = namespace.call_method1("__get__", (base,))?;
        if attrs.contains("__iter__")? {
            return Ok(attrs.get_item("__iter__")?.is_none());
        }
    }
    Ok(true)
}

fn unpack<'py>(
    item: Bound<'py, PyAny>,
    index: u64,
) -> PyResult<(Bound<'py, PyAny>, Bound<'py, PyAny>)> {
    let bad_pair =
        || PyTypeError::new_err(format!("item {index}: expected a (query, target) pair"));
    if let Ok(pair) = item.cast_exact::<PyTuple>() {
        if pair.len() != 2 {
            return Err(bad_pair());
        }
        return Ok((pair.get_item(0)?, pair.get_item(1)?));
    }
    if is_sequence(&item) {
        return Err(bad_pair());
    }
    // Only the outer iterator can signal exhaustion. Even an exact TypeError
    // without a traceback may come from user code, so require evidence that
    // the item has no iterator before replacing it with an indexed error.
    let py = item.py();
    let mut parts = item.try_iter().map_err(|err| {
        if err.is_instance_of::<PyStopIteration>(py)
            || (err.value(py).is_exact_instance_of::<PyTypeError>()
                && err.traceback(py).is_none()
                && matches!(missing_iter(&item), Ok(true)))
        {
            let error = bad_pair();
            error.set_cause(py, Some(err));
            error
        } else {
            err
        }
    })?;
    // Never collect an arbitrary (possibly infinite) iterable to check its arity.
    let q = parts.next().transpose()?.ok_or_else(bad_pair)?;
    let t = parts.next().transpose()?.ok_or_else(bad_pair)?;
    if parts.next().transpose()?.is_some() {
        return Err(bad_pair());
    }
    Ok((q, t))
}

pub(super) struct Source {
    iterator: Option<Py<PyIterator>>,
    pending: Option<Py<PyBaseException>>,
    batch_size: usize,
    batch_bytes: usize,
    pub(super) index: u64,
}

impl Source {
    // PyO3 renders nonliteral defaults as `...`, so the public functions also
    // spell out their text signatures for inspect.signature.
    pub(super) const DEFAULT_BATCH_SIZE: isize = 1024;
    pub(super) const DEFAULT_BATCH_BYTES: isize = 1 << 20;

    pub(super) fn new(
        items: &Bound<'_, PyAny>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<Self> {
        if batch_size <= 0 || batch_bytes <= 0 {
            return Err(PyValueError::new_err(
                "batch_size and batch_bytes must be positive",
            ));
        }
        Ok(Self {
            iterator: Some(iterable(items)?.unbind()),
            pending: None,
            batch_size: batch_size as usize,
            batch_bytes: batch_bytes as usize,
            index: 0,
        })
    }

    // A Python exception (including its traceback) can refer back to the stream.
    pub(super) fn traverse(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.iterator)?;
        visit.call(&self.pending)
    }

    // A native error within this batch precedes any later input error we
    // already buffered. Drain completed records before the next source pull.
    pub(super) fn fail_at(&mut self, py: Python<'_>, index: u64, error: PyErr) {
        self.iterator = None;
        self.pending = Some(indexed(py, error, index, "").into_value(py));
    }

    pub(super) fn sequences(&mut self, py: Python<'_>) -> PyResult<Vec<Sequence>> {
        self.batch(py, |item, index| {
            let seq = Sequence::item(item, index, "")?;
            let len = seq.bytes(py).len();
            Ok((seq, len))
        })
    }

    fn pairs(&mut self, py: Python<'_>) -> PyResult<Vec<(Sequence, Sequence)>> {
        self.batch(py, |item, index| {
            let (q, t) = unpack(item, index)?;
            let q = Sequence::item(q, index, " query")?;
            let t = Sequence::item(t, index, " target")?;
            let len = q.bytes(py).len() + t.bytes(py).len();
            Ok(((q, t), len))
        })
    }

    pub(super) fn batch<'py, T>(
        &mut self,
        py: Python<'py>,
        mut parse: impl FnMut(Bound<'py, PyAny>, u64) -> PyResult<(T, usize)>,
    ) -> PyResult<Vec<T>> {
        if let Some(err) = self.pending.take() {
            return Err(PyErr::from_value(err.into_bound(py).into_any()));
        }
        let Some(iterator) = self.iterator.take() else {
            return Ok(Vec::new());
        };
        // One search __next__ may scan many batches with no qualifying hits.
        py.check_signals()?;
        let mut input = iterator.into_bound(py);
        let mut items = Vec::new();
        let mut bytes = 0usize;
        while items.len() < self.batch_size && bytes < self.batch_bytes {
            let Some(item) = input.next() else {
                return Ok(items);
            };
            match item.and_then(|obj| {
                if self.index == u64::MAX {
                    return Err(PyOverflowError::new_err("stream record count exceeds u64"));
                }
                parse(obj, self.index)
            }) {
                Ok((value, len)) => {
                    self.index += 1;
                    bytes = bytes.saturating_add(len);
                    items.push(value);
                }
                Err(err) if items.is_empty() => return Err(err),
                Err(err) => {
                    // Deliver the valid prefix before exposing the original exception.
                    self.pending = Some(err.into_value(py));
                    return Ok(items);
                }
            }
        }
        self.iterator = Some(input.unbind());
        Ok(items)
    }
}

// Once exhausted or failed, release the source and all buffered results even
// if Python keeps the iterator alive. Later pulls always observe exhaustion.
pub(super) fn pull<S, T>(
    state: &mut Option<S>,
    next: impl FnOnce(&mut S) -> PyResult<Option<T>>,
) -> PyResult<Option<T>> {
    let Some(stream) = state else {
        return Ok(None);
    };
    let result = next(stream);
    if !matches!(result, Ok(Some(_))) {
        *state = None;
    }
    result
}

fn batch_error(err: Error) -> PyErr {
    match err {
        Error::Unit(e) => PyOverflowError::new_err(e.to_string()),
        Error::Affine(e) => affine_error(e),
        Error::Local(e) => local_error(e),
        Error::InvalidMode => invalid_mode(),
    }
}

type Rows<T> = IntoIter<Result<Option<T>, Error>>;
type Paths = Zip<Rows<batch::Alignment>, IntoIter<(usize, usize)>>;

enum Results {
    Scores(Rows<usize>),
    Paths(Paths),
}

impl Results {
    fn fill(&mut self, py: Python<'_>, aligner: &mut Aligner, pairs: Vec<(&[u8], &[u8])>) {
        match self {
            Self::Scores(scores) => {
                *scores = py.detach(|| aligner.score_batch(&pairs)).into_iter();
            }
            Self::Paths(paths) => {
                let rows = py.detach(|| aligner.align_batch(&pairs));
                // Only lengths survive the batch, not the original bytes. Build
                // the Python wrapper lazily as each path leaves the iterator.
                let lengths: Vec<_> = pairs.into_iter().map(|(q, t)| (q.len(), t.len())).collect();
                *paths = rows.into_iter().zip(lengths);
            }
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::Scores(rows) => rows.len(),
            Self::Paths(rows) => rows.len(),
        }
    }

    fn next<'py>(&mut self, py: Python<'py>, end: u64) -> PyResult<Option<Bound<'py, PyAny>>> {
        let index = end - self.len() as u64;
        let slot_error = |e| indexed(py, batch_error(e), index, "");
        match self {
            Self::Scores(rows) => rows
                .next()
                .map(|row| row.map_err(slot_error)?.into_bound_py_any(py)),
            Self::Paths(rows) => rows.next().map(|(row, lengths)| {
                row.map_err(slot_error)?
                    .map(|h| Alignment::new(h.score, h.query, h.target, h.runs, lengths))
                    .into_bound_py_any(py)
            }),
        }
        .transpose()
    }
}

struct PairStream {
    source: Source,
    reference: Option<Sequence>,
    aligner: Aligner,
    results: Results,
}

impl PairStream {
    fn next<'py>(&mut self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
        if self.results.len() == 0 {
            if let Some(reference) = &self.reference {
                let queries = self.source.sequences(py)?;
                if queries.is_empty() {
                    return Ok(None);
                }
                let target = reference.bytes(py);
                let pairs = queries.iter().map(|q| (q.bytes(py), target)).collect();
                self.results.fill(py, &mut self.aligner, pairs);
            } else {
                let items = self.source.pairs(py)?;
                if items.is_empty() {
                    return Ok(None);
                }
                let pairs = items
                    .iter()
                    .map(|(q, t)| (q.bytes(py), t.bytes(py)))
                    .collect();
                self.results.fill(py, &mut self.aligner, pairs);
            }
        }
        self.results.next(py, self.source.index)
    }
}

#[pyclass(module = "bitfront._native", name = "_PairIter")]
pub(super) struct PairIter(Option<PairStream>);

pub(super) enum Output {
    Scores,
    Paths,
}

impl PairIter {
    pub(super) fn new(
        pairs: &Bound<'_, PyAny>,
        scoring: Scoring,
        output: Output,
        reference: Option<Bound<'_, PyAny>>,
        batch_size: isize,
        batch_bytes: isize,
    ) -> PyResult<Self> {
        Ok(Self(Some(PairStream {
            aligner: Aligner::new(scoring).map_err(batch_error)?,
            reference: reference.map(Sequence::new).transpose()?,
            source: Source::new(pairs, batch_size, batch_bytes)?,
            results: match output {
                Output::Scores => Results::Scores(Default::default()),
                Output::Paths => Results::Paths(Vec::new().into_iter().zip(Vec::new())),
            },
        })))
    }
}

#[pymethods]
impl PairIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__<'py>(&mut self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
        pull(&mut self.0, |stream| stream.next(py))
    }

    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(stream) = &self.0 {
            stream.source.traverse(visit)?;
            match &stream.reference {
                Some(Sequence::Bytes(bytes)) => visit.call(bytes)?,
                Some(Sequence::Text(text)) => visit.call(text.as_py_str())?,
                None => {}
            }
        }
        Ok(())
    }

    fn __clear__(&mut self) {
        self.0 = None;
    }
}
