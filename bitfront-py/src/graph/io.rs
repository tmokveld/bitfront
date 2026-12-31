//! Stream the Rust graph codecs through Python binary file objects.
//! I/O callbacks reattach on the caller's thread. A progressive graph
//! is never locked while invoking Python user code.

use bitfront::graph::io::{Error, Target};
use pyo3::{
    exceptions::{PyOverflowError, PyTypeError, PyValueError},
    prelude::*,
    types::{PyBytes, PyString},
};
use std::io::{self, BufReader, BufWriter, Read, Write};

pyo3::create_exception!(
    bitfront,
    GraphFormatError,
    PyValueError,
    "Invalid graph data or an unsupported representation. GFA line and field start at 1. Snapshot record starts at 0."
);

pub(crate) fn error(py: Python<'_>, e: Error) -> PyErr {
    match e {
        Error::Io(e) => {
            if e.kind() == io::ErrorKind::OutOfMemory {
                return PyOverflowError::new_err("graph output exceeds available memory");
            }
            // Preserve the original exception (and traceback) from user I/O.
            e.downcast::<PyErr>().unwrap_or_else(PyErr::from)
        }
        Error::TooLarge => PyOverflowError::new_err(e.to_string()),
        _ => {
            let err = GraphFormatError::new_err(e.to_string());
            let (line, field, section, record) = match e {
                Error::Gfa { line, field, .. } => (Some(line), Some(field), None, None),
                Error::Snapshot {
                    section, record, ..
                } => (None, None, Some(section), Some(record)),
                _ => (None, None, None, None),
            };
            let value = err.value(py);
            let attrs = value
                .setattr("line", line)
                .and_then(|()| value.setattr("field", field))
                .and_then(|()| value.setattr("section", section))
                .and_then(|()| value.setattr("record", record));
            attrs.err().unwrap_or(err)
        }
    }
}

struct Binary<'a>(&'a Py<PyAny>);

impl Read for Binary<'_> {
    fn read(&mut self, dest: &mut [u8]) -> io::Result<usize> {
        Python::attach(|py| -> PyResult<_> {
            let data = self.0.bind(py).call_method1("read", (dest.len(),))?;
            let data = data
                .cast::<PyBytes>()
                .map_err(|_| PyTypeError::new_err("read(size) must return bytes"))?
                .as_bytes();
            if data.len() > dest.len() {
                return Err(PyValueError::new_err(
                    "read(size) returned more than size bytes",
                ));
            }
            dest[..data.len()].copy_from_slice(data);
            Ok(data.len())
        })
        .map_err(io::Error::other)
    }
}

impl Write for Binary<'_> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        Python::attach(|py| -> PyResult<_> {
            let n = self
                .0
                .bind(py)
                .call_method1("write", (bytes(py, data)?,))?
                .extract::<usize>()?;
            if n > data.len() {
                return Err(PyValueError::new_err(
                    "write() returned an invalid byte count",
                ));
            }
            Ok(n)
        })
        .map_err(io::Error::other)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

pub(super) fn read(file: &Bound<'_, PyAny>, format: &str) -> PyResult<Target> {
    let py = file.py();
    let file = file.as_unbound();
    let parse = match format {
        "auto" => Target::read,
        "snapshot" => Target::read_snapshot,
        "gfa" => Target::read_gfa,
        _ => return Err(PyValueError::new_err("expected auto, gfa or snapshot")),
    };
    py.detach(|| parse(BufReader::new(Binary(file))))
        .map_err(|e| error(py, e))
}

pub(super) fn write<T: Send>(
    file: &Bound<'_, PyAny>,
    encode: impl FnOnce(&mut dyn Write) -> Result<T, Error> + Send,
) -> PyResult<T> {
    let py = file.py();
    let file = file.as_unbound();
    py.detach(|| {
        let mut writer = BufWriter::new(Binary(file));
        let result = encode(&mut writer).and_then(|answer| {
            writer.flush()?;
            Ok(answer)
        });
        // Do not retry a failed Python write in BufWriter::drop.
        let _ = writer.into_parts();
        result
    })
    .map_err(|e| error(py, e))
}

#[derive(Default)]
pub(crate) struct Buffer(Vec<u8>);

impl Write for Buffer {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.0
            .try_reserve(data.len())
            .map_err(|_| io::ErrorKind::OutOfMemory)?;
        self.0.extend_from_slice(data);
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Buffer {
    pub(crate) fn send(&self, file: &Bound<'_, PyAny>) -> PyResult<()> {
        write(file, |out| {
            for chunk in self.0.chunks(8192) {
                out.write_all(chunk)?;
            }
            Ok(())
        })
    }

    pub(crate) fn text<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        PyString::from_bytes(py, &self.0)
    }

    pub(super) fn bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        bytes(py, &self.0)
    }
}

fn bytes<'py>(py: Python<'py>, data: &[u8]) -> PyResult<Bound<'py, PyBytes>> {
    PyBytes::new_with(py, data.len(), |dest| {
        dest.copy_from_slice(data);
        Ok(())
    })
}
