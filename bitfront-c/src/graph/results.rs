//! Keep the native walk and runs inside the handle. Only checked scalar
//! copies and a C string cross the boundary. No Rust enum layout escapes.

use crate::{Error, Result};
use bitfront::{
    CigarFormat, Op,
    graph::{Strand, StrandPlacement},
};
use std::{
    ffi::c_char,
    fmt::{self, Write},
    ops::Range,
};

#[repr(C)]
pub(super) struct Hit {
    pub score: u64,
    pub query_start: usize,
    pub query_end: usize,
    pub start_cut: usize,
    pub end_cut: usize,
    pub walk_len: usize,
    pub run_count: usize,
    pub cigar: *const c_char,
    pub cigar_len: usize,
}

#[repr(C)]
pub(super) struct Run {
    pub len: usize,
    pub op: u32,
    pub reserved: u32,
}

struct Row {
    placement: StrandPlacement,
    cigar: Range<usize>,
}

#[derive(Default)]
struct Cigars(String);

impl Write for Cigars {
    fn write_str(&mut self, s: &str) -> fmt::Result {
        self.0.try_reserve(s.len()).map_err(|_| fmt::Error)?;
        self.0.push_str(s);
        Ok(())
    }
}

pub(super) struct Results {
    rows: Vec<Result<Row>>,
    cigars: Cigars,
}

impl Results {
    pub fn new<P: Into<StrandPlacement>, E: Into<Error>>(
        answers: impl IntoIterator<Item = Result<Option<P>, E>, IntoIter: ExactSizeIterator>,
    ) -> Result<Self> {
        let answers = answers.into_iter();
        let mut results = Self::with_capacity(answers.len())?;
        for answer in answers {
            results.push(answer)?;
        }
        Ok(results)
    }

    #[inline]
    pub fn with_capacity(count: usize) -> Result<Self> {
        let mut rows = Vec::new();
        rows.try_reserve_exact(count).map_err(|_| Error::Overflow)?;
        Ok(Self {
            rows,
            cigars: Cigars::default(),
        })
    }

    // Reserve the entire output array before the first row. Reports
    // drain bounded native groups directly into one or two such arrays.
    #[inline]
    pub fn push<P: Into<StrandPlacement>, E: Into<Error>>(
        &mut self,
        answer: Result<Option<P>, E>,
    ) -> Result<()> {
        let cigars = &mut self.cigars;
        let row = match answer {
            Ok(None) => Err(Error::Miss),
            Err(e) => Err(e.into()),
            Ok(Some(placement)) => {
                let placement = placement.into();
                let start = cigars.0.len();
                write!(cigars, "{}\0", placement.cigar(CigarFormat::Extended))
                    .map_err(|_| Error::Overflow)?;
                Ok(Row {
                    placement,
                    cigar: start..cigars.0.len() - 1,
                })
            }
        };
        self.rows.push(row);
        Ok(())
    }

    pub fn placement(&self, index: usize) -> Result<Option<&StrandPlacement>> {
        match self.row(index) {
            Ok(row) => Ok(Some(&row.placement)),
            Err(Error::Miss) => Ok(None),
            Err(e) => Err(e),
        }
    }

    pub fn len(&self) -> usize {
        self.rows.len()
    }

    fn row(&self, index: usize) -> Result<&Row> {
        self.rows
            .get(index)
            .ok_or(Error::Index)?
            .as_ref()
            .map_err(|e| *e)
    }

    pub fn strand(&self, index: usize) -> Result<Strand> {
        Ok(self.row(index)?.placement.strand)
    }

    pub fn get(&self, index: usize) -> Result<Hit> {
        let row = self.row(index)?;
        let p = &row.placement.oriented;
        let a = &p.alignment;
        Ok(Hit {
            score: a.score as u64,
            query_start: row.placement.query.start,
            query_end: row.placement.query.end,
            start_cut: p.start,
            end_cut: p.end,
            walk_len: a.walk.len(),
            run_count: a.runs.len(),
            cigar: self.cigars.0.as_ptr().wrapping_add(row.cigar.start).cast(),
            cigar_len: row.cigar.len(),
        })
    }

    pub fn vertex(&self, index: usize, position: usize) -> Result<usize> {
        self.row(index)?
            .placement
            .oriented
            .alignment
            .walk
            .get(position)
            .copied()
            .ok_or(Error::Index)
    }

    pub fn run(&self, index: usize, position: usize) -> Result<Run> {
        let a = &self.row(index)?.placement.oriented.alignment;
        let r = a.runs.get(position).ok_or(Error::Index)?;
        let op = match r.op {
            Op::Match => b'=',
            Op::Mismatch => b'X',
            Op::Insert => b'I',
            Op::Delete => b'D',
        };
        Ok(Run {
            len: r.len,
            op: u32::from(op),
            reserved: 0,
        })
    }
}
