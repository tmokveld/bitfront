//! Keep the native walk and runs inside the handle. Only checked scalar
//! copies and a C string cross the boundary. No Rust enum layout escapes.

use crate::{Error, Result};
use bitfront::{
    CigarFormat, Op,
    graph::{Placement, batch},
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
    placement: Placement,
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
    pub fn new(answers: Vec<Result<Option<Placement>, batch::Error>>) -> Result<Self> {
        let mut cigars = Cigars::default();
        let mut rows = Vec::new();
        rows.try_reserve_exact(answers.len())
            .map_err(|_| Error::Overflow)?;
        for answer in answers {
            let row = match answer {
                Ok(None) => Err(Error::Miss),
                Err(e) => Err(e.into()),
                Ok(Some(placement)) => {
                    let start = cigars.0.len();
                    write!(cigars, "{}\0", placement.cigar(CigarFormat::Extended))
                        .map_err(|_| Error::Overflow)?;
                    Ok(Row {
                        placement,
                        cigar: start..cigars.0.len() - 1,
                    })
                }
            };
            rows.push(row);
        }
        Ok(Self { rows, cigars })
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

    pub fn get(&self, index: usize) -> Result<Hit> {
        let row = self.row(index)?;
        let p = &row.placement;
        let a = &p.alignment;
        Ok(Hit {
            score: a.score as u64,
            query_start: a.query.start,
            query_end: a.query.end,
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
            .alignment
            .walk
            .get(position)
            .copied()
            .ok_or(Error::Index)
    }

    pub fn run(&self, index: usize, position: usize) -> Result<Run> {
        let a = &self.row(index)?.placement.alignment;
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
