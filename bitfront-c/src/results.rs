//! A single path needs no row allocation. For a batch, concatenate CIGARs
//! into one buffer instead of allocating a C string for every hit. Store
//! offsets until the buffer is complete; views never point into a moving Vec.

use crate::{Error, Result};
use bitfront::search::{Match, Strand};
use bitfront::{Cigar, CigarFormat, Run};
use std::ffi::c_char;
use std::fmt::Write;
use std::ops::Range;

#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Location {
    pub score: u64,
    pub query_start: usize,
    pub query_end: usize,
    pub target_start: usize,
    pub target_end: usize,
}

impl Location {
    pub fn new(score: usize, query: Range<usize>, target: Range<usize>) -> Self {
        Self {
            score: score as u64,
            query_start: query.start,
            query_end: query.end,
            target_start: target.start,
            target_end: target.end,
        }
    }
}

#[repr(C)]
pub(crate) struct Hit {
    pub location: Location,
    pub pattern_index: usize,
    pub text_index: usize,
    pub strand: i32,
    pub(super) reserved: u32,
    pub cigar: *const c_char,
    pub cigar_len: usize,
}

pub(crate) struct Trace {
    pub location: Location,
    pub runs: Vec<Run>,
}

struct Row {
    location: Location,
    pattern: usize,
    text: usize,
    strand: Strand,
    cigar: Range<usize>,
}

impl Trace {
    fn store(self, buffer: &mut String, pattern: usize, text: usize, strand: Strand) -> Row {
        let start = buffer.len();
        let cigar = Cigar::from_runs(&self.runs, CigarFormat::Extended);
        write!(buffer, "{cigar}\0").expect("writing to String cannot fail");
        Row {
            location: self.location,
            pattern,
            text,
            strand,
            cigar: start..buffer.len() - 1,
        }
    }
}

enum Rows {
    One(Row),
    Many(Vec<Option<Row>>),
}

pub(crate) struct Results {
    rows: Rows,
    cigars: String,
}

impl Results {
    pub fn single(trace: Trace) -> Self {
        let mut cigars = String::new();
        let row = trace.store(&mut cigars, 0, 0, Strand::Forward);
        Self {
            rows: Rows::One(row),
            cigars,
        }
    }

    pub fn batch(traces: Vec<Option<Trace>>) -> Self {
        let mut cigars = String::new();
        let rows = traces
            .into_iter()
            .enumerate()
            .map(|(i, trace)| trace.map(|t| t.store(&mut cigars, 0, i, Strand::Forward)))
            .collect();
        Self {
            rows: Rows::Many(rows),
            cigars,
        }
    }

    pub fn search(hits: Vec<Match>) -> Self {
        let mut cigars = String::new();
        let rows = hits
            .into_iter()
            .map(|hit| {
                let a = hit.alignment;
                let trace = Trace {
                    location: Location::new(a.score, hit.pattern, a.target),
                    runs: a.runs,
                };
                Some(trace.store(&mut cigars, hit.pattern_index, hit.text_index, hit.strand))
            })
            .collect();
        Self {
            rows: Rows::Many(rows),
            cigars,
        }
    }

    pub fn len(&self) -> usize {
        match &self.rows {
            Rows::One(_) => 1,
            Rows::Many(rows) => rows.len(),
        }
    }

    pub fn get(&self, index: usize) -> Result<Hit> {
        let row = match &self.rows {
            Rows::One(row) if index == 0 => row,
            Rows::One(_) => return Err(Error::Index),
            Rows::Many(rows) => rows
                .get(index)
                .ok_or(Error::Index)?
                .as_ref()
                .ok_or(Error::Miss)?,
        };
        Ok(Hit {
            location: row.location,
            pattern_index: row.pattern,
            text_index: row.text,
            strand: match row.strand {
                Strand::Forward => 1,
                Strand::Reverse => -1,
            },
            reserved: 0,
            cigar: self.cigars.as_ptr().wrapping_add(row.cigar.start).cast(),
            cigar_len: row.cigar.len(),
        })
    }
}
