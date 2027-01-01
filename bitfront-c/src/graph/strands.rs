//! Additional entry points keep all ABI 1 options and output strides intact.
//! A policy is an input. An actual strand is only present on a hit.

use super::{Bound, Bytes, Error, Graph, Options, Result, Results, Status, ffi, requests};
use crate::OK;
use bitfront::graph::{Strand, StrandError, StrandPolicy, StrandScore};

impl From<StrandError> for Error {
    fn from(e: StrandError) -> Self {
        match e {
            StrandError::InvalidDna { .. } => Self::Dna,
            StrandError::Alignment(e) => e.into(),
        }
    }
}

pub(super) fn policy(value: u32) -> Result<StrandPolicy> {
    match value {
        1 => Ok(StrandPolicy::Forward),
        2 => Ok(StrandPolicy::Both),
        3 => Ok(StrandPolicy::Reverse),
        _ => Err(Error::Options),
    }
}

pub(super) fn sign(strand: Strand) -> i32 {
    match strand {
        Strand::Forward => 1,
        Strand::Reverse => -1,
    }
}

#[repr(C)]
pub(super) struct Score {
    pub score: u64,
    pub status: Status,
    pub strand: i32,
}

impl From<StrandScore> for Score {
    fn from(hit: StrandScore) -> Self {
        Self {
            score: hit.score as u64,
            status: OK,
            strand: sign(hit.strand),
        }
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_score_stranded(
    graph: *const Graph,
    query: Bytes,
    options: *const Options,
    strands: u32,
    out: *mut Score,
) -> Status {
    // SAFETY: inputs stay readable through the call and output is exclusive.
    unsafe {
        ffi::output(out, || {
            let mut worker = ffi::options(options)?.graph_worker()?;
            let hit = worker
                .strands(policy(strands)?)
                .score(query.view()?, &ffi::borrow(graph)?.0)?
                .ok_or(Error::Miss)?;
            Ok(hit.into())
        })
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_align_stranded(
    graph: *const Graph,
    query: Bytes,
    options: *const Options,
    strands: u32,
    out: *mut *mut Results,
) -> Status {
    // SAFETY: input storage is borrowed until return. Only a complete
    // owned result is transferred to the caller's fresh output slot.
    unsafe {
        ffi::handle(out, || {
            let mut worker = ffi::options(options)?.graph_worker()?;
            let hit = worker
                .strands(policy(strands)?)
                .align(query.view()?, &ffi::borrow(graph)?.0)?
                .ok_or(Error::Miss)?;
            Results::new([Ok::<_, Error>(Some(hit))])
        })
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_score_many_stranded(
    graph: *const Graph,
    queries: *const Bytes,
    count: usize,
    options: *const Options,
    bounds: *const Bound,
    strands: u32,
    out: *mut Score,
) -> Status {
    ffi::guard(|| {
        let policy = policy(strands)?;
        // SAFETY: all descriptors and their buffers remain live and immutable
        // through the join. Each output slot is writable and disjoint.
        let (dag, mut worker, items, slots) = unsafe {
            let options = ffi::options(options)?;
            (
                &ffi::borrow(graph)?.0,
                options.graph_worker()?,
                requests(queries, count, options, bounds)?,
                ffi::outputs(out, count)?,
            )
        };
        let answers = worker.strands(policy).score_batch(&items, dag);
        for (dst, answer) in slots.iter_mut().zip(answers) {
            let hit = answer
                .map_err(Error::from)
                .and_then(|s| s.ok_or(Error::Miss));
            dst.write(match hit {
                Ok(s) => s.into(),
                Err(e) => Score {
                    score: 0,
                    status: e as Status,
                    strand: 0,
                },
            });
        }
        Ok(())
    })
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_align_many_stranded(
    graph: *const Graph,
    queries: *const Bytes,
    count: usize,
    options: *const Options,
    bounds: *const Bound,
    strands: u32,
    out: *mut *mut Results,
) -> Status {
    // SAFETY: the caller lends all inputs until the workers join. Only
    // owned data can escape through the exclusive output slot.
    unsafe {
        ffi::handle(out, || {
            let policy = policy(strands)?;
            let options = ffi::options(options)?;
            let mut worker = options.graph_worker()?;
            let dag = &ffi::borrow(graph)?.0;
            let items = requests(queries, count, options, bounds)?;
            Results::new(worker.strands(policy).align_batch(&items, dag))
        })
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_results_strand(
    results: *const Results,
    index: usize,
    out: *mut i32,
) -> Status {
    // SAFETY: the handle is immutable through this copy to exclusive storage.
    unsafe { ffi::output(out, || Ok(sign(ffi::borrow(results)?.strand(index)?))) }
}
