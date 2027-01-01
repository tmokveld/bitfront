//! New output types only. Successful misses retain comparison data and all
//! owned placements can be inspected with the original read-only accessors.
use super::{
    Bound, Bytes, Error, Graph, Options, Result, Results, Status, ffi, requests,
    strands::{self, Score},
};
use bitfront::graph::{
    Dag, Selection, StrandError, StrandEvidence, StrandOutcome, StrandPlacement, StrandPolicy,
    StrandScore, WalkEvidence, WalkOutcome, WalkResult,
    batch::{Aligner, Request},
};
use std::ptr;

const STRANDS: u32 = 1;
const ALTERNATIVE: u32 = 2;
const BOTH: u32 = STRANDS | ALTERNATIVE;
const NOT_REQUESTED: u32 = 0;
const HIT: u32 = 1;
const MISS: u32 = 2;
const NO_HIT: u32 = 3;
const ABSENT: u32 = 4;

pub(super) fn policy_code(p: StrandPolicy) -> u32 {
    match p {
        StrandPolicy::Forward => 1,
        StrandPolicy::Both => 2,
        StrandPolicy::Reverse => 3,
    }
}

fn score(winner: Option<StrandScore>) -> Score {
    winner.map_or(
        Score {
            score: 0,
            status: Error::Miss as Status,
            strand: 0,
        },
        Into::into,
    )
}

fn orientation(outcome: StrandOutcome) -> (u32, u64) {
    match outcome {
        StrandOutcome::NotRequested => (NOT_REQUESTED, 0),
        StrandOutcome::Miss => (MISS, 0),
        StrandOutcome::Score(n) => (HIT, n as u64),
    }
}

#[repr(C)]
pub(super) struct StrandInfo {
    pub winner: Score,
    pub forward_score: u64,
    pub reverse_score: u64,
    pub margin: u64,
    pub strands: u32,
    pub forward_status: u32,
    pub reverse_status: u32,
    pub tied: i32,
    pub has_margin: u32,
    pub reserved: u32,
}

impl From<StrandEvidence> for StrandInfo {
    fn from(e: StrandEvidence) -> Self {
        let (forward_status, forward_score) = orientation(e.forward());
        let (reverse_status, reverse_score) = orientation(e.reverse());
        Self {
            winner: score(e.winner()),
            forward_score,
            reverse_score,
            margin: e.margin().unwrap_or(0) as u64,
            strands: policy_code(e.policy()),
            forward_status,
            reverse_status,
            tied: e.tied().map_or(-1, i32::from),
            has_margin: u32::from(e.margin().is_some()),
            reserved: 0,
        }
    }
}

impl StrandInfo {
    fn failed(error: StrandError) -> Self {
        Self {
            winner: Score {
                score: 0,
                status: Error::from(error) as Status,
                strand: 0,
            },
            forward_score: 0,
            reverse_score: 0,
            margin: 0,
            strands: 0,
            forward_status: 0,
            reverse_status: 0,
            tied: -1,
            has_margin: 0,
            reserved: 0,
        }
    }
}

#[repr(C)]
pub(super) struct WalkInfo {
    pub winner: Score,
    pub alternative_score: u64,
    pub margin: u64,
    pub strands: u32,
    pub alternative_status: u32,
    pub alternative_strand: i32,
    pub tied: i32,
    pub has_margin: u32,
    pub reserved: u32,
}

impl From<WalkEvidence> for WalkInfo {
    fn from(w: WalkEvidence) -> Self {
        let (alternative_status, alternative_strand, alternative_score) = match w.outcome() {
            WalkOutcome::NoHit => (NO_HIT, 0, 0),
            WalkOutcome::Miss => (MISS, 0, 0),
            WalkOutcome::Absent => (ABSENT, 0, 0),
            WalkOutcome::Hit(h) => (HIT, strands::sign(h.strand), h.score as u64),
        };
        Self {
            winner: score(w.winner()),
            alternative_score,
            margin: w.margin().unwrap_or(0) as u64,
            strands: policy_code(w.policy()),
            alternative_status,
            alternative_strand,
            tied: w.tied().map_or(-1, i32::from),
            has_margin: u32::from(w.margin().is_some()),
            reserved: 0,
        }
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_score_evidence(
    graph: *const Graph,
    query: Bytes,
    options: *const Options,
    strands: u32,
    out: *mut StrandInfo,
) -> Status {
    // SAFETY: graph, options and bytes are immutable for the call. The output is exclusive.
    unsafe {
        ffi::output(out, || {
            let mut worker = ffi::options(options)?.graph_worker()?;
            let row = worker
                .strands(strands::policy(strands)?)
                .evidence()
                .score(query.view()?, &ffi::borrow(graph)?.0)?;
            Ok(row.evidence().into())
        })
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_score_many_evidence(
    graph: *const Graph,
    queries: *const Bytes,
    count: usize,
    options: *const Options,
    bounds: *const Bound,
    strands: u32,
    out: *mut StrandInfo,
) -> Status {
    ffi::guard(|| {
        let policy = strands::policy(strands)?;
        // SAFETY: all borrowed arrays and graph stay valid through the join.
        // The caller provides count disjoint writable output slots.
        let (dag, mut worker, items, slots) = unsafe {
            let options = ffi::options(options)?;
            (
                &ffi::borrow(graph)?.0,
                options.graph_worker()?,
                requests(queries, count, options, bounds)?,
                ffi::outputs(out, count)?,
            )
        };
        let rows = worker.strands(policy).evidence().scores_against(items, dag);
        for (dst, answer) in slots.iter_mut().zip(rows) {
            dst.write(match answer {
                Ok(row) => row.evidence().into(),
                Err(e) => StrandInfo::failed(e),
            });
        }
        Ok(())
    })
}

pub(super) struct Report {
    pub winners: Results,
    pub strands: Option<Vec<Result<StrandEvidence>>>,
    pub walks: Option<(Results, Vec<Result<WalkEvidence>>)>,
}

fn slots<T>(n: usize) -> Result<Vec<T>> {
    let mut v = Vec::new();
    v.try_reserve_exact(n).map_err(|_| Error::Overflow)?;
    Ok(v)
}

impl Report {
    fn strand_rows(
        count: usize,
        rows: impl IntoIterator<Item = Result<Selection<StrandPlacement>, StrandError>>,
    ) -> Result<Self> {
        let mut winners = Results::with_capacity(count)?;
        let mut evidence = slots(count)?;
        for row in rows {
            let (winner, result) = match row {
                Ok(row) => {
                    let (winner, strands) = row.into_parts();
                    (Ok(winner), Ok(strands))
                }
                Err(e) => (Err(Error::from(e)), Err(Error::from(e))),
            };
            winners.push(winner)?;
            evidence.push(result);
        }
        Ok(Self {
            winners,
            strands: Some(evidence),
            walks: None,
        })
    }

    fn walk_rows<const KEEP: bool>(
        count: usize,
        rows: impl IntoIterator<Item = Result<WalkResult, StrandError>>,
    ) -> Result<Self> {
        let mut winners = Results::with_capacity(count)?;
        let mut alternatives = Results::with_capacity(count)?;
        let mut walks = slots(count)?;
        let mut strands = KEEP.then(|| slots(count)).transpose()?;
        for row in rows {
            match row {
                Ok(row) => {
                    let (primary, alt, info, comparison) = row.into_parts();
                    winners.push(Ok::<_, Error>(primary))?;
                    alternatives.push(Ok::<_, Error>(alt))?;
                    walks.push(Ok(info));
                    if let Some(rows) = &mut strands {
                        rows.push(Ok(comparison.ok_or(Error::Evidence)?));
                    }
                }
                Err(e) => {
                    let e = Error::from(e);
                    winners.push(Err::<Option<StrandPlacement>, _>(e))?;
                    alternatives.push(Err::<Option<StrandPlacement>, _>(e))?;
                    walks.push(Err(e));
                    if let Some(rows) = &mut strands {
                        rows.push(Err(e));
                    }
                }
            }
        }
        Ok(Self {
            winners,
            strands,
            walks: Some((alternatives, walks)),
        })
    }

    fn single(
        worker: &mut Aligner,
        policy: StrandPolicy,
        flags: u32,
        q: &[u8],
        dag: &Dag,
    ) -> Result<Self> {
        let a = worker.strands(policy);
        // A query error fails the call. A miss is still a complete report.
        match flags {
            STRANDS => Self::strand_rows(1, [Ok(a.evidence().align(q, dag)?)]),
            ALTERNATIVE => Self::walk_rows::<false>(1, [Ok(a.alternatives().align(q, dag)?)]),
            BOTH => Self::walk_rows::<true>(1, [Ok(a.evidence().alternatives().align(q, dag)?)]),
            _ => Err(Error::Options),
        }
    }

    fn many(
        worker: &mut Aligner,
        policy: StrandPolicy,
        flags: u32,
        items: Vec<Request<&[u8]>>,
        dag: &Dag,
    ) -> Result<Self> {
        let a = worker.strands(policy);
        let n = items.len();
        match flags {
            STRANDS => Self::strand_rows(n, a.evidence().alignments_against(items, dag)),
            ALTERNATIVE => {
                Self::walk_rows::<false>(n, a.alternatives().alignments_against(items, dag))
            }
            BOTH => Self::walk_rows::<true>(
                n,
                a.evidence().alternatives().alignments_against(items, dag),
            ),
            _ => Err(Error::Options),
        }
    }

    pub fn comparison(&self, index: usize) -> Result<StrandEvidence> {
        *self
            .strands
            .as_ref()
            .ok_or(Error::Options)?
            .get(index)
            .ok_or(Error::Index)?
    }
    pub fn walk(&self, index: usize) -> Result<WalkEvidence> {
        *self
            .walks
            .as_ref()
            .ok_or(Error::Options)?
            .1
            .get(index)
            .ok_or(Error::Index)?
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_align_report(
    graph: *const Graph,
    query: Bytes,
    options: *const Options,
    strands: u32,
    flags: u32,
    out: *mut *mut Report,
) -> Status {
    // SAFETY: caller lends the inputs for this call and transfers no ownership.
    // A fresh slot receives the report only after complete construction.
    unsafe {
        ffi::handle(out, || {
            let mut worker = ffi::options(options)?.graph_worker()?;
            Report::single(
                &mut worker,
                strands::policy(strands)?,
                flags,
                query.view()?,
                &ffi::borrow(graph)?.0,
            )
        })
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_align_many_report(
    graph: *const Graph,
    queries: *const Bytes,
    count: usize,
    options: *const Options,
    bounds: *const Bound,
    strands: u32,
    flags: u32,
    out: *mut *mut Report,
) -> Status {
    // SAFETY: all descriptors stay immutable through the last join.
    // Only owned data escape in the exclusive output slot.
    unsafe {
        ffi::handle(out, || {
            let policy = strands::policy(strands)?;
            let options = ffi::options(options)?;
            let mut worker = options.graph_worker()?;
            let dag = &ffi::borrow(graph)?.0;
            let items = requests(queries, count, options, bounds)?;
            Report::many(&mut worker, policy, flags, items, dag)
        })
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_report_winners(r: *const Report) -> *const Results {
    // SAFETY: borrowed result remains valid until the report is freed.
    unsafe { ffi::borrow(r) }.map_or(ptr::null(), |r| &r.winners)
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_report_alternatives(
    r: *const Report,
) -> *const Results {
    // SAFETY: caller keeps the report alive for every use of the returned view.
    unsafe { ffi::borrow(r) }
        .ok()
        .and_then(|r| r.walks.as_ref())
        .map_or(ptr::null(), |(rows, _)| rows)
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_report_strands(
    r: *const Report,
    index: usize,
    out: *mut StrandInfo,
) -> Status {
    // SAFETY: report is borrowed only through this copy into exclusive storage.
    unsafe { ffi::output(out, || Ok(ffi::borrow(r)?.comparison(index)?.into())) }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_report_walk(
    r: *const Report,
    index: usize,
    out: *mut WalkInfo,
) -> Status {
    // SAFETY: report is borrowed only through this copy into exclusive storage.
    unsafe { ffi::output(out, || Ok(ffi::borrow(r)?.walk(index)?.into())) }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_report_free(report: *mut Report) {
    // SAFETY: caller returns the owned report after the last borrow, or NULL.
    unsafe { ffi::release(report) }
}
