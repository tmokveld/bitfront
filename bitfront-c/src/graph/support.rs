//! New, explicitly mutable table handles. The caller owns the graph and
//! keeps it alive until after the last table is returned to this library.
use super::{
    Bound, Bytes, Error, Graph, Options, Results, Status, descriptors, ffi,
    report::{Report, policy_code},
    strands,
};
use crate::OK;
use bitfront::graph::{
    Dag, io,
    support::{self, Filter, Support},
};
use std::ops::Deref;

// Do not manufacture a 'static reference. Every DAG borrow is limited
// to the current use of the table, including the last worker join.
struct GraphRef(*const Graph);

impl Deref for GraphRef {
    type Target = Dag;
    fn deref(&self) -> &Dag {
        // SAFETY: the constructor validated the pointer. The header requires
        // that this immutable graph outlive the table, even between calls.
        unsafe { &(*self.0).0 }
    }
}

pub(super) struct Table(Support<GraphRef>);

impl From<support::Error> for Error {
    fn from(e: support::Error) -> Self {
        match e {
            support::Error::MissingEvidence | support::Error::Incompatible => Self::Evidence,
            support::Error::Replay(io::Error::TooLarge) | support::Error::Overflow => {
                Self::Overflow
            }
            support::Error::Replay(_) => Self::Evidence,
            support::Error::Alignment(e) => e.into(),
        }
    }
}

#[repr(C)]
pub(super) struct Summary {
    pub reads: u64,
    pub accepted: u64,
    pub misses: u64,
    pub unpaired: u64,
    pub excluded: u64,
    pub visits: u64,
    pub traversals: u64,
    pub strand_ties: u64,
    pub walk_ties: u64,
    pub vertex_count: usize,
    pub edge_count: usize,
    pub strands: u32,
    pub filter: u32,
    pub has_strand_ties: u32,
    pub has_walk_ties: u32,
}

#[repr(C)]
pub(super) struct Vertex {
    pub id: usize,
    pub matches: u64,
    pub mismatches: u64,
    pub deletions: u64,
}

#[repr(C)]
pub(super) struct Edge {
    pub from: usize,
    pub to: usize,
    pub traversals: u64,
}

#[repr(C)]
pub(super) struct Progress {
    pub processed: usize,
    pub status: Status,
    pub reserved: u32,
}

const CANONICAL: u32 = 0;
const EXCLUDE_STRAND: u32 = 1;
const EXCLUDE_WALK: u32 = 2;
const EXCLUDE_TIES: u32 = 3;

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_support_new(
    graph: *const Graph,
    strands: u32,
    filter: u32,
    out: *mut *mut Table,
) -> Status {
    // SAFETY: a fresh output and a live, immutable graph. The caller must
    // keep the graph alive until bitfront_graph_support_free returns.
    unsafe {
        ffi::handle(out, || {
            ffi::borrow(graph)?;
            let policy = strands::policy(strands)?;
            let filter = match filter {
                CANONICAL => Filter::Canonical,
                EXCLUDE_STRAND => Filter::ExcludeStrandTies,
                EXCLUDE_WALK => Filter::ExcludeWalkTies,
                EXCLUDE_TIES => Filter::ExcludeTies,
                _ => return Err(Error::Options),
            };
            if filter.needs_strands() && policy != bitfront::graph::StrandPolicy::Both {
                return Err(Error::Options);
            }
            Ok(Table(Support::new(GraphRef(graph), policy, filter)?))
        })
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_support_observe(
    table: *mut Table,
    query: Bytes,
    results: *const Results,
    index: usize,
) -> Status {
    ffi::guard(|| {
        // SAFETY: the caller provides exclusive table access, with both the
        // query and any result view borrowed for this observation only.
        unsafe {
            let table = &mut ffi::exclusive(table)?.0;
            let hit = if results.is_null() {
                if index != 0 {
                    return Err(Error::Index);
                }
                None
            } else {
                ffi::borrow(results)?.placement(index)?
            };
            table.observe(query.view()?, hit, None)?;
        }
        Ok(())
    })
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_support_observe_report(
    table: *mut Table,
    query: Bytes,
    report: *const Report,
    index: usize,
) -> Status {
    ffi::guard(|| {
        // SAFETY: the mutable handle is exclusive. No part of the input
        // query or immutable report is retained on return.
        let (table, q, r) = unsafe {
            (
                &mut ffi::exclusive(table)?.0,
                query.view()?,
                ffi::borrow(report)?,
            )
        };
        let winner = r.winners.placement(index)?;
        let strands = r
            .strands
            .as_ref()
            .map(|_| r.comparison(index))
            .transpose()?;
        match &r.walks {
            Some((alternatives, _)) => table.observe_parts(
                q,
                winner,
                alternatives.placement(index)?,
                r.walk(index)?,
                strands,
            )?,
            None => table.observe(q, winner, strands)?,
        }
        Ok(())
    })
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_support_align(
    table: *mut Table,
    query: Bytes,
    options: *const Options,
) -> Status {
    ffi::guard(|| {
        // SAFETY: caller lends immutable options and bytes, exclusively
        // lending the table through the complete alignment and update.
        unsafe {
            let mut worker = ffi::options(options)?.graph_worker()?;
            ffi::exclusive(table)?.0.align(&mut worker, query.view()?)?;
        }
        Ok(())
    })
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_support_align_many(
    table: *mut Table,
    queries: *const Bytes,
    count: usize,
    options: *const Options,
    bounds: *const Bound,
    out: *mut Progress,
) -> Status {
    // SAFETY: exclusive table and progress slot. Borrow graph, options
    // and all descriptors and query buffers until all workers join.
    unsafe {
        ffi::output(out, || {
            let table = &mut ffi::exclusive(table)?.0;
            let options = ffi::options(options)?;
            let mut worker = options.graph_worker()?;
            let records = descriptors(queries, count, options, bounds)?;
            for item in records.clone() {
                item?;
            }
            // The preflight above used the same immutable descriptors.
            // Only safe byte slices enter the workers.
            let items = records.map(|q| q.expect("validated graph query"));
            Ok(match table.align_stream(&mut worker, items) {
                Ok(()) => Progress {
                    processed: count,
                    status: OK,
                    reserved: 0,
                },
                Err(e) => Progress {
                    processed: e.index as usize,
                    status: Error::from(e.error) as Status,
                    reserved: 0,
                },
            })
        })
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_support_totals(
    table: *const Table,
    out: *mut Summary,
) -> Status {
    // SAFETY: caller keeps the table immutable and the output exclusive.
    unsafe {
        ffi::output(out, || {
            let table = &ffi::borrow(table)?.0;
            let t = table.totals();
            Ok(Summary {
                reads: t.reads,
                accepted: t.accepted,
                misses: t.misses,
                unpaired: t.unpaired,
                excluded: t.excluded,
                visits: t.visits,
                traversals: t.traversals,
                strand_ties: t.strand_ties.unwrap_or(0),
                walk_ties: t.walk_ties.unwrap_or(0),
                vertex_count: table.vertices().len(),
                edge_count: table.edges().len(),
                strands: policy_code(table.strands()),
                filter: match table.filter() {
                    Filter::Canonical => CANONICAL,
                    Filter::ExcludeStrandTies => EXCLUDE_STRAND,
                    Filter::ExcludeWalkTies => EXCLUDE_WALK,
                    Filter::ExcludeTies => EXCLUDE_TIES,
                },
                has_strand_ties: u32::from(t.strand_ties.is_some()),
                has_walk_ties: u32::from(t.walk_ties.is_some()),
            })
        })
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_support_vertex(
    table: *const Table,
    index: usize,
    out: *mut Vertex,
) -> Status {
    // SAFETY: caller lends the table read-only and provides an exclusive slot.
    unsafe {
        ffi::output(out, || {
            let v = ffi::borrow(table)?
                .0
                .vertices()
                .nth(index)
                .ok_or(Error::Index)?;
            Ok(Vertex {
                id: v.id,
                matches: v.matches,
                mismatches: v.mismatches,
                deletions: v.deletions,
            })
        })
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_support_edge(
    table: *const Table,
    index: usize,
    out: *mut Edge,
) -> Status {
    // SAFETY: caller lends the table read-only and provides an exclusive slot.
    unsafe {
        ffi::output(out, || {
            let e = ffi::borrow(table)?
                .0
                .edges()
                .nth(index)
                .ok_or(Error::Index)?;
            Ok(Edge {
                from: e.from,
                to: e.to,
                traversals: e.traversals,
            })
        })
    }
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_support_merge(
    table: *mut Table,
    other: *const Table,
) -> Status {
    ffi::guard(|| {
        if !table.is_null() && std::ptr::eq(table, other) {
            return Err(Error::Evidence);
        }
        // SAFETY: different live handles, table exclusive and other read-only.
        unsafe {
            ffi::exclusive(table)?.0.merge(&ffi::borrow(other)?.0)?;
        }
        Ok(())
    })
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_support_clear(table: *mut Table) -> Status {
    ffi::guard(|| {
        // SAFETY: exclusive table access for this call.
        unsafe { ffi::exclusive(table)?.0.clear() }
        Ok(())
    })
}

#[unsafe(no_mangle)]
pub(super) unsafe extern "C" fn bitfront_graph_support_free(table: *mut Table) {
    // SAFETY: caller returns the table once, before freeing its graph, or passes NULL.
    unsafe { ffi::release(table) }
}
