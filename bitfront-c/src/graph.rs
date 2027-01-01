//! Immutable graph handles. Each call owns its worker cache. The graph
//! never stores a query pointer, configuration or mutable solver state.

use crate::{Bytes, Error, Options, Result, ScoreResult, Status, ffi, flag, word};
use bitfront::{
    affine::Gap,
    graph::{
        self, Dag, FreeEnds,
        batch::{self, Aligner, Mode, Request, Scoring},
        io::{self, Target},
    },
};
use results::{Hit, Results, Run};

mod report;
mod results;
mod strands;
mod support;

struct Graph(Dag);

#[repr(C)]
struct Node {
    id: usize,
    byte: u8,
}

#[repr(C)]
struct Edge {
    from: usize,
    to: usize,
}

#[repr(C)]
struct Bound {
    cutoff: u64,
    has_cutoff: u32,
    reserved: u32,
}

impl Graph {
    fn new(nodes: &[Node], edges: &[Edge]) -> Result<Self> {
        let mut labels = Vec::new();
        labels
            .try_reserve_exact(nodes.len())
            .map_err(|_| Error::Overflow)?;
        labels.extend(nodes.iter().map(|n| (n.id, n.byte)));
        let mut links = Vec::new();
        links
            .try_reserve_exact(edges.len())
            .map_err(|_| Error::Overflow)?;
        links.extend(edges.iter().map(|e| (e.from, e.to)));
        Ok(Self(Dag::new(&labels, &links)?))
    }

    fn read(data: &[u8]) -> Result<Self> {
        let target = Target::read(data).map_err(|e| match e {
            io::Error::TooLarge => Error::Overflow,
            _ => Error::Graph,
        })?;
        Ok(Self(target.into_dag()))
    }
}

impl From<graph::Error> for Error {
    fn from(e: graph::Error) -> Self {
        match e {
            graph::Error::InvalidGraph => Self::Graph,
            graph::Error::InvalidPenalties => Self::Options,
            graph::Error::InputTooLong | graph::Error::ScoreOverflow => Self::Overflow,
        }
    }
}

impl From<batch::Error> for Error {
    fn from(e: batch::Error) -> Self {
        match e {
            batch::Error::InvalidFreeEnds => Self::Options,
            batch::Error::Alignment(e) => e.into(),
        }
    }
}

fn cutoff(enabled: u32, value: u64) -> Result<Option<usize>> {
    flag(enabled)?.then(|| word(value)).transpose()
}

impl Options {
    fn graph_worker(self) -> Result<Aligner> {
        let mode = match self.mode {
            0 => Mode::Global,
            1 => Mode::Prefix,
            3 => Mode::Infix,
            4 => Mode::Local {
                reward: if self.scoring == 0 {
                    2
                } else {
                    word(self.reward)?
                },
            },
            5 if self.scoring != 0 => Mode::Overlap(FreeEnds {
                query_prefix: self.query_prefix,
                query_suffix: self.query_suffix,
                graph_prefix: self.target_prefix,
                graph_suffix: self.target_suffix,
            }),
            _ => return Err(Error::Options),
        };
        let (mismatch, gap, second_gap) = match self.scoring {
            0 => (
                1,
                Gap {
                    open: 0,
                    extend: if self.mode == 4 { 2 } else { 1 },
                },
                None,
            ),
            1 | 2 => {
                let gap = Gap {
                    open: word(self.gap_open)?,
                    extend: word(self.gap_extend)?,
                };
                let second = if self.scoring == 2 {
                    Some(Gap {
                        open: word(self.second_gap_open)?,
                        extend: word(self.second_gap_extend)?,
                    })
                } else {
                    None
                };
                (word(self.mismatch)?, gap, second)
            }
            _ => return Err(Error::Options),
        };
        Ok(Aligner::new(Scoring {
            mode,
            mismatch,
            gap,
            second_gap,
            bound: cutoff(self.has_cutoff, self.cutoff)?,
        })?)
    }
}

// Validate every descriptor before starting workers or publishing a slot.
// Only safe borrowed byte slices travel through Rayon.
unsafe fn requests<'a>(
    queries: *const Bytes,
    count: usize,
    options: Options,
    bounds: *const Bound,
) -> Result<Vec<Request<&'a [u8]>>> {
    // SAFETY: arrays and all nested buffers remain immutable until return.
    let queries = unsafe { descriptors(queries, count, options, bounds)? };
    let mut items = Vec::new();
    items
        .try_reserve_exact(count)
        .map_err(|_| Error::Overflow)?;
    for query in queries {
        items.push(query?);
    }
    Ok(items)
}

// Lazy decoding lets a counter preflight the entire array before the
// first update, then borrow only a delivery window of converted requests.
#[inline]
unsafe fn descriptors<'a>(
    queries: *const Bytes,
    count: usize,
    options: Options,
    bounds: *const Bound,
) -> Result<impl ExactSizeIterator<Item = Result<Request<&'a [u8]>>> + Clone> {
    // SAFETY: the descriptor array and optional bounds live for this call.
    let queries = unsafe { ffi::array(queries, count)? };
    let bounds = if bounds.is_null() {
        None
    } else {
        if options.has_cutoff != 0 {
            return Err(Error::Options);
        }
        // SAFETY: a non-null bounds array has count initialized entries.
        Some(unsafe { ffi::array(bounds, count)? })
    };
    let shared = cutoff(options.has_cutoff, options.cutoff)?;
    Ok(queries.iter().enumerate().map(move |(i, query)| {
        let bound = if let Some(all) = bounds {
            let b = &all[i];
            if b.reserved != 0 {
                return Err(Error::Options);
            }
            cutoff(b.has_cutoff, b.cutoff)?
        } else {
            shared
        };
        // SAFETY: each caller-owned sequence remains immutable through return.
        Ok(Request::new(unsafe { query.view()? }, bound))
    }))
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_new(
    nodes: *const Node,
    node_count: usize,
    edges: *const Edge,
    edge_count: usize,
    out: *mut *mut Graph,
) -> Status {
    // SAFETY: arrays are borrowed only for construction, output is a fresh slot.
    unsafe {
        ffi::handle(out, || {
            Graph::new(
                ffi::array(nodes, node_count)?,
                ffi::array(edges, edge_count)?,
            )
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_read(data: Bytes, out: *mut *mut Graph) -> Status {
    // SAFETY: borrowed input is fully decoded before transferring ownership.
    unsafe { ffi::handle(out, || Graph::read(data.view()?)) }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_free(graph: *mut Graph) {
    // SAFETY: caller returns a live owned graph once after last use, or NULL.
    unsafe { ffi::release(graph) }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_score(
    graph: *const Graph,
    query: Bytes,
    options: *const Options,
    out: *mut u64,
) -> Status {
    // SAFETY: all borrowed inputs outlive the call. Output is exclusive.
    unsafe {
        ffi::output(out, || {
            let mut worker = ffi::options(options)?.graph_worker()?;
            let dag = &ffi::borrow(graph)?.0;
            let answers = worker.score_batch(&[query.view()?], dag);
            Ok(answers[0]?.ok_or(Error::Miss)? as u64)
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_align(
    graph: *const Graph,
    query: Bytes,
    options: *const Options,
    out: *mut *mut Results,
) -> Status {
    // SAFETY: graph, query and options live through traceback. The result owns
    // all its data and the output slot is exclusive.
    unsafe {
        ffi::handle(out, || {
            let mut worker = ffi::options(options)?.graph_worker()?;
            let answers = worker.align_batch(&[query.view()?], &ffi::borrow(graph)?.0);
            answers[0]
                .as_ref()
                .map_err(|e| *e)?
                .as_ref()
                .ok_or(Error::Miss)?;
            Results::new(answers)
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_score_many(
    graph: *const Graph,
    queries: *const Bytes,
    count: usize,
    options: *const Options,
    bounds: *const Bound,
    out: *mut ScoreResult,
) -> Status {
    ffi::guard(|| {
        // SAFETY: caller's input arrays and graph remain immutable. Each
        // uninitialized output slot is exclusive until all workers have joined.
        let (dag, mut worker, items, slots) = unsafe {
            let options = ffi::options(options)?;
            (
                &ffi::borrow(graph)?.0,
                options.graph_worker()?,
                requests(queries, count, options, bounds)?,
                ffi::outputs(out, count)?,
            )
        };
        for (dst, answer) in slots.iter_mut().zip(worker.score_batch(&items, dag)) {
            dst.write(match answer {
                Ok(score) => score.into(),
                Err(e) => ScoreResult {
                    score: 0,
                    status: Error::from(e) as Status,
                    reserved: 0,
                },
            });
        }
        Ok(())
    })
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_align_many(
    graph: *const Graph,
    queries: *const Bytes,
    count: usize,
    options: *const Options,
    bounds: *const Bound,
    out: *mut *mut Results,
) -> Status {
    // SAFETY: graph and input storage are live until workers finish. Only
    // fully constructed owned results can escape into the fresh output slot.
    unsafe {
        ffi::handle(out, || {
            let options = ffi::options(options)?;
            let mut worker = options.graph_worker()?;
            let dag = &ffi::borrow(graph)?.0;
            let items = requests(queries, count, options, bounds)?;
            Results::new(worker.align_batch(&items, dag))
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_results_count(results: *const Results) -> usize {
    // SAFETY: caller lends a live immutable handle or NULL.
    unsafe { ffi::borrow(results) }.map_or(0, Results::len)
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_results_get(
    results: *const Results,
    index: usize,
    out: *mut Hit,
) -> Status {
    // SAFETY: handle stays live through use of the borrowed CIGAR.
    unsafe { ffi::output(out, || ffi::borrow(results)?.get(index)) }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_results_vertex(
    results: *const Results,
    index: usize,
    position: usize,
    out: *mut usize,
) -> Status {
    // SAFETY: caller lends an immutable result and an exclusive output.
    unsafe { ffi::output(out, || ffi::borrow(results)?.vertex(index, position)) }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_results_run(
    results: *const Results,
    index: usize,
    position: usize,
    out: *mut Run,
) -> Status {
    // SAFETY: checked access copies an operation into caller-owned storage.
    unsafe { ffi::output(out, || ffi::borrow(results)?.run(index, position)) }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_graph_results_free(results: *mut Results) {
    // SAFETY: ownership returns once after all borrowed CIGARs expire, or NULL.
    unsafe { ffi::release(results) }
}

#[cfg(test)]
mod tests;
