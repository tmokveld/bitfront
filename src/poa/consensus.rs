//! Supported walks and read-only extraction of their original evidence.

use super::{Edge, Error, Graph, reserved};
use crate::graph::{SINK, SOURCE};
use std::cmp::Reverse;

mod error;
mod robust;
mod score;
mod walk;

pub use error::ConsensusError;
pub use robust::{TemplateEstimator, TemplateReads, estimate_template};
pub use score::{ConsensusMethod, ConsensusWeights};

/// A supported path and its evidence at the time of extraction.
///
/// The result owns its buffers. Later reads can change the graph's counts
/// and consensus without changing this result.
#[derive(Debug, PartialEq, Eq)]
pub struct Consensus {
    /// Literal bytes in forward order.
    pub sequence: Vec<u8>,
    /// Stable byte node IDs in forward order, excluding source and sink.
    pub walk: Vec<usize>,
    /// Traversal counts in order from source through the walk to sink.
    /// One per edge, so an empty walk has one count.
    pub edge_support: Vec<usize>,
    /// Sum of the selected edge counts, including both endpoint transitions
    /// or the single direct transition. This is not a confidence score.
    pub total_support: u128,
}

impl Consensus {
    #[inline(always)]
    fn allocate(steps: usize, total_support: u128) -> Result<Self, Error> {
        // Every complete path includes at least the edge into the sink.
        let bytes = steps.checked_sub(1).ok_or(Error::InvalidGraph)?;
        Ok(Self {
            walk: reserved(bytes)?,
            sequence: reserved(bytes)?,
            edge_support: reserved(steps)?,
            total_support,
        })
    }

    // Append the origin of each real edge and its unmodified count.
    #[inline(always)]
    fn push(&mut self, graph: &Graph, edge: Edge) {
        self.edge_support.push(edge.support);
        if edge.from != SOURCE {
            self.walk.push(edge.from);
            self.sequence.push(graph.node(edge.from).unwrap().byte);
        }
    }
}

fn accumulate(prefix: u128, count: usize) -> Result<u128, Error> {
    prefix.checked_add(count as u128).ok_or(Error::InputTooLong)
}

// IDs are dense starting at 1. Use the last slot for the unlabelled sink.
// Index the actual supported edges without assuming any enumeration order.
#[inline(always)]
fn incoming(g: &Graph) -> Result<(Vec<usize>, Vec<usize>), Error> {
    let slots = g.dag().nodes().len().checked_add(2).ok_or(Error::InputTooLong)?;
    let sink = slots - 1;
    let end = g.edges.len();
    let mut incoming = reserved(slots)?;
    incoming.resize(slots, end);
    let mut next = reserved(end)?;
    for (i, edge) in g.edges.iter().enumerate() {
        let v = if edge.to == SINK { sink } else { edge.to };
        next.push(incoming[v]);
        incoming[v] = i;
    }

    Ok((incoming, next))
}

fn select(g: &Graph) -> Result<(Vec<usize>, u128), Error> {
    let (mut incoming, next) = incoming(g)?;
    let slots = incoming.len();
    let sink = slots - 1;
    let end = g.edges.len();
    let mut total = reserved(slots)?;
    total.resize(slots, 0u128);
    for v in g.dag().nodes().map(|(id, _)| id).chain([sink]) {
        let key = |i: usize| {
            let e = g.edges[i];
            (e.support, total[e.from], Reverse(e.from))
        };
        // Every vertex except the source has at least one incoming edge.
        let mut best = incoming[v];
        let mut i = next[best];
        while i != end {
            if key(i) > key(best) { best = i; }
            i = next[i];
        }
        let e = g.edges[best];
        total[v] = accumulate(total[e.from], e.support)?;
        // Finished this list. Only the winning edge is needed for recovery.
        incoming[v] = best;
    }
    Ok((incoming, total[sink]))
}

impl Graph {
    /// Select one deterministic support-based consensus path.
    ///
    /// Start with accumulated support zero at the source. At every vertex
    /// including the sink, prefer the most traversed incoming edge. On ties
    /// prefer the predecessor with the greater accumulated support, then
    /// the smaller stable ID. Add the selected edge count to that predecessor's
    /// accumulated support. Follow these choices back from the sink.
    ///
    /// A direct source-to-sink edge wins if it is the only choice or
    /// strictly more frequent than each other final edge. A tied nonempty
    /// path has positive predecessor support and wins over the empty path.
    ///
    /// This heuristic may recombine reads. It does not maximize the sum of
    /// edge supports or estimate confidence. It takes O(V + E) time and temporary
    /// space for V byte nodes and E edges. The owned output takes O(K + 1)
    /// space for K selected byte nodes. No scratch is retained.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if storage or counts cannot be accommodated.
    pub fn consensus(&self) -> Result<Consensus, Error> {
        let (selected, total_support) = select(self)?;
        self.recover(&selected, Some(total_support))
    }

    // Incoming already computed the checked total. For other objectives
    // sum the original counts on the pass that sizes the result. Keep
    // the two loops specialized so the default does no extra work.
    #[inline(always)]
    fn recover(&self, selected: &[usize], total: Option<u128>) -> Result<Consensus, Error> {
        let backward = || {
            let mut v = selected.len() - 1;
            std::iter::from_fn(move || {
                if v == SOURCE { return None; }
                let edge = self.edges[selected[v]];
                v = edge.from;
                Some(edge)
            })
        };
        // Even the empty path has one edge. Size the result to the walk,
        // which can be much shorter than the graph.
        let (steps, total) = match total {
            Some(sum) => (backward().count(), sum),
            None => backward().try_fold((0, 0), |(n, sum), e| {
                // Each step descends in rank, hence at most V + 1 steps.
                Ok::<_, Error>((n + 1, accumulate(sum, e.support)?))
            })?,
        };
        let mut result = Consensus::allocate(steps, total)?;
        for edge in backward() { result.push(self, edge); }
        result.sequence.reverse();
        result.walk.reverse();
        result.edge_support.reverse();
        Ok(result)
    }
}

#[test]
fn checked_support_sum() {
    assert_eq!(accumulate(u128::MAX - 1, 1), Ok(u128::MAX));
    assert_eq!(accumulate(u128::MAX, 1), Err(Error::InputTooLong));
}
