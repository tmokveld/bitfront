//! One choice per vertex, including the sink. No alignment scores enter
//! the decision and the supported graph does not change.

use super::{Error, Graph, reserved};
use crate::graph::{SINK, SOURCE};
use std::cmp::Reverse;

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

fn accumulate(prefix: u128, count: usize) -> Result<u128, Error> {
    prefix.checked_add(count as u128).ok_or(Error::InputTooLong)
}

// IDs are dense starting at 1. Use the last slot for the unlabelled sink.
// Index the actual supported edges without assuming any enumeration order.
fn select(g: &Graph) -> Result<(Vec<usize>, u128), Error> {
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
        let selected = selected.as_slice();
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
        let steps = backward().count();
        let mut walk = reserved(steps - 1)?;
        let mut sequence = reserved(steps - 1)?;
        let mut edge_support = reserved(steps)?;
        for edge in backward() {
            edge_support.push(edge.support);
            if edge.from != SOURCE {
                walk.push(edge.from);
                sequence.push(self.node(edge.from).unwrap().byte);
            }
        }
        sequence.reverse();
        walk.reverse();
        edge_support.reverse();
        Ok(Consensus { sequence, walk, edge_support, total_support })
    }
}

#[test]
fn checked_support_sum() {
    assert_eq!(accumulate(u128::MAX - 1, 1), Ok(u128::MAX));
    assert_eq!(accumulate(u128::MAX, 1), Err(Error::InputTooLong));
}
