//! Additive objectives. Reachability is independent of the signed value.
use super::{Consensus, ConsensusError, Edge, Graph, Reverse, SOURCE, incoming};
use crate::graph::reserved;
use ConsensusError::{InputTooLong, NoPath, ScoreOverflow, Scorer};

/// Choose how to select a complete supported walk, including both endpoint edges.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
#[non_exhaustive]
pub enum ConsensusMethod {
    /// The local incoming-edge rule used by [`Graph::consensus`].
    #[default]
    Incoming,
    /// Maximize the sum of the edge traversal counts.
    HeaviestPath,
    /// Maximize a signed sum over edges meeting a support threshold.
    Weighted(ConsensusWeights),
    /// Estimate one common byte string from the complete read histories,
    /// then choose a supported walk. This slower, bounded heuristic can
    /// help with short insertions, deletions and repeated symbols. It can
    /// also amplify systematic errors, duplicates and shifts. Input order
    /// matters. The heuristic may evolve between releases.
    ///
    /// Accepts up to 512 reads, 131,072 total bytes and 18,432 bytes per
    /// read. Further dimensional limits apply. See [`Graph::consensus_with`].
    Robust,
}

/// Settings for [`ConsensusMethod::Weighted`]. An eligible edge contributes
/// `edge_weight * edge.support + node_weight * destination.support`.
/// The sink has zero node support. A visited byte contributes exactly once.
///
/// Defaults (1, 0, 0) reproduce [`ConsensusMethod::HeaviestPath`].
/// Summing positive counts can favor a long, lightly supported insertion.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ConsensusWeights {
    /// Multiplier for each edge traversal, including endpoint edges.
    pub edge_weight: i64,
    /// Multiplier for each visit to the destination byte.
    pub node_weight: i64,
    /// Keep only edges with at least this many traversals, including at endpoints.
    pub min_edge_support: usize,
}

impl Default for ConsensusWeights {
    fn default() -> Self {
        Self { edge_weight: 1, node_weight: 0, min_edge_support: 0 }
    }
}

impl ConsensusWeights {
    fn score(self, graph: &Graph, edge: Edge) -> Result<Option<i128>, ConsensusError> {
        if edge.support < self.min_edge_support { return Ok(None); }
        let node = graph.node(edge.to).map_or(0, |v| v.support);
        let a = i128::from(self.edge_weight).checked_mul(edge.support as i128).ok_or(ScoreOverflow)?;
        let b = i128::from(self.node_weight).checked_mul(node as i128).ok_or(ScoreOverflow)?;
        Ok(Some(a.checked_add(b).ok_or(ScoreOverflow)?))
    }
}

impl Graph {
    /// Apply a named rule. The additive methods prefer the smaller stable
    /// predecessor ID on an equal total, recursively from sink to source.
    /// All methods keep the original traversal counts in the result and use
    /// O(V + E) time and temporary space for V byte nodes and E edges,
    /// except [`ConsensusMethod::Robust`]. Robust additionally reads the
    /// original paths, estimates and compares whole words, and aligns
    /// proposals back to this graph. For a longest read or incoming walk
    /// of length L and N observations, it requires N × columns ≤ 32 million
    /// and V × (L + 1) ≤ 300 million. Drafts are limited separately.
    /// Selection never changes the graph or its traversal counts.
    ///
    /// # Errors
    /// Returns [`ConsensusError::NoPath`] if no complete path qualifies,
    /// [`ConsensusError::ScoreOverflow`] on a checked i128 score overflow,
    /// [`ConsensusError::RobustLimit`] for a refused robust request, or
    /// [`ConsensusError::InputTooLong`] for count or storage limits.
    ///
    /// ```
    /// use bitfront::{graph::Aligner, poa::{ConsensusMethod, Graph}};
    /// let mut a = Aligner::new(2, 5, 1)?;
    /// let g = Graph::from_reads(["A", "A", "A", "BCD", "BCD"], &mut a)?;
    /// assert_eq!(g.consensus()?.sequence, b"A");
    /// assert_eq!(g.consensus_with(ConsensusMethod::HeaviestPath)?.sequence, b"BCD");
    /// let copies = Graph::from_reads(["AAA", "AA", "AAAA"], &mut a)?;
    /// assert_eq!(copies.consensus()?.sequence, b"AAAA");
    /// assert_eq!(copies.consensus_with(ConsensusMethod::Robust)?.sequence, b"AAA");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn consensus_with(&self, method: ConsensusMethod) -> Result<Consensus, ConsensusError> {
        match method {
            ConsensusMethod::Incoming => self.consensus().map_err(|_| InputTooLong),
            ConsensusMethod::HeaviestPath => self.consensus_by(|e| Some(e.support as i128)),
            ConsensusMethod::Weighted(weights) => self.maximize(|e| weights.score(self, e)),
            ConsensusMethod::Robust => super::robust::select(self),
        }
    }

    /// Maximize the sum of caller-supplied scores over a complete walk.
    /// Return `None` to exclude an edge. Zero and negative scores are legal.
    /// Use [`Self::node`] on either stable ID for byte, column and node support.
    ///
    /// Visit destinations in [`Self::dag`] node order, then the sink. For
    /// each destination visit predecessors in decreasing stable ID order.
    /// Score each edge once, even if its predecessor is unreachable, stopping
    /// on the first error. Recovery never calls the scorer. For reproducibility
    /// assign a fixed score to each pair. Ties and costs are as for
    /// [`Self::consensus_with`] plus the cost of scoring the edges.
    ///
    /// # Errors
    /// As for [`Self::consensus_with`]. Checked addition applies to every
    /// allowed offer from a reachable predecessor, including losing offers.
    ///
    /// ```
    /// use bitfront::{graph::Aligner, poa::Graph};
    /// let mut a = Aligner::new(2, 5, 1)?;
    /// let g = Graph::from_reads(["A", "A", "A", "BCD", "BCD"], &mut a)?;
    /// let c = g.consensus_by(|edge| Some((edge.support as i128).pow(2)))?;
    /// assert_eq!(c.sequence, b"A"); // 18 beats 16
    /// assert_eq!(c.edge_support, [3, 3]);
    /// assert_eq!(c.total_support, 6);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn consensus_by(
        &self, mut score: impl FnMut(Edge) -> Option<i128>,
    ) -> Result<Consensus, ConsensusError> {
        self.maximize(|edge| Ok(score(edge)))
    }

    /// Like [`Self::consensus_by`], with a fallible caller.
    ///
    /// # Errors
    /// [`ConsensusError::Scorer`] preserves the failing edge and caller's
    /// error. Other failures are the same as for [`Self::consensus_by`].
    pub fn try_consensus_by<E>(
        &self, mut score: impl FnMut(Edge) -> Result<Option<i128>, E>,
    ) -> Result<Consensus, ConsensusError<E>> {
        self.maximize(|edge| score(edge).map_err(|error| Scorer { edge, error }))
    }

    fn maximize<E>(
        &self, mut score: impl FnMut(Edge) -> Result<Option<i128>, ConsensusError<E>>,
    ) -> Result<Consensus, ConsensusError<E>> {
        let (mut head, next) = incoming(self).map_err(|_| InputTooLong)?;
        let end = self.edges.len();
        let sink = head.len() - 1;
        let mut total = reserved(head.len()).map_err(|_| InputTooLong)?;
        total.resize(head.len(), 0i128);
        for v in self.dag().nodes().map(|(id, _)| id).chain([sink]) {
            // Each earlier head is now the winning edge or end if unreachable.
            // Inserting edges at the head reverses the private (from, to) order.
            let mut i = head[v];
            let mut best = end;
            while i != end {
                let edge = self.edges[i];
                let p = edge.from;
                if let Some(value) = score(edge)?
                    && (p == SOURCE || head[p] != end)
                {
                    let offer = total[p].checked_add(value).ok_or(ScoreOverflow)?;
                    if best == end || (offer, Reverse(p)) > (total[v], Reverse(self.edges[best].from)) {
                        total[v] = offer;
                        best = i;
                    }
                }
                i = next[i];
            }
            head[v] = best;
        }
        if head[sink] == end { return Err(NoPath); }
        drop(total);
        drop(next);
        self.recover(&head, None).map_err(|_| InputTooLong)
    }
}
