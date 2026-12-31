use super::{Consensus, ConsensusError, Graph, SINK, SOURCE, accumulate};
use ConsensusError::*;

impl Graph {
    /// Validate a complete walk chosen by the caller and copy its evidence.
    ///
    /// Supply stable byte IDs in forward order, without either endpoint.
    /// Every transition must exist, including the first and last. A walk can
    /// join parts of different reads. Empty input needs the direct edge.
    /// IDs are local to this graph. A bare number from another graph or an
    /// earlier version is interpreted here with the current counts.
    ///
    /// For K IDs and E edges this takes O((K + 1) log(E + 1)) time and
    /// O(K + 1) space for the owned result. It never searches for a substitute.
    ///
    /// # Errors
    /// Returns a [`ConsensusError`] identifying an invalid walk or a storage
    /// or count failure. Edge positions count from zero at the source.
    ///
    /// ```
    /// use bitfront::{graph::Aligner, poa::Graph};
    /// let g = Graph::from_reads([b"AC".as_slice(), b"AGC", b"AC"], &mut Aligner::new(2, 5, 1)?)?;
    /// // max_by_key takes the last tie, so reverse to prefer the first read.
    /// let longest = g.paths().rev().max_by_key(|p| p.len()).unwrap();
    /// let c = g.consensus_from_walk(longest)?;
    /// assert_eq!(c.sequence, b"AGC");
    /// assert_eq!(c.edge_support, [3, 1, 1, 3]);
    /// assert_eq!(c.total_support, 8);
    /// assert_eq!(g.consensus()?.sequence, b"AC");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn consensus_from_walk(&self, ids: &[usize]) -> Result<Consensus, ConsensusError> {
        let limit = self.dag().nodes().len();
        if let Some(&id) = ids.get(limit) {
            return Err(WalkTooLong { position: limit, id });
        }
        let steps = ids.len().checked_add(1).ok_or(InputTooLong)?;
        // Try a consecutive hit when this walk would use at least
        // half the edges. A miss always takes the full search.
        if steps >= self.edges.len().div_ceil(2) {
            self.copy_walk::<true>(ids, steps)
        } else {
            self.copy_walk::<false>(ids, steps)
        }
    }

    fn copy_walk<const PROBE: bool>(
        &self, ids: &[usize], steps: usize,
    ) -> Result<Consensus, ConsensusError> {
        let mut result = Consensus::allocate(steps, 0).map_err(|_| InputTooLong)?;
        let mut from = SOURCE;
        let mut hint = 0;
        for (position, &to) in ids.iter().chain([&SINK]).enumerate() {
            if position < ids.len() && self.node(to).is_none() {
                return Err(InvalidNode { position, id: to });
            }
            // Plan::edges maintains strict pair order. A chain often
            // continues in the next slot. Both IDs must still match.
            let index = if PROBE && self.edges.get(hint)
                .is_some_and(|e| (e.from, e.to) == (from, to))
            {
                hint
            } else {
                self.edges.binary_search_by_key(&(from, to), |e| (e.from, e.to))
                    .map_err(|_| {
                        // All steps increase rank, so a repeat must fail lookup.
                        if ids[..position].contains(&to) {
                            RepeatedNode { position, id: to }
                        } else {
                            MissingEdge { position, from, to }
                        }
                    })?
            };
            hint = index + 1;
            let edge = self.edges[index];
            result.total_support = accumulate(result.total_support, edge.support)
                .map_err(|_| InputTooLong)?;
            result.push(self, edge);
            from = to;
        }
        Ok(result)
    }
}
