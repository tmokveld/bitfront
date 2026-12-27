//! Preparation uses temporary slots in ID order. Only dense topological ranks
//! and the mapping back to stable IDs survive in the immutable snapshot.

use super::{Error, SINK, SOURCE};
use Error::InvalidGraph;

/// An immutable prepared directed acyclic graph of literal bytes.
///
/// Each byte has a stable caller-supplied ID. The graph owns its labels
/// and topology. The maximum ID does not determine storage size.
#[derive(Debug)]
pub struct Dag {
    // Byte ranks 1..=nodes.len(). Rank 0 is the source. The sink has a
    // predecessor list but costs no space in the score rows.
    nodes: Vec<(usize, u8)>,
    offsets: Vec<usize>,
    predecessors: Vec<usize>,
}

pub(crate) fn reserved<T>(len: usize) -> Result<Vec<T>, Error> {
    let mut v = Vec::new();
    v.try_reserve_exact(len)?;
    Ok(v)
}

fn counts(len: usize) -> Result<Vec<usize>, Error> {
    let mut v = reserved(len)?;
    v.resize(len, 0);
    Ok(v)
}

impl Dag {
    /// Prepare `(id, byte)` nodes and `(from, to)` edges in any order.
    /// O((V + E) log(V + E)) time and O(V + E) space.
    ///
    /// Supply both endpoint transitions explicitly. Only a direct edge
    /// from [`SOURCE`] to [`SINK`] admits an empty path. Endpoint edges can
    /// coexist with ordinary predecessors and successors.
    ///
    /// # Errors
    /// [`Error::InvalidGraph`] for duplicate IDs or edges, unknown IDs,
    /// reserved byte IDs, edges entering the source or leaving the sink,
    /// cycles, no complete path, or nodes outside every complete path.
    /// [`Error::InputTooLong`] if required storage cannot be accommodated.
    pub fn new(nodes: &[(usize, u8)], edges: &[(usize, usize)]) -> Result<Self, Error> {
        Self::prepare(nodes.iter().copied(), edges.iter().copied())
    }

    // POA can supply its stable IDs without materializing two more lists.
    pub(crate) fn prepare(
        nodes: impl ExactSizeIterator<Item = (usize, u8)>,
        edges: impl ExactSizeIterator<Item = (usize, usize)>,
    ) -> Result<Self, Error> {
        let count = nodes.len().checked_add(2).ok_or(Error::InputTooLong)?;
        let sink = count - 1;
        let mut by_id = reserved(nodes.len())?;
        by_id.extend(nodes);
        by_id.sort_unstable_by_key(|n| n.0);
        if by_id.iter().any(|n| matches!(n.0, SOURCE | SINK))
            || by_id.windows(2).any(|w| w[0].0 == w[1].0)
        {
            return Err(InvalidGraph);
        }
        let slot = |id| {
            by_id.binary_search_by_key(&id, |n| n.0).map(|i| i + 1).map_err(|_| InvalidGraph)
        };

        // Index incoming arcs by destination. No edge may enter SOURCE
        // or leave SINK. Counts and prefix sums are bounded by edges.len().
        let mut arcs = reserved(edges.len())?;
        let mut ends = counts(count)?;
        let mut outgoing = counts(count)?;
        for (a, b) in edges {
            let from = if a == SOURCE { 0 } else { slot(a)? };
            let to = if b == SINK { sink } else { slot(b)? };
            arcs.push((to, from));
            ends[to] += 1;
            outgoing[from] += 1;
        }
        arcs.sort_unstable();
        if arcs.windows(2).any(|w| w[0] == w[1])
            || ends[1..].contains(&0) || outgoing[..sink].contains(&0)
        {
            return Err(InvalidGraph);
        }
        for i in 1..count { ends[i] += ends[i - 1]; }
        let incoming = |v: usize| &arcs[ends[v - 1]..ends[v]];

        // Kahn's algorithm from the sink. In a DAG with a unique root
        // and leaf, every vertex is on a complete path between them.
        let mut order = reserved(count)?;
        order.push(sink);
        let mut head = 0;
        while let Some(&v) = order.get(head) {
            head += 1;
            if v == 0 { continue; }
            for &(_, p) in incoming(v) {
                outgoing[p] -= 1;
                if outgoing[p] == 0 { order.push(p); }
            }
        }
        if order.len() != count { return Err(InvalidGraph); }

        order.reverse();
        let mut rank = outgoing;
        for (r, &slot) in order.iter().enumerate() { rank[slot] = r; }
        let mut dag = Self {
            nodes: reserved(by_id.len())?,
            offsets: reserved(count)?,
            predecessors: reserved(arcs.len())?,
        };
        dag.offsets.push(0);
        for &v in &order[1..] {
            if v != sink { dag.nodes.push(by_id[v - 1]); }
            for &(_, p) in incoming(v) { dag.predecessors.push(rank[p]); }
            dag.offsets.push(dag.predecessors.len());
        }
        Ok(dag)
    }

    // Reindex a copy by an external level for each old rank. Every edge
    // must still increase strictly. Preserve IDs and the entire incidence,
    // including the final predecessor list and any direct empty path.
    pub(super) fn by_level(&self, level: &[usize]) -> Result<(Self, Vec<usize>), Error> {
        let sink = self.width();
        if level.len() != sink || level[0] != 0 { return Err(InvalidGraph); }
        let mut order = reserved(sink)?;
        order.extend(0..sink);
        order[1..].sort_unstable_by_key(|&v| level[v]);
        let mut rank = counts(sink)?;
        for (i, &v) in order.iter().enumerate() { rank[v] = i; }
        let mut next = Self {
            nodes: reserved(self.nodes.len())?,
            offsets: reserved(self.offsets.len())?,
            predecessors: reserved(self.predecessors.len())?,
        };
        next.offsets.push(0);
        for v in order[1..].iter().copied().chain([sink]) {
            if v != sink { next.nodes.push(self.nodes[v - 1]); }
            for &p in self.incoming(v) {
                if v != sink && level[p] >= level[v] { return Err(InvalidGraph); }
                next.predecessors.push(rank[p]);
            }
            next.offsets.push(next.predecessors.len());
        }
        Ok((next, order))
    }

    pub(super) fn edge_count(&self) -> usize { self.predecessors.len() }

    pub(crate) fn try_clone(&self) -> Result<Self, Error> {
        fn copy<T: Copy>(items: &[T]) -> Result<Vec<T>, Error> {
            let mut v = reserved(items.len())?;
            v.extend_from_slice(items);
            Ok(v)
        }
        Ok(Self {
            nodes: copy(&self.nodes)?,
            offsets: copy(&self.offsets)?,
            predecessors: copy(&self.predecessors)?,
        })
    }

    /// Every `(id, byte)` in topological order, excluding the endpoints.
    /// The order among unrelated vertices is unspecified.
    pub fn nodes(&self) -> impl ExactSizeIterator<Item = (usize, u8)> + '_ {
        self.nodes.iter().copied()
    }

    /// All `(from, to)` edges in unspecified order, including endpoint edges.
    pub fn edges(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        (1..=self.width()).flat_map(move |v| {
            let to = if v == self.width() { SINK } else { self.id(v) };
            self.incoming(v).iter().map(move |&p| (self.id(p), to))
        })
    }

    pub(super) fn width(&self) -> usize { self.nodes.len() + 1 }

    pub(super) fn id(&self, rank: usize) -> usize {
        if rank == 0 { SOURCE } else { self.nodes[rank - 1].0 }
    }

    pub(super) fn byte(&self, rank: usize) -> u8 { self.nodes[rank - 1].1 }

    pub(super) fn incoming(&self, rank: usize) -> &[usize] {
        &self.predecessors[self.offsets[rank - 1]..self.offsets[rank]]
    }
}

#[cfg(test)]
impl Dag {
    // Test the tie rule independently of the constructor's sort order.
    pub(crate) fn reverse_incoming(&mut self) {
        for ends in self.offsets.windows(2) {
            self.predecessors[ends[0]..ends[1]].reverse();
        }
    }
}
