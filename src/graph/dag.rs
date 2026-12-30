//! Preparation uses temporary slots in ID order. Only dense topological ranks
//! and the mapping back to stable IDs survive in the immutable snapshot.

use super::{BuildError, Error, SINK, SOURCE};
use std::collections::TryReserveError;
use Error::InvalidGraph;

/// An immutable prepared directed acyclic graph of literal bytes.
///
/// Each byte has a stable ID. The graph owns its labels
/// and topology. The maximum ID does not determine storage size.
#[derive(Debug)]
pub struct Dag {
    // Byte ranks 1..=nodes.len(). Rank 0 is the source. The sink has a
    // predecessor list but costs no space in the score rows.
    nodes: Vec<(usize, u8)>,
    offsets: Vec<usize>,
    predecessors: Vec<usize>,
    // Most ranks spanned by an edge between two bytes.
    reach: usize,
}

pub(crate) fn reserved<T>(len: usize) -> Result<Vec<T>, Error> {
    Ok(buffer(len)?)
}

fn buffer<T>(len: usize) -> Result<Vec<T>, TryReserveError> {
    let mut v = Vec::new();
    v.try_reserve_exact(len)?;
    Ok(v)
}

fn counts(len: usize) -> Result<Vec<usize>, TryReserveError> {
    let mut v = buffer(len)?;
    v.resize(len, 0);
    Ok(v)
}

impl Dag {
    /// Prepare `(id, byte)` nodes and `(from, to)` edges in any order.
    /// O((V + E) log(V + E)) time and O(V + E) space.
    ///
    /// Supply both endpoint transitions explicitly. Only a direct edge
    /// from [`SOURCE`] to [`SINK`] admits an empty path. Endpoint edges can
    /// coexist with ordinary predecessors and successors. For a specific
    /// diagnostic use [`new_detailed`](Self::new_detailed). To connect
    /// sequences and infer endpoints use [`super::DagBuilder`].
    ///
    /// # Errors
    /// [`Error::InvalidGraph`] for duplicate IDs or edges, unknown IDs,
    /// reserved byte IDs, edges entering the source or leaving the sink,
    /// cycles, no complete path, or nodes outside every complete path.
    /// [`Error::InputTooLong`] if required storage cannot be accommodated.
    pub fn new(nodes: &[(usize, u8)], edges: &[(usize, usize)]) -> Result<Self, Error> {
        Self::new_detailed(nodes, edges).map_err(Error::from)
    }

    /// Prepare the same explicit graph as [`new`](Self::new), with diagnostic errors.
    ///
    /// ```
    /// use bitfront::graph::{BuildError, Dag, SOURCE, SINK};
    /// let problem = Dag::new_detailed(&[(9, b'A')], &[(SOURCE, 9), (9, 4), (4, SINK)]);
    /// assert_eq!(problem.unwrap_err(), BuildError::UnknownId(4));
    /// ```
    ///
    /// # Errors
    /// Reports one [`BuildError`] if IDs, edges, topology or storage are invalid.
    /// With several problems the order of diagnostics is unspecified.
    pub fn new_detailed(
        nodes: &[(usize, u8)], edges: &[(usize, usize)],
    ) -> Result<Self, BuildError> {
        let mut by_id = buffer(nodes.len())?;
        by_id.extend_from_slice(nodes);
        by_id.sort_unstable_by_key(|n| n.0);
        Self::prepare(by_id, edges, false)
    }

    // The explicit constructor sorts its own copy. The sequence builder
    // already owns sorted nodes and requests edges at roots and leaves.
    pub(super) fn prepare(
        by_id: Vec<(usize, u8)>, edges: &[(usize, usize)], infer_ends: bool,
    ) -> Result<Self, BuildError> {
        let count = by_id.len().checked_add(2).ok_or(BuildError::InputTooLong)?;
        let sink = count - 1;
        if let Some(&(id, _)) = by_id.iter().find(|n| matches!(n.0, SOURCE | SINK)) {
            return Err(BuildError::ReservedId(id));
        }
        if let Some(pair) = by_id.windows(2).find(|w| w[0].0 == w[1].0) {
            return Err(BuildError::DuplicateId(pair[0].0));
        }
        let dense = by_id.iter().enumerate().all(|(i, n)| n.0 == i + 1);
        let slot = |id| {
            if dense { return (1..sink).contains(&id).then_some(id).ok_or(BuildError::UnknownId(id)); }
            by_id.binary_search_by_key(&id, |n| n.0).map(|i| i + 1).map_err(|_| BuildError::UnknownId(id))
        };
        let id = |v: usize| match v {
            0 => SOURCE,
            _ if v == sink => SINK,
            _ => by_id[v - 1].0,
        };
        let mut arcs = buffer(edges.len())?;
        let mut ends = counts(count)?;
        let mut outgoing = counts(count)?;
        for &(a, b) in edges {
            if b == SOURCE { return Err(BuildError::IntoSource(a)); }
            if a == SINK { return Err(BuildError::FromSink(b)); }
            let from = if a == SOURCE { 0 } else { slot(a)? };
            let to = if b == SINK { sink } else { slot(b)? };
            arcs.push((to, from));
            ends[to] += 1;
            outgoing[from] += 1;
        }
        if infer_ends {
            // Never supply missing edges for the explicit constructor.
            // Only roots and leaves of entire chains have zero degree.
            for v in 1..sink {
                if ends[v] == 0 {
                    arcs.try_reserve(1)?;
                    arcs.push((v, 0));
                    ends[v] = 1;
                    outgoing[0] += 1;
                }
                if outgoing[v] == 0 {
                    arcs.try_reserve(1)?;
                    arcs.push((sink, v));
                    outgoing[v] = 1;
                    ends[sink] += 1;
                }
            }
        } else {
            if outgoing[0] == 0 { return Err(BuildError::MissingSourceEdge); }
            if ends[sink] == 0 { return Err(BuildError::MissingSinkEdge); }
            if let Some(v) = (1..sink).find(|&v| ends[v] == 0) {
                return Err(BuildError::MissingPredecessor(id(v)));
            }
            if let Some(v) = (1..sink).find(|&v| outgoing[v] == 0) {
                return Err(BuildError::MissingSuccessor(id(v)));
            }
        }
        arcs.sort_unstable();
        if let Some(pair) = arcs.windows(2).find(|w| w[0] == w[1]) {
            let (to, from) = pair[0];
            return Err(BuildError::DuplicateEdge(id(from), id(to)));
        }
        for i in 1..count { ends[i] += ends[i - 1]; }
        Self::build(ends, outgoing, |v| by_id[v - 1], &arcs, |e| e.1)
    }

    // The progressive builder already has contiguous IDs 1..=vertices
    // and sorted edges. Counting by destination preserves source order
    // within each bucket, including edges into the sink. Reject any
    // violation instead of creating a different physical predecessor order.
    pub(crate) fn dense(
        vertices: usize, byte: impl Fn(usize) -> u8,
        edges: impl ExactSizeIterator<Item = (usize, usize)> + Clone,
    ) -> Result<Self, Error> {
        let count = vertices.checked_add(2).ok_or(Error::InputTooLong)?;
        let sink = count - 1;
        let mut ends = counts(count)?;
        let mut outgoing = counts(count)?;
        let slot = |v| if v == SINK { sink } else { v };
        let mut last = None;
        for (u, v) in edges.clone() {
            if u > vertices || v == SOURCE || (v > vertices && v != SINK)
                || last.is_some_and(|prev| prev >= (u, v))
            {
                return Err(InvalidGraph);
            }
            last = Some((u, v));
            outgoing[u] += 1;
            ends[slot(v)] += 1;
        }

        if ends[1..].contains(&0) || outgoing[..sink].contains(&0) { return Err(InvalidGraph); }

        // Start at each list's first slot. After the second pass each
        // cursor denotes its exclusive end, just as in the general builder.
        let mut start = 0;
        for n in &mut ends {
            let size = *n;
            *n = start;
            start += size;
        }
        let mut parents = counts(edges.len())?;
        for (u, v) in edges {
            let next = &mut ends[slot(v)];
            parents[*next] = u;
            *next += 1;
        }
        Self::build(ends, outgoing, |v| (v, byte(v)), &parents, |&p| p).map_err(Error::from)
    }

    fn build<T>(
        ends: Vec<usize>, mut outgoing: Vec<usize>, node: impl Fn(usize) -> (usize, u8),
        arcs: &[T], parent: impl Fn(&T) -> usize,
    ) -> Result<Self, BuildError> {
        let count = ends.len();
        let sink = count - 1;
        let incoming = |v: usize| arcs[ends[v - 1]..ends[v]].iter().map(&parent);

        // Kahn's algorithm from the sink. In a DAG with a unique root
        // and leaf, every vertex is on a complete path between them.
        let mut order = buffer(count)?;
        order.push(sink);
        let mut head = 0;
        while let Some(&v) = order.get(head) {
            head += 1;
            if v == 0 { continue; }
            for p in incoming(v) {
                outgoing[p] -= 1;
                if outgoing[p] == 0 { order.push(p); }
            }
        }
        if order.len() != count {
            // Each remaining vertex leads to another remaining vertex.
            // Replace its positive degree by one such successor. Following
            // count edges steps past any incoming stem into an actual cycle.
            let mut witness = 0;
            for v in 1..sink {
                if outgoing[v] == 0 { continue; }
                witness = v;
                for p in incoming(v) { outgoing[p] = v; }
            }
            if witness == 0 { return Err(BuildError::MissingSourceEdge); }
            for _ in 0..count { witness = outgoing[witness]; }
            return Err(BuildError::Cycle(node(witness).0));
        }

        order.reverse();
        let mut rank = outgoing;
        for (r, &slot) in order.iter().enumerate() { rank[slot] = r; }
        let mut dag = Self {
            nodes: buffer(count - 2)?,
            offsets: buffer(count)?,
            predecessors: buffer(ends[sink])?,
            reach: 0,
        };
        dag.offsets.push(0);
        for &v in &order[1..] {
            if v != sink { dag.nodes.push(node(v)); }
            for p in incoming(v) { dag.arrive(rank[p], v == sink); }
            dag.offsets.push(dag.predecessors.len());
        }
        Ok(dag)
    }

    // Append a predecessor of the newest rank, or of the sink.
    fn arrive(&mut self, p: usize, sink: bool) {
        if p != 0 && !sink { self.reach = self.reach.max(self.nodes.len() - p); }
        self.predecessors.push(p);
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
            reach: 0,
        };
        next.offsets.push(0);
        for v in order[1..].iter().copied().chain([sink]) {
            if v != sink { next.nodes.push(self.nodes[v - 1]); }
            for &p in self.incoming(v) {
                if v != sink && level[p] >= level[v] { return Err(InvalidGraph); }
                next.arrive(rank[p], v == sink);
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
            reach: self.reach,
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

    // An edge between two bytes never spans more ranks. Edges at the
    // source or the sink can.
    pub(super) fn reach(&self) -> usize { self.reach }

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

#[test]
fn dense_adjacency_matches_public_preparation() {
    let labels = [(1, 255), (2, 0), (3, 255)];
    // Includes cycles, disconnected slots, sources that can stop early
    // and all directed edges between incomparable IDs.
    for n in 0..=labels.len() {
        let choices = (0..=n).flat_map(|u| {
            (1..=n).chain([SINK]).map(move |v| (u, v))
        }).collect::<Vec<_>>();
        for mask in 0..1usize << choices.len() {
            let edges = choices.iter().copied().enumerate()
                .filter_map(|(i, e)| (mask >> i & 1 != 0).then_some(e)).collect::<Vec<_>>();
            let expected = Dag::new(&labels[..n], &edges);
            let actual = Dag::dense(n, |v| labels[v - 1].1, edges.iter().copied());
            match (actual, expected) {
                (Ok(a), Ok(b)) => {
                    assert_eq!(a.nodes, b.nodes);
                    assert_eq!(a.offsets, b.offsets);
                    assert_eq!(a.predecessors, b.predecessors);
                }
                (Err(InvalidGraph), Err(InvalidGraph)) => {}
                mismatch => panic!("{edges:?} {mismatch:?}"),
            }
        }
    }
}

#[test]
fn dense_slots_and_edge_order_are_checked() {
    for extra in [(SOURCE, 1), (SOURCE, 2), (2, SINK), (1, SOURCE), (SINK, 1)] {
        let mut edges = [(SOURCE, 1), (1, SINK), extra];
        edges.sort_unstable();
        assert!(matches!(Dag::dense(1, |_| 0, edges.into_iter()), Err(InvalidGraph)));
    }
    let reversed = [(1, SINK), (SOURCE, 1)];
    assert!(matches!(Dag::dense(1, |_| 0, reversed.into_iter()), Err(InvalidGraph)));
    assert!(matches!(
        Dag::dense(usize::MAX, |_| 0, std::iter::empty()), Err(Error::InputTooLong)
    ));
}
