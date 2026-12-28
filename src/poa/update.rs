//! Stage changes outside the graph. The plan contains exactly one new path
//! and describes new columns by their insertion points in the old order.

use super::{Alignment, Dag, Edge, Error, Node, reserved};
use crate::{Op, graph::{SINK, SOURCE}};
use Error::{InputTooLong, InvalidGraph};

#[derive(Clone, Copy, Debug)]
struct Vertex {
    node: Node,
    // Previous alternative in this column, or zero.
    next: usize,
}

#[derive(Clone, Copy, Debug, Default)]
struct Column {
    head: usize,
    rank: usize,
}

#[derive(Debug, Default)]
pub(super) struct Layout {
    nodes: Vec<Vertex>,
    columns: Vec<Column>,
    pub order: Vec<usize>,
}

// Every step is already present and both endpoint transitions count.
// No checks or allocations remain after preflighting these increments.
pub(super) struct Support(Vec<usize>);

impl Support {
    pub fn apply(self, layout: &mut Layout, edges: &mut [Edge]) {
        for (v, &to) in layout.nodes.iter_mut().zip(&self.0[1..]) {
            if to != SOURCE { v.node.support += 1; }
        }
        for e in edges {
            if self.0[e.from] == e.to { e.support += 1; }
        }
    }
}

pub(super) struct Plan {
    pub path: Vec<usize>,
    fresh: Vec<(u8, usize)>,
    before: Vec<usize>,
}

fn plus(n: usize, extra: usize) -> Result<usize, Error> {
    n.checked_add(extra).ok_or(InputTooLong)
}

fn next_id(existing: usize, pending: usize) -> Result<usize, Error> {
    let id = plus(plus(existing, pending)?, 1)?;
    if id == SINK { return Err(InputTooLong); }
    Ok(id)
}

impl Layout {
    pub fn node(&self, id: usize) -> Option<Node> {
        self.nodes.get(id.checked_sub(1)?).map(|v| v.node)
    }

    // At most one node per literal byte in each column.
    fn alternative(&self, column: usize, byte: u8) -> Option<usize> {
        let mut id = self.columns[column].head;
        while id != 0 {
            let v = &self.nodes[id - 1];
            if v.node.byte == byte { return Some(id); }
            id = v.next;
        }
        None
    }

    pub(super) fn rank(&self, id: usize) -> Result<usize, Error> {
        let col = self.node(id).ok_or(InvalidGraph)?.column;
        Ok(self.columns.get(col).ok_or(InvalidGraph)?.rank)
    }

    pub fn plan(&self, read: &[u8], hit: &Alignment) -> Result<Plan, Error> {
        let (mut inserts, mut changes) = (0, 0);
        for run in &hit.runs {
            match run.op {
                Op::Insert => inserts = plus(inserts, run.len)?,
                Op::Mismatch => changes = plus(changes, run.len)?,
                _ => {}
            }
        }
        let mut plan = Plan::new(read.len(), inserts, changes)?;
        let mut walk = hit.walk.iter().copied().peekable();
        let mut query = read.iter().copied();
        let mut previous = None;
        for run in &hit.runs {
            if run.op == Op::Insert {
                // Even a deleted vertex anchors the entire insertion.
                let rank = match walk.peek() {
                    Some(&id) => self.rank(id)?,
                    None => self.order.len(),
                };
                for _ in 0..run.len {
                    plan.insert(self, query.next().ok_or(InvalidGraph)?, rank)?;
                }
                continue;
            }
            for _ in 0..run.len {
                let id = walk.next().ok_or(InvalidGraph)?;
                let node = self.node(id).ok_or(InvalidGraph)?;
                let rank = self.columns[node.column].rank;
                if previous.is_some_and(|p| p >= rank) { return Err(InvalidGraph); }
                previous = Some(rank);
                if run.op == Op::Delete { continue; }
                let byte = query.next().ok_or(InvalidGraph)?;
                if (byte == node.byte) != (run.op == Op::Match) { return Err(InvalidGraph); }
                if run.op == Op::Match {
                    plan.path.push(id);
                } else if let Some(alt) = self.alternative(node.column, byte) {
                    plan.path.push(alt);
                } else {
                    plan.create(self, byte, node.column)?;
                }
            }
        }
        if walk.next().is_some() || query.next().is_some() { return Err(InvalidGraph); }
        Ok(plan)
    }

    // Acyclic byte edges can still form a cycle after collapsing aligned
    // alternatives. Check the proposed linear extension as a witness.
    fn validate(&self, edges: &[Edge]) -> Result<(), Error> {
        if self.order.len() != self.columns.len() { return Err(InvalidGraph); }
        for (rank, &col) in self.order.iter().enumerate() {
            if self.columns.get(col).ok_or(InvalidGraph)?.rank != rank {
                return Err(InvalidGraph);
            }
        }
        for e in edges {
            if e.from != SOURCE && e.to != SINK && self.rank(e.from)? >= self.rank(e.to)? {
                return Err(InvalidGraph);
            }
        }
        Ok(())
    }
}

impl Plan {
    // The first read has only fresh vertices in consecutive columns,
    // all inserted at offset zero in the empty old layout.
    pub fn seed(read: &[u8]) -> Result<Self, Error> {
        let n = read.len();
        let mut plan = Self::new(n, n, 0)?;
        plan.path.extend(1..=n);
        plan.fresh.extend(read.iter().enumerate().map(|(i, &byte)| (byte, i)));
        plan.before.resize(n, 0);
        Ok(plan)
    }

    fn new(len: usize, inserts: usize, changes: usize) -> Result<Self, Error> {
        // Each insertion needs a column and a vertex. Mismatches can
        // reuse existing vertices, so their extra space is optional.
        let max = plus(inserts, changes)?;
        if max > len { return Err(InvalidGraph); }
        let path = reserved(len)?;
        let before = reserved(inserts)?;
        let fresh = match reserved(max) {
            Err(_) if changes != 0 => reserved(inserts)?,
            result => result?,
        };
        Ok(Self { path, fresh, before })
    }

    // Each push to path consumes one query byte. The whole path is reserved.
    fn create(&mut self, old: &Layout, byte: u8, column: usize) -> Result<(), Error> {
        let id = next_id(old.nodes.len(), self.fresh.len())?;
        self.fresh.try_reserve(1)?;
        self.fresh.push((byte, column));
        self.path.push(id);
        Ok(())
    }

    fn insert(&mut self, old: &Layout, byte: u8, rank: usize) -> Result<(), Error> {
        let column = plus(old.columns.len(), self.before.len())?;
        self.before.try_reserve(1)?;
        self.before.push(rank);
        self.create(old, byte, column)
    }

    fn layout(&self, old: &Layout) -> Result<Layout, Error> {
        let count = plus(old.columns.len(), self.before.len())?;
        let mut columns = reserved(count)?;
        columns.extend_from_slice(&old.columns);
        columns.resize(count, Column::default());

        // Merge in one pass. Equal insertion points preserve query order.
        let mut order = reserved(count)?;
        let mut cursor = 0;
        for (i, &rank) in self.before.iter().enumerate() {
            order.extend_from_slice(old.order.get(cursor..rank).ok_or(InvalidGraph)?);
            order.push(old.columns.len() + i);
            cursor = rank;
        }
        order.extend_from_slice(&old.order[cursor..]);
        for (rank, &id) in order.iter().enumerate() { columns[id].rank = rank; }

        let mut nodes = reserved(plus(old.nodes.len(), self.fresh.len())?)?;
        nodes.extend_from_slice(&old.nodes);
        for &(byte, column) in &self.fresh {
            let col = columns.get_mut(column).ok_or(InvalidGraph)?;
            let node = Node { byte, column, support: 0 };
            nodes.push(Vertex { node, next: col.head });
            col.head = nodes.len();
        }
        for &id in &self.path {
            let i = id.checked_sub(1).ok_or(InvalidGraph)?;
            let node = &mut nodes.get_mut(i).ok_or(InvalidGraph)?.node;
            node.support = plus(node.support, 1)?;
        }
        Ok(Layout { nodes, columns, order })
    }

    fn steps(&self, vertices: usize) -> Result<Vec<usize>, Error> {
        // A read visits each byte at most once. It contributes at most
        // one outgoing step per stable ID. SOURCE can never be a target.
        let mut step = reserved(plus(vertices, 1)?)?;
        step.resize(vertices + 1, SOURCE);
        let mut u = SOURCE;
        for v in self.path.iter().copied().chain([SINK]) {
            let next = step.get_mut(u).ok_or(InvalidGraph)?;
            if *next != SOURCE || v == SOURCE { return Err(InvalidGraph); }
            *next = v;
            u = v;
        }
        Ok(step)
    }

    // If an entire path already exists, every step follows the old
    // column order. Existing arcs are unique. The dense step table
    // rejects repeated IDs, so each affected counter advances once.
    pub fn support(&self, old: &Layout, edges: &[Edge]) -> Result<Option<Support>, Error> {
        if !self.fresh.is_empty() || !self.before.is_empty() { return Ok(None); }
        let step = self.steps(old.nodes.len())?;
        let mut seen = 0;
        for e in edges {
            if step[e.from] == e.to {
                plus(e.support, 1)?;
                seen += 1;
            }
        }
        if seen != self.path.len() + 1 { return Ok(None); }
        for &id in &self.path { plus(old.nodes[id - 1].node.support, 1)?; }
        Ok(Some(Support(step)))
    }

    fn edges(&self, old: &[Edge], vertices: usize) -> Result<Vec<Edge>, Error> {
        let step = self.steps(vertices)?;
        // The previous graph's edges are unique and sorted by (from, to).
        // Count the overlap to size the new list exactly, then merge.
        let common = old.iter().filter(|e| step[e.from] == e.to).count();
        let count = plus(old.len() - common, plus(self.path.len(), 1)?)?;
        let mut edges = reserved(count)?;
        let mut i = 0;
        for (from, to) in step.into_iter().enumerate() {
            if to == SOURCE { continue; }
            while i < old.len() && (old[i].from, old[i].to) < (from, to) {
                edges.push(old[i]);
                i += 1;
            }
            let mut support = 1;
            if i < old.len() && (old[i].from, old[i].to) == (from, to) {
                support = plus(old[i].support, 1)?;
                i += 1;
            }
            edges.push(Edge { from, to, support });
        }
        edges.extend_from_slice(&old[i..]);
        debug_assert_eq!(edges.len(), count);
        Ok(edges)
    }

    pub fn prepare(&self, old: &Layout, edges: &[Edge]) -> Result<(Layout, Vec<Edge>, Dag), Error> {
        let layout = self.layout(old)?;
        let edges = self.edges(edges, layout.nodes.len())?;
        layout.validate(&edges)?;
        let dag = Dag::dense(
            layout.nodes.len(), |id| layout.nodes[id - 1].node.byte,
            edges.iter().map(|e| (e.from, e.to)),
        )?;
        Ok((layout, edges, dag))
    }
}

#[cfg(test)]
mod tests;
