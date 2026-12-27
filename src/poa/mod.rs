//! Progressive partial order alignment of byte strings.

use crate::graph::{Aligner, Alignment, Dag, Error, reserved};
use update::{Layout, Plan};

mod update;
#[cfg(test)]
mod tests;

/// A labelled vertex and its evidence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Node {
    pub byte: u8,
    pub column: usize,
    pub support: usize,
}

/// A directed edge, including transitions at either endpoint.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Edge {
    pub from: usize,
    pub to: usize,
    pub support: usize,
}

/// One or more reads in insertion order.
#[derive(Debug)]
pub struct Graph {
    layout: Layout,
    edges: Vec<Edge>,
    dag: Dag,
    paths: Vec<Vec<usize>>,
}

impl Graph {
    pub fn from_read(read: &[u8]) -> Result<Self, Error> {
        let layout = Layout::default();
        let mut plan = Plan::new(read.len())?;
        for &byte in read { plan.insert(&layout, byte, 0)?; }
        let mut paths = reserved(1)?;
        let (layout, edges, dag) = plan.prepare(&layout, &[])?;
        paths.push(plan.path);
        Ok(Self { layout, edges, dag, paths })
    }

    pub fn add(&mut self, aligner: &mut Aligner, read: &[u8]) -> Result<Alignment, Error> {
        let hit = aligner.align(read, &self.dag)?;
        self.record(read, &hit)?;
        Ok(hit)
    }

    // Only the immediately preceding alignment of this graph may be used.
    fn record(&mut self, read: &[u8], hit: &Alignment) -> Result<(), Error> {
        let plan = self.layout.plan(read, hit)?;
        self.commit(plan)
    }

    fn commit(&mut self, plan: Plan) -> Result<(), Error> {
        let (layout, edges, dag) = plan.prepare(&self.layout, &self.edges)?;
        self.paths.try_reserve(1)?;

        // No further checks, allocations or user code after this point.
        self.paths.push(plan.path);
        self.layout = layout;
        self.edges = edges;
        self.dag = dag;
        Ok(())
    }

    pub fn dag(&self) -> &Dag { &self.dag }

    pub fn snapshot(&self) -> Result<Dag, Error> { self.dag.try_clone() }

    pub fn node(&self, id: usize) -> Option<Node> { self.layout.node(id) }

    pub fn edges(&self) -> &[Edge] { &self.edges }

    pub fn columns(&self) -> &[usize] { &self.layout.order }

    pub fn paths(&self) -> impl ExactSizeIterator<Item = &[usize]> + DoubleEndedIterator {
        self.paths.iter().map(Vec::as_slice)
    }

    pub fn msa(&self) -> impl ExactSizeIterator<Item = impl Iterator<Item = Option<u8>>> {
        self.paths().map(|path| {
            let nodes = path.iter().map(|&id| self.node(id).unwrap()).peekable();
            self.columns().iter().scan(nodes, |nodes, &column| {
                Some(nodes.next_if(|node| node.column == column).map(|node| node.byte))
            })
        })
    }
}
