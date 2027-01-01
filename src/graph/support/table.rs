//! Sorted counters also supply the rank index for checked caller input.
use super::{
    Dag, Edge, Error, Filter, Parts, Placement, ReadError, StrandError, StrandEvidence,
    StrandPolicy, Totals, Vertex, WalkEvidence, io,
};
use crate::{
    Op,
    graph::{SINK, SOURCE},
};

pub(super) struct Table {
    pub strands: StrandPolicy,
    pub filter: Filter,
    pub totals: Totals,
    pub vertices: Vec<(usize, Vertex)>,
    pub edges: Vec<Edge>,
}

impl Filter {
    fn empty(self) -> Totals {
        Totals {
            strand_ties: self.needs_strands().then_some(0),
            walk_ties: self.needs_walks().then_some(0),
            ..Totals::default()
        }
    }
}

impl Table {
    pub fn new(dag: &Dag, strands: StrandPolicy, filter: Filter) -> Result<Self, Error> {
        if filter.needs_strands() && strands != StrandPolicy::Both {
            return Err(Error::MissingEvidence);
        }
        let mut vertices = Vec::new();
        vertices
            .try_reserve_exact(dag.nodes().len())
            .map_err(|_| Error::Overflow)?;
        vertices.extend(dag.nodes().enumerate().map(|(i, (id, _))| {
            (
                i + 1,
                Vertex {
                    id,
                    ..Vertex::default()
                },
            )
        }));
        vertices.sort_unstable_by_key(|v| v.1.id);
        let arcs = || dag.edges().filter(|&(a, b)| a != SOURCE && b != SINK);
        let mut edges = Vec::new();
        edges
            .try_reserve_exact(arcs().count())
            .map_err(|_| Error::Overflow)?;
        edges.extend(arcs().map(|(from, to)| Edge {
            from,
            to,
            traversals: 0,
        }));
        edges.sort_unstable_by_key(|e| (e.from, e.to));
        Ok(Self {
            strands,
            filter,
            totals: filter.empty(),
            vertices,
            edges,
        })
    }

    pub fn clear(&mut self) {
        self.totals = self.filter.empty();
        for (_, v) in &mut self.vertices {
            *v = Vertex {
                id: v.id,
                ..Vertex::default()
            };
        }
        for e in &mut self.edges {
            e.traversals = 0;
        }
    }

    fn position(&self, id: usize) -> Option<usize> {
        let i = id.checked_sub(1)?;
        if self.vertices.get(i).is_some_and(|v| v.1.id == id) {
            Some(i)
        } else {
            self.vertices.binary_search_by_key(&id, |v| v.1.id).ok()
        }
    }

    pub fn rank(&self, id: usize) -> Result<usize, io::Error> {
        self.position(id)
            .map(|i| self.vertices[i].0)
            .ok_or(io::Error::Alignment("unknown byte ID"))
    }

    fn edge(&mut self, from: usize, to: usize) -> &mut Edge {
        let key = |e: &Edge| (e.from, e.to);
        let i = from - 1;
        let index = if self.edges.get(i).map(key) == Some((from, to)) {
            i
        } else {
            self.edges
                .binary_search_by_key(&(from, to), key)
                .expect("verified edge")
        };
        &mut self.edges[index]
    }

    pub fn consume<T>(
        &mut self,
        rows: impl Iterator<Item = Result<T, StrandError>>,
        parts: impl Fn(T) -> Parts,
    ) -> Result<(), ReadError> {
        let start = self.totals.reads;
        for row in rows {
            let result = row.map_err(Error::Alignment).and_then(|r| {
                let (hit, e, walks) = parts(r);
                self.record(hit.as_ref().map(|p| &p.oriented), e, walks)
            });
            if let Err(error) = result {
                return Err(ReadError {
                    index: self.totals.reads - start,
                    error,
                });
            }
        }
        Ok(())
    }

    // The DAG cannot revisit an ID or edge. After replay (or inside
    // the solver pipeline), each individual counter and each diagnostic
    // grows by at most one and is bounded by reads. Check the only three
    // independent sums before touching any row.
    pub fn record(
        &mut self,
        hit: Option<&Placement>,
        evidence: Option<StrandEvidence>,
        walks: Option<WalkEvidence>,
    ) -> Result<(), Error> {
        let mut t = self.totals;
        t.reads = t.reads.checked_add(1).ok_or(Error::Overflow)?;
        let mut excluded = false;
        if let Some(count) = &mut t.strand_ties {
            let e = evidence.ok_or(Error::MissingEvidence)?;
            if hit.is_some() && e.tied().ok_or(Error::MissingEvidence)? {
                *count += 1;
                excluded = true;
            }
        }
        if let Some(count) = &mut t.walk_ties {
            let e = walks.ok_or(Error::MissingEvidence)?;
            if hit.is_some() && e.tied().ok_or(Error::MissingEvidence)? {
                *count += 1;
                excluded = true;
            }
        }
        match hit {
            None => t.misses += 1,
            Some(p)
                if !p
                    .alignment
                    .runs
                    .iter()
                    .any(|r| matches!(r.op, Op::Match | Op::Mismatch)) =>
            {
                t.unpaired += 1
            }
            Some(_) if excluded => t.excluded += 1,
            Some(p) => {
                let a = &p.alignment;
                let n = a.walk.len() as u64;
                t.visits = t.visits.checked_add(n).ok_or(Error::Overflow)?;
                t.traversals = t.traversals.checked_add(n - 1).ok_or(Error::Overflow)?;
                t.accepted += 1;
                let mut ids = a.walk.iter();
                let mut prev = None;
                for run in &a.runs {
                    if run.op == Op::Insert {
                        continue;
                    }
                    for &id in ids.by_ref().take(run.len) {
                        if let Some(from) = prev {
                            self.edge(from, id).traversals += 1;
                        }
                        let index = self.position(id).expect("verified byte ID");
                        let v = &mut self.vertices[index].1;
                        match run.op {
                            Op::Match => v.matches += 1,
                            Op::Mismatch => v.mismatches += 1,
                            Op::Delete => v.deletions += 1,
                            Op::Insert => unreachable!(),
                        }
                        prev = Some(id);
                    }
                }
            }
        }
        self.totals = t;
        Ok(())
    }

    pub fn merge(&mut self, other: &Self) -> Result<(), Error> {
        let mut t = self.totals;
        let u = other.totals;
        t.reads = t.reads.checked_add(u.reads).ok_or(Error::Overflow)?;
        t.visits = t.visits.checked_add(u.visits).ok_or(Error::Overflow)?;
        t.traversals = t
            .traversals
            .checked_add(u.traversals)
            .ok_or(Error::Overflow)?;
        t.accepted += u.accepted;
        t.excluded += u.excluded;
        t.misses += u.misses;
        t.unpaired += u.unpaired;
        if let (Some(a), Some(b)) = (&mut t.strand_ties, u.strand_ties) {
            *a += b;
        }
        if let (Some(a), Some(b)) = (&mut t.walk_ties, u.walk_ties) {
            *a += b;
        }
        for ((_, a), (_, b)) in self.vertices.iter_mut().zip(&other.vertices) {
            a.matches += b.matches;
            a.mismatches += b.mismatches;
            a.deletions += b.deletions;
        }
        for (a, b) in self.edges.iter_mut().zip(&other.edges) {
            a.traversals += b.traversals;
        }
        self.totals = t;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{graph::batch::Aligner, poa::Graph};

    #[test]
    fn rejected_update_or_merge_is_atomic() {
        let g = Graph::from_read(b"AC").unwrap();
        let d = g.dag();
        let mut a = Aligner::new(Default::default()).unwrap();
        let mut votes =
            super::super::Support::new(d, StrandPolicy::Both, Filter::ExcludeStrandTies).unwrap();
        let mut one =
            super::super::Support::new(d, StrandPolicy::Both, Filter::ExcludeStrandTies).unwrap();
        one.align(&mut a, "AC").unwrap();
        for field in 0..3 {
            votes.clear();
            votes.align(&mut a, "AC").unwrap();
            let t = &mut votes.table.totals;
            match field {
                0 => t.reads = u64::MAX,
                1 => t.visits = u64::MAX - 1,
                _ => t.traversals = u64::MAX,
            }
            let original = *t;
            assert!(matches!(votes.align(&mut a, "AC"), Err(Error::Overflow)));
            assert!(matches!(votes.merge(&one), Err(Error::Overflow)));
            assert_eq!(votes.totals(), original);
            assert!(votes.vertices().eq(one.vertices()));
            assert!(votes.edges().eq(one.edges()));
        }
    }
}
