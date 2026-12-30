//! Progressive alignment written from its documented rules alone. The
//! model keeps plain lists, scores reads with the reference and never
//! looks at the library's columns, counts or choices.

use crate::cases::Input;
use crate::oracle::{DELETE, Fees, Hit, INSERT, MATCH, Mode, Reference};
use bitfront::graph::{SINK, SOURCE};
use std::collections::BTreeMap;

#[derive(Default)]
pub struct Model {
    // Byte and column of node i + 1.
    nodes: Vec<(u8, usize)>,
    // Columns in row order. The value is only a name.
    order: Vec<usize>,
    columns: usize,
    edges: BTreeMap<(usize, usize), usize>,
    paths: Vec<Vec<usize>>,
}

impl Model {
    pub fn input(&self) -> Input {
        Input {
            nodes: self.nodes.iter().enumerate().map(|(i, x)| (i + 1, x.0)).collect(),
            edges: self.edges.keys().copied().collect(),
        }
    }

    fn fresh(&mut self, byte: u8, column: usize) -> usize {
        self.nodes.push((byte, column));
        self.nodes.len()
    }

    fn insert(&mut self, byte: u8, before: Option<usize>) -> usize {
        let at = before.map_or(self.order.len(), |id| self.rank(id));
        self.order.insert(at, self.columns);
        self.columns += 1;
        self.fresh(byte, self.columns - 1)
    }

    fn rank(&self, id: usize) -> usize {
        let column = self.nodes[id - 1].1;
        self.order.iter().position(|&c| c == column).unwrap()
    }

    /// Return the expected alignment to the graph before this read.
    pub fn add(&mut self, read: &[u8], fees: &Fees<'_>) -> Option<Hit> {
        let hit = (!self.paths.is_empty()).then(|| Reference::new(&self.input()).solve(read, Mode::Global, fees));
        let mut path = vec![];
        let mut bytes = read.iter().copied();
        let whole = [(INSERT, read.len())];
        let (walk, runs) = hit.as_ref().map_or((&[][..], &whole[..]), |h| (&h.walk[..], &h.runs[..]));
        let mut walk = walk.iter().copied().peekable();
        for &(op, n) in runs {
            for _ in 0..n {
                if op == INSERT {
                    let next = walk.peek().copied();
                    path.push(self.insert(bytes.next().unwrap(), next));
                    continue;
                }
                let id = walk.next().unwrap();
                if op == DELETE { continue; }
                let byte = bytes.next().unwrap();
                let column = self.nodes[id - 1].1;
                let same = self.nodes.iter().position(|&x| x == (byte, column));
                assert_eq!(op == MATCH, self.nodes[id - 1].0 == byte);
                path.push(match same { Some(i) => i + 1, None => self.fresh(byte, column) });
            }
        }
        let mut u = SOURCE;
        for &v in path.iter().chain([&SINK]) {
            *self.edges.entry((u, v)).or_default() += 1;
            u = v;
        }
        self.paths.push(path);
        hit
    }

    fn consensus(&self) -> (Vec<usize>, Vec<usize>, u128) {
        let mut order: Vec<_> = (1..=self.nodes.len()).collect();
        order.sort_by_key(|&id| self.rank(id));
        order.push(SINK);
        let mut best = BTreeMap::from([(SOURCE, (0u128, SOURCE, 0))]);
        for &v in &order {
            let (count, total, from) = self.edges.iter().filter(|(e, _)| e.1 == v)
                .map(|(e, &n)| (n, best[&e.0].0, std::cmp::Reverse(e.0))).max().unwrap();
            best.insert(v, (total + count as u128, from.0, count));
        }
        let (mut walk, mut support, mut v) = (vec![], vec![], SINK);
        while v != SOURCE {
            let (_, from, count) = best[&v];
            support.push(count);
            if from != SOURCE { walk.push(from); }
            v = from;
        }
        walk.reverse();
        support.reverse();
        (walk, support, best[&SINK].0)
    }

    pub fn view(&self) -> View {
        let support = |id| self.paths.iter().filter(|p| p.contains(&id)).count();
        let rows = self.paths.iter().map(|path| {
            let mut row = vec![None; self.order.len()];
            for &id in path { row[self.rank(id)] = Some(self.nodes[id - 1].0); }
            row
        }).collect();
        let (walk, edge_support, total) = self.consensus();
        View {
            nodes: (1..=self.nodes.len()).map(|id| (id, self.nodes[id - 1].0, self.rank(id), support(id))).collect(),
            edges: self.edges.iter().map(|(e, &n)| (e.0, e.1, n)).collect(),
            paths: self.paths.clone(),
            rows,
            sequence: walk.iter().map(|&id| self.nodes[id - 1].0).collect(),
            walk, edge_support, total,
        }
    }
}

/// Every public property of a graph. Node order and edge order are not
/// part of the contract, so both sides sort them.
#[derive(PartialEq, Eq, Debug)]
pub struct View {
    pub nodes: Vec<(usize, u8, usize, usize)>,
    pub edges: Vec<(usize, usize, usize)>,
    pub paths: Vec<Vec<usize>>,
    pub rows: Vec<Vec<Option<u8>>>,
    pub sequence: Vec<u8>,
    pub walk: Vec<usize>,
    pub edge_support: Vec<usize>,
    pub total: u128,
}

impl View {
    pub fn of(g: &bitfront::poa::Graph) -> Self {
        let rank: BTreeMap<_, _> = g.columns().iter().enumerate().map(|(r, &c)| (c, r)).collect();
        assert_eq!(rank.len(), g.columns().len());
        let mut nodes: Vec<_> = g.dag().nodes().map(|(id, byte)| {
            let x = g.node(id).unwrap();
            assert_eq!(x.byte, byte);
            (id, byte, rank[&x.column], x.support)
        }).collect();
        nodes.sort_unstable();
        let mut edges: Vec<_> = g.edges().iter().map(|e| (e.from, e.to, e.support)).collect();
        edges.sort_unstable();
        let mut plain: Vec<_> = g.dag().edges().collect();
        plain.sort_unstable();
        assert!(plain.iter().copied().eq(edges.iter().map(|e| (e.0, e.1))), "topology and supports differ");
        let c = g.consensus().unwrap();
        Self {
            nodes, edges,
            paths: g.paths().map(<[usize]>::to_vec).collect(),
            rows: g.msa().map(Iterator::collect).collect(),
            sequence: c.sequence, walk: c.walk, edge_support: c.edge_support, total: c.total_support,
        }
    }
}
