//! Interpret the original edge list without a prepared graph, ranks or graph DP.
//! Only enumerate tiny inputs. The number of walks can grow exponentially.

use super::affine_oracle as pair;
use crate::{Op, Run, affine::Mode};

pub const S: usize = 0;
pub const T: usize = usize::MAX;
pub type Model = (usize, usize, usize);

#[derive(Clone, Debug)]
pub struct Input {
    pub nodes: Vec<(usize, u8)>,
    pub edges: Vec<(usize, usize)>,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Path {
    pub ids: Vec<usize>,
    pub text: Vec<u8>,
}

// Cuts of a complete raw path. Keep the byte identities as well as the
// text, including when several free completions share the same prefix.
#[derive(Debug, Clone, Copy)]
pub struct Span<'a> {
    pub start: usize,
    pub ids: &'a [usize],
    pub text: &'a [u8],
}

impl Span<'_> {
    pub fn end(self) -> usize { self.ids.last().copied().unwrap_or(self.start) }
}

impl Path {
    fn ends_from(&self, i: usize) -> impl Iterator<Item = Span<'_>> {
        let start = self.ids[..i].last().copied().unwrap_or(S);
        (i..=self.ids.len()).map(move |j| Span { start, ids: &self.ids[i..j], text: &self.text[i..j] })
    }

    pub fn prefixes(&self) -> impl Iterator<Item = Span<'_>> { self.ends_from(0) }

    pub fn intervals(&self) -> impl Iterator<Item = Span<'_>> {
        (0..=self.ids.len()).flat_map(|i| self.ends_from(i))
    }
}

// Each candidate has fixed endpoints. Use whole gaps in global mode and
// choose the cheapest end by stable ID, even at an interior vertex.
pub fn cheapest<'a>(
    spans: impl Iterator<Item = Span<'a>>, q: &[u8], model: Model,
) -> Option<(usize, usize)> {
    spans.filter_map(|s| Some((whole_gaps(q, s.text, model)?, s.end()))).min()
}

impl Input {
    pub fn new(labels: &[u8], edges: &[(usize, usize)]) -> Self {
        Self {
            nodes: labels.iter().enumerate().map(|(i, &b)| (i + 1, b)).collect(),
            edges: edges.to_vec(),
        }
    }

    pub fn chain(text: &[u8]) -> Self {
        let mut input = Self::new(text, &[]);
        input.edges.extend((0..text.len()).map(|i| (i, i + 1)));
        input.edges.push((text.len(), T));
        input
    }

    fn label(&self, id: usize) -> Option<u8> {
        self.nodes.iter().find(|n| n.0 == id).map(|n| n.1)
    }

    pub fn paths(&self) -> Option<Vec<Path>> {
        for (i, &(id, _)) in self.nodes.iter().enumerate() {
            if matches!(id, S | T) || self.nodes[..i].iter().any(|n| n.0 == id) {
                return None;
            }
        }
        for (i, &(a, b)) in self.edges.iter().enumerate() {
            if (a != S && self.label(a).is_none())
                || (b != T && self.label(b).is_none())
                || self.edges[..i].contains(&(a, b))
            {
                return None;
            }
        }
        let mut paths = Vec::new();
        self.visit(S, &mut Path::default(), &mut paths)?;
        if paths.is_empty() || self.nodes.iter().any(|(id, _)| !paths.iter().any(|p| p.ids.contains(id))) {
            return None;
        }
        Some(paths)
    }

    fn visit(&self, at: usize, path: &mut Path, out: &mut Vec<Path>) -> Option<()> {
        for &(_, next) in self.edges.iter().filter(|e| e.0 == at) {
            if next == T {
                out.push(path.clone());
            } else {
                if path.ids.contains(&next) { return None; }
                path.ids.push(next);
                path.text.push(self.label(next)?);
                self.visit(next, path, out)?;
                path.ids.pop();
                path.text.pop();
            }
        }
        Some(())
    }

    // Validate every edge (including both endpoints) and spell the actual walk.
    pub fn spell(&self, walk: &[usize]) -> Vec<u8> {
        let mut last = S;
        let mut text = Vec::new();
        for &id in walk {
            assert!(self.edges.contains(&(last, id)), "missing {last} -> {id}");
            text.push(self.label(id).unwrap());
            last = id;
        }
        assert!(self.edges.contains(&(last, T)), "missing {last} -> sink");
        text
    }
}

pub fn whole_gaps(q: &[u8], t: &[u8], (mismatch, open, extend): Model) -> Option<usize> {
    fixed_price(q, t, pair::Costs { mismatch, gaps: &[(open, extend)] })
}

pub fn fixed_price(q: &[u8], t: &[u8], costs: pair::Costs<'_>) -> Option<usize> {
    pair::optimum(q, t, Mode::Global, costs).map(|a| a.score)
}

// All input graphs reaching here have a path. None means that even the
// cheapest spelling costs more than usize::MAX.
pub fn minimum(paths: &[Path], q: &[u8], model: Model) -> Option<usize> {
    assert!(!paths.is_empty());
    paths.iter().filter_map(|p| whole_gaps(q, &p.text, model)).min()
}

pub fn replay(q: &[u8], t: &[u8], (x, o, e): Model, runs: &[Run]) -> u128 {
    replay_costs(q, t, pair::Costs { mismatch: x, gaps: &[(o, e)] }, runs)
}

pub fn replay_costs(q: &[u8], t: &[u8], costs: pair::Costs<'_>, runs: &[Run]) -> u128 {
    let (mut i, mut j, mut price) = (0, 0, 0);
    let mut last = None;
    for &Run { op, len } in runs {
        assert_ne!(Some(op), last);
        assert!(len > 0);
        last = Some(op);
        match op {
            Op::Match | Op::Mismatch => {
                for k in 0..len {
                    assert_eq!(q[i + k] == t[j + k], op == Op::Match);
                }
                if op == Op::Mismatch { price += len as u128 * costs.mismatch as u128; }
            }
            Op::Insert | Op::Delete => {
                price += costs.gaps.iter().map(|&(o, e)| o as u128 + len as u128 * e as u128)
                    .min().unwrap();
            }
        }
        if op != Op::Delete { i += len; }
        if op != Op::Insert { j += len; }
    }
    assert_eq!((i, j), (q.len(), t.len()));
    price
}
