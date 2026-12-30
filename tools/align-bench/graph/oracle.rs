//! A slow reference that shares no code with the library. It orders the
//! original edges itself, pushes prices along outgoing edges and applies
//! the documented tie order to complete rows of wide prices.

use crate::cases::Input;
use bitfront::graph::{SINK, SOURCE};
use std::collections::HashMap;

pub const MATCH: u8 = b'=';
pub const MISMATCH: u8 = b'X';
pub const INSERT: u8 = b'I';
pub const DELETE: u8 = b'D';

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Mode { Global, Prefix, Infix }

/// `(open, extend)` per line. The mismatch is charged per byte.
pub struct Fees<'a> { pub mismatch: u64, pub gaps: &'a [(u64, u64)] }

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Hit {
    pub score: u64,
    pub start: usize,
    pub end: usize,
    pub walk: Vec<usize>,
    pub runs: Vec<(u8, usize)>,
}

const INF: u64 = u64::MAX / 4;

// The completed price, then one insertion and one deletion per line.
#[derive(Clone, Copy)]
struct Cell { h: u64, ins: [u64; 2], del: [u64; 2] }
const DEAD: Cell = Cell { h: INF, ins: [INF; 2], del: [INF; 2] };

pub struct Reference {
    ids: Vec<usize>,
    bytes: Vec<u8>,
    next: Vec<Vec<usize>>,
    prev: Vec<Vec<usize>>,
    stop: Vec<bool>,
}

impl Reference {
    pub fn new(input: &Input) -> Self {
        let n = input.nodes.len() + 1;
        let index: HashMap<_, _> = input.nodes.iter().enumerate().map(|(i, x)| (x.0, i + 1))
            .chain([(SOURCE, 0)]).collect();
        assert_eq!(index.len(), n, "duplicate or reserved IDs");
        let mut out = vec![vec![]; n];
        let mut stop = vec![false; n];
        for &(u, v) in &input.edges {
            if v == SINK { stop[index[&u]] = true; } else { out[index[&u]].push(index[&v]); }
        }
        // Reverse postorder of an iterative depth-first search.
        let mut order = vec![];
        let mut seen = vec![false; n];
        let mut stack = vec![(0, 0)];
        seen[0] = true;
        while let Some((v, k)) = stack.pop() {
            if let Some(&u) = out[v].get(k) {
                stack.push((v, k + 1));
                if !seen[u] { seen[u] = true; stack.push((u, 0)); }
            } else { order.push(v); }
        }
        order.reverse();
        assert_eq!(order.len(), n, "unreachable node");
        let mut rank = vec![0; n];
        for (r, &v) in order.iter().enumerate() { rank[v] = r; }
        let mut g = Self {
            ids: vec![SOURCE; n], bytes: vec![0; n], next: vec![vec![]; n],
            prev: vec![vec![]; n], stop: vec![false; n],
        };
        for (i, &(id, b)) in input.nodes.iter().enumerate() {
            g.ids[rank[i + 1]] = id;
            g.bytes[rank[i + 1]] = b;
        }
        for v in 0..n {
            g.stop[rank[v]] = stop[v];
            for &u in &out[v] {
                assert!(rank[v] < rank[u], "cycle");
                g.next[rank[v]].push(rank[u]);
                g.prev[rank[u]].push(rank[v]);
            }
        }
        // Ties prefer the smallest stable ID.
        for list in &mut g.prev { list.sort_by_key(|&p| g.ids[p]); }
        g
    }

    fn close(&self, fees: &Fees<'_>, free: bool, row: &mut [Cell]) {
        for v in 0..row.len() {
            let c = &mut row[v];
            let lines = fees.gaps.len();
            if free { *c = Cell { h: 0, ..DEAD }; continue; }
            for f in 0..lines { c.h = c.h.min(c.ins[f]).min(c.del[f]); }
            let here = *c;
            for &u in &self.next[v] {
                for (f, &(open, extend)) in fees.gaps.iter().enumerate() {
                    let d = &mut row[u].del[f];
                    *d = (*d).min(here.h + open + extend).min(here.del[f] + extend);
                }
            }
        }
    }

    fn first(&self, fees: &Fees<'_>, mode: Mode) -> Vec<Cell> {
        let mut row = vec![DEAD; self.ids.len()];
        row[0].h = 0;
        self.close(fees, mode == Mode::Infix, &mut row);
        row
    }

    fn advance(&self, fees: &Fees<'_>, byte: u8, above: &[Cell], row: &mut Vec<Cell>) {
        row.clear();
        row.resize(above.len(), DEAD);
        for (v, c) in above.iter().enumerate() {
            for (f, &(open, extend)) in fees.gaps.iter().enumerate() {
                row[v].ins[f] = (c.h + open + extend).min(c.ins[f] + extend);
            }
            for &u in &self.next[v] {
                let fee = if self.bytes[u] == byte { 0 } else { fees.mismatch };
                row[u].h = row[u].h.min(c.h + fee);
            }
        }
        self.close(fees, false, row);
    }

    pub fn solve(&self, q: &[u8], mode: Mode, fees: &Fees<'_>) -> Hit {
        let step = q.len().isqrt().max(1);
        let mut saved = vec![self.first(fees, mode)];
        let (mut row, mut next) = (saved[0].clone(), vec![]);
        for (i, &b) in q.iter().enumerate() {
            self.advance(fees, b, &row, &mut next);
            std::mem::swap(&mut row, &mut next);
            if (i + 1) % step == 0 { saved.push(row.clone()); }
        }
        let (score, end, mut v) = (0..row.len()).filter(|&v| mode != Mode::Global || self.stop[v])
            .map(|v| (row[v].h, self.ids[v], v)).min().unwrap();
        assert!(score < INF);

        let mut block = vec![];
        let mut base = usize::MAX;
        let (mut walk, mut ops) = (vec![], vec![]);
        let mut i = q.len();
        // None at a completed price. Otherwise the direction and the
        // lines that still attain the chosen suffix.
        let mut state: Option<(u8, [bool; 2])> = None;
        while i > 0 || (mode != Mode::Infix && v != 0) {
            // Load rows for i and i - 1.
            let slab = i.saturating_sub(1) / step;
            if slab != base {
                base = slab;
                block = vec![saved[slab].clone()];
                for &b in &q[slab * step..q.len().min((slab + 1) * step)] {
                    let mut r = vec![];
                    self.advance(fees, b, block.last().unwrap(), &mut r);
                    block.push(r);
                }
            }
            let here = &block[i - slab * step];
            let above = (i > 0).then(|| &block[i - 1 - slab * step]);
            let c = here[v];
            if state.is_none() {
                if let Some(above) = above.filter(|_| v != 0) {
                    let equal = self.bytes[v] == q[i - 1];
                    let fee = if equal { 0 } else { fees.mismatch };
                    if let Some(&p) = self.prev[v].iter().find(|&&p| above[p].h + fee == c.h) {
                        ops.push(if equal { MATCH } else { MISMATCH });
                        walk.push(self.ids[v]);
                        (v, i) = (p, i - 1);
                        continue;
                    }
                }
                let lines = |x: [u64; 2]| std::array::from_fn(|f| f < fees.gaps.len() && x[f] == c.h);
                state = Some(if lines(c.del).contains(&true) { (DELETE, lines(c.del)) } else { (INSERT, lines(c.ins)) });
            }
            let (op, lines) = state.unwrap();
            let kept = |from: [u64; 2], to: [u64; 2]| -> [bool; 2] {
                std::array::from_fn(|f| f < fees.gaps.len() && lines[f] && from[f] + fees.gaps[f].1 == to[f])
            };
            let opens = |h: u64, to: [u64; 2]| fees.gaps.iter().enumerate()
                .any(|(f, g)| lines[f] && h + g.0 + g.1 == to[f]);
            ops.push(op);
            if op == DELETE {
                walk.push(self.ids[v]);
                let longer = self.prev[v].iter().find(|&&p| kept(here[p].del, c.del).contains(&true));
                state = longer.map(|&p| (DELETE, kept(here[p].del, c.del)));
                v = *longer.or_else(|| self.prev[v].iter().find(|&&p| opens(here[p].h, c.del))).expect("deletion");
            } else {
                let a = above.expect("an insertion has a previous row")[v];
                let more = kept(a.ins, c.ins);
                assert!(more.contains(&true) || opens(a.h, c.ins), "insertion");
                state = more.contains(&true).then_some((INSERT, more));
                i -= 1;
            }
        }
        walk.reverse();
        ops.reverse();
        let runs = ops.chunk_by(|a, b| a == b).map(|r| (r[0], r.len())).collect();
        Hit { score, start: self.ids[v], end, walk, runs }
    }

    /// Follow a reported answer on the original edges and price its runs.
    /// This needs no table, so it also covers cases too large to solve.
    pub fn replay(&self, q: &[u8], mode: Mode, fees: &Fees<'_>, hit: &Hit) -> Result<(), String> {
        let index: HashMap<_, _> = self.ids.iter().enumerate().map(|(v, &id)| (id, v)).collect();
        let mut v = *index.get(&hit.start).ok_or("unknown start")?;
        if mode != Mode::Infix && v != 0 { return Err("start is not the source".into()); }
        let mut text = vec![];
        for id in &hit.walk {
            let u = *index.get(id).ok_or("unknown ID on the walk")?;
            if !self.next[v].contains(&u) { return Err(format!("no edge into {id}")); }
            text.push(self.bytes[u]);
            v = u;
        }
        if self.ids[v] != hit.end { return Err("wrong end".into()); }
        if mode == Mode::Global && !self.stop[v] { return Err("walk does not reach the sink".into()); }
        let (mut i, mut j, mut cost, mut last) = (0, 0, 0, 0);
        for &(op, n) in &hit.runs {
            if n == 0 || op == last { return Err("runs are not coalesced".into()); }
            last = op;
            if op != DELETE && i + n > q.len() || op != INSERT && j + n > text.len() {
                return Err("run past the end".into());
            }
            match op {
                MATCH | MISMATCH => {
                    if (0..n).any(|k| (q[i + k] == text[j + k]) != (op == MATCH)) { return Err("wrong pair".into()); }
                    if op == MISMATCH { cost += n as u64 * fees.mismatch; }
                }
                _ => cost += fees.gaps.iter().map(|g| g.0 + n as u64 * g.1).min().unwrap(),
            }
            if op != DELETE { i += n; }
            if op != INSERT { j += n; }
        }
        if (i, j) != (q.len(), text.len()) { return Err("runs do not consume both inputs".into()); }
        if cost != hit.score { return Err(format!("runs cost {cost}, not {}", hit.score)); }
        Ok(())
    }
}
