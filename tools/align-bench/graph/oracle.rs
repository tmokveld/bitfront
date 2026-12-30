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
pub enum Mode { Global, Prefix, Infix, Overlap([usize; 4]), Local(u64) }

impl Mode {
    pub fn reward(self) -> u64 { if let Self::Local(r) = self { r } else { 0 } }

    fn start(self, i: usize, prefix: usize) -> bool {
        match self {
            Self::Global | Self::Prefix => i == 0 && prefix == 0,
            Self::Infix => i == 0,
            Self::Overlap([qp, _, gp, _]) => i <= qp && prefix <= gp && (i == 0 || prefix == 0),
            Self::Local(_) => true,
        }
    }

    fn stop(self, rest: usize, suffix: usize) -> bool {
        match self {
            Self::Global => rest == 0 && suffix == 0,
            Self::Prefix | Self::Infix => rest == 0,
            Self::Overlap([_, qs, _, gs]) => rest <= qs && suffix <= gs && (rest == 0 || suffix == 0),
            Self::Local(_) => true,
        }
    }
}

/// `(open, extend)` per line. The mismatch is charged per byte.
pub struct Fees<'a> { pub mismatch: u64, pub gaps: &'a [(u64, u64)] }

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Hit {
    pub score: u64,
    pub query: (usize, usize),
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

    // Unweighted searches from the source and all possible stops,
    // independent of the order used for scoring.
    fn distances(&self) -> (Vec<usize>, Vec<usize>) {
        let search = |edges: &[Vec<usize>], sources: Vec<usize>| {
            let mut dist = vec![usize::MAX; edges.len()];
            for &s in &sources { dist[s] = 0; }
            let mut queue = std::collections::VecDeque::from(sources);
            while let Some(v) = queue.pop_front() {
                for &u in &edges[v] {
                    if dist[u] == usize::MAX {
                        dist[u] = dist[v] + 1;
                        queue.push_back(u);
                    }
                }
            }
            dist
        };
        (search(&self.next, vec![0]), search(&self.prev, (0..self.stop.len()).filter(|&v| self.stop[v]).collect()))
    }

    // Minimize missed reward plus cost, scattering outgoing offers.
    // A local restart forfeits all rewards before its starting row.
    fn close(&self, fees: &Fees<'_>, mode: Mode, prefix: &[usize], i: usize, row: &mut [Cell]) {
        for v in 0..row.len() {
            let c = &mut row[v];
            if mode.start(i, prefix[v]) { c.h = c.h.min(i as u64 * mode.reward()); }
            for f in 0..fees.gaps.len() { c.h = c.h.min(c.ins[f]).min(c.del[f]); }
            let here = *c;
            for &u in &self.next[v] {
                for (f, &(open, extend)) in fees.gaps.iter().enumerate() {
                    let d = &mut row[u].del[f];
                    *d = (*d).min(here.h + open + extend).min(here.del[f] + extend);
                }
            }
        }
    }

    fn advance(&self, fees: &Fees<'_>, reward: u64, byte: u8, above: &[Cell], row: &mut Vec<Cell>) {
        row.clear();
        row.resize(above.len(), DEAD);
        for (v, c) in above.iter().enumerate() {
            for (f, &(open, extend)) in fees.gaps.iter().enumerate() {
                row[v].ins[f] = (c.h + open).min(c.ins[f]) + extend + reward;
            }
            for &u in &self.next[v] {
                let fee = if self.bytes[u] == byte { 0 } else { fees.mismatch + reward };
                row[u].h = row[u].h.min(c.h + fee);
            }
        }
    }

    pub fn solve(&self, q: &[u8], mode: Mode, fees: &Fees<'_>) -> Hit {
        let step = q.len().isqrt().max(1);
        let (prefix, suffix) = self.distances();
        let reward = mode.reward();
        let mut saved = vec![];
        let (mut row, mut next) = (vec![DEAD; self.ids.len()], vec![]);
        let mut best = (INF, 0, 0, 0, 0);
        for i in 0..=q.len() {
            if i > 0 {
                self.advance(fees, reward, q[i - 1], &row, &mut next);
                std::mem::swap(&mut row, &mut next);
            }
            self.close(fees, mode, &prefix, i, &mut row);
            if i % step == 0 { saved.push(row.clone()); }
            for (v, cell) in row.iter().enumerate() {
                if !mode.stop(q.len() - i, suffix[v]) { continue; }
                let order = if reward == 0 { (self.ids[v], i) } else { (i, self.ids[v]) };
                let loss = cell.h + reward * (q.len() - i) as u64;
                best = best.min((loss, order.0, order.1, v, i));
            }
        }
        let (loss, _, _, mut v, stop) = best;
        let end = self.ids[v];
        assert!(loss < INF);
        let score = if reward == 0 { loss } else { reward * q.len() as u64 - loss };

        let mut block = vec![];
        let mut base = usize::MAX;
        let (mut walk, mut ops) = (vec![], vec![]);
        let mut i = stop;
        // None at a completed price. Otherwise the direction and the
        // lines that still attain the chosen suffix.
        let mut state: Option<(u8, [bool; 2])> = None;
        loop {
            // Load rows for i and i - 1.
            let slab = i.saturating_sub(1) / step;
            if slab != base {
                base = slab;
                block = vec![saved[slab].clone()];
                for &b in &q[slab * step..q.len().min((slab + 1) * step)] {
                    let mut r = vec![];
                    self.advance(fees, reward, b, block.last().unwrap(), &mut r);
                    self.close(fees, mode, &prefix, slab * step + block.len(), &mut r);
                    block.push(r);
                }
            }
            let here = &block[i - slab * step];
            let above = (i > 0).then(|| &block[i - 1 - slab * step]);
            let c = here[v];
            if state.is_none() {
                if mode.start(i, prefix[v]) && c.h == i as u64 * reward { break; }
                if let Some(above) = above.filter(|_| v != 0) {
                    let equal = self.bytes[v] == q[i - 1];
                    let fee = if equal { 0 } else { fees.mismatch + reward };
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
            let extra = if op == INSERT { reward } else { 0 };
            let kept = |from: [u64; 2], to: [u64; 2]| -> [bool; 2] {
                std::array::from_fn(|f| f < fees.gaps.len() && lines[f] && from[f] + fees.gaps[f].1 + extra == to[f])
            };
            let opens = |h: u64, to: [u64; 2]| fees.gaps.iter().enumerate()
                .any(|(f, g)| lines[f] && h + g.0 + g.1 + extra == to[f]);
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
        Hit { score, query: (i, stop), start: self.ids[v], end, walk, runs }
    }

    /// Follow a reported answer on the original edges and price its runs.
    /// This needs no table, so it also covers cases too large to solve.
    pub fn replay(&self, q: &[u8], mode: Mode, fees: &Fees<'_>, hit: &Hit) -> Result<(), String> {
        let index: HashMap<_, _> = self.ids.iter().enumerate().map(|(v, &id)| (id, v)).collect();
        let mut v = *index.get(&hit.start).ok_or("unknown start")?;
        let (prefix, suffix) = self.distances();
        let (from, to) = hit.query;
        if from > to || to > q.len() || !mode.start(from, prefix[v]) { return Err("illegal start or range".into()); }
        let mut text = vec![];
        for id in &hit.walk {
            let u = *index.get(id).ok_or("unknown ID on the walk")?;
            if !self.next[v].contains(&u) { return Err(format!("no edge into {id}")); }
            text.push(self.bytes[u]);
            v = u;
        }
        if self.ids[v] != hit.end { return Err("wrong end".into()); }
        if !mode.stop(q.len() - to, suffix[v]) { return Err("illegal end".into()); }
        let q = &q[from..to];
        let mut earned = 0;
        let (mut i, mut j, mut cost, mut last) = (0, 0, 0, 0);
        for &(op, n) in &hit.runs {
            if n == 0 || op == last { return Err("runs are not coalesced".into()); }
            last = op;
            if op != DELETE && n > q.len() - i || op != INSERT && n > text.len() - j {
                return Err("run past the end".into());
            }
            match op {
                MATCH | MISMATCH => {
                    if (0..n).any(|k| (q[i + k] == text[j + k]) != (op == MATCH)) { return Err("wrong pair".into()); }
                    if op == MISMATCH { cost += n as u64 * fees.mismatch; } else { earned += n as u64 * mode.reward(); }
                }
                INSERT | DELETE => cost += fees.gaps.iter().map(|g| g.0 + n as u64 * g.1).min().unwrap(),
                _ => return Err("unknown operation".into()),
            }
            if op != DELETE { i += n; }
            if op != INSERT { j += n; }
        }
        if (i, j) != (q.len(), text.len()) { return Err("runs do not consume both inputs".into()); }
        if mode.reward() > 0 {
            if earned != cost + hit.score { return Err("wrong similarity".into()); }
        } else if cost != hit.score { return Err(format!("runs cost {cost}, not {}", hit.score)); }
        Ok(())
    }
}
