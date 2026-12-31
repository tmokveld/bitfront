//! Free query flanks change both the initial layer and the eligible
//! endpoints. Never apply a whole-query trial or reserve to these rows.

use super::adaptive::{Answer, Worker};
use super::scalar::{self, INF};
use super::trace::{self, Cursor};
use super::{Cell, Dag, Error, FreeEnds, OverlapError, Prices, reserved, strip};

// Shortest real prefix through this vertex and suffix strictly after
// it. They can be chosen independently on either side of the charged
// subpath, since each joins at the very same cut.
#[derive(Clone, Copy)]
pub(super) struct Flanks {
    pub prefix: usize,
    pub suffix: usize,
}

pub(super) fn distances(dag: &Dag) -> Result<Vec<Flanks>, Error> {
    let w = dag.width();
    let mut cuts = reserved::<Flanks>(w)?;
    // Every vertex is reachable and co-reachable. Both finite lengths
    // are at most w - 1. The sink itself contributes no byte.
    cuts.push(Flanks { prefix: 0, suffix: w });
    for v in 1..w {
        let prefix = dag.incoming(v).iter().map(|&u| cuts[u].prefix + 1).min().unwrap();
        cuts.push(Flanks { prefix, suffix: w });
    }
    for &v in dag.incoming(w) { cuts[v].suffix = 0; }
    for v in (1..w).rev() {
        let next = cuts[v].suffix + 1;
        for &u in dag.incoming(v) { cuts[u].suffix = cuts[u].suffix.min(next); }
    }
    Ok(cuts)
}

// LOCAL is a separate maximization recurrence. Keep the score, path
// and worker allocation policies shared with bounded overlap.
#[derive(Clone, Copy)]
pub(super) struct Region<'a, const N: usize, const LOCAL: bool> {
    pub dag: &'a Dag,
    pub query: &'a [u8],
    pub prices: Prices<N>,
    pub limit: usize,
    pub reward: u128,
    pub free: FreeEnds,
    pub cuts: &'a [Flanks],
}

impl<const N: usize, const F: usize> Worker<N, F> {
    pub fn overlap(
        &mut self, query: &[u8], dag: &Dag, free: FreeEnds, limit: usize, trace: bool,
    ) -> Result<Option<Answer>, OverlapError> {
        if free.query_prefix > query.len() || free.query_suffix > query.len() {
            return Err(OverlapError::InvalidFreeEnds);
        }
        let cuts = distances(dag)?;
        let job = Region::<N, false> {
            dag, query, prices: self.prices, limit, reward: 0, free, cuts: &cuts,
        };
        Ok(job.solve(self, trace)?)
    }

    pub fn local(
        &mut self, query: &[u8], dag: &Dag, reward: usize, minimum: usize, trace: bool,
    ) -> Result<Option<Answer>, Error> {
        let job = Region::<N, true> {
            dag, query, prices: self.prices, limit: minimum, reward: reward as u128,
            free: FreeEnds::default(), cuts: &[],
        };
        job.solve(self, trace)
    }
}

pub(super) struct End {
    pub value: u128,
    pub row: usize,
    pub rank: usize,
}

impl End {
    pub fn new<const LOCAL: bool>() -> Self {
        Self { value: if LOCAL { 0 } else { INF }, row: 0, rank: 0 }
    }

    pub fn offer<const LOCAL: bool>(&mut self, dag: &Dag, row: usize, rank: usize, value: u128) {
        let wins = if LOCAL {
            value > self.value || value == self.value &&
                (row, dag.id(rank)) < (self.row, dag.id(self.rank))
        } else {
            value < self.value || value == self.value &&
                (dag.id(rank), row) < (dag.id(self.rank), self.row)
        };
        if wins { *self = Self { value, row, rank }; }
    }

    pub fn accept<const LOCAL: bool>(&self, limit: usize) -> Result<Option<usize>, Error> {
        if LOCAL {
            let score = usize::try_from(self.value).map_err(|_| Error::ScoreOverflow)?;
            Ok((score >= limit).then_some(score))
        } else {
            Ok(usize::try_from(self.value).ok().filter(|&cost| cost <= limit))
        }
    }
}

impl<const N: usize, const LOCAL: bool> Region<'_, N, LOCAL> {
    fn solve<const F: usize>(
        self, worker: &mut Worker<N, F>, trace: bool,
    ) -> Result<Option<Answer>, Error> {
        let (trial, unit) = strip::region::units(self);
        let selected = strip::region::eligible(trial);
        #[cfg(test)]
        let selected = {
            use super::adaptive::{Force, Route};
            worker.control.last = Route::default();
            match worker.control.force {
                Force::Auto => selected,
                Force::Strips => true,
                Force::Wave | Force::Wide => false,
            }
        };
        if selected {
            #[cfg(test)]
            { worker.control.last.strips = true; }
            if let Some(answer) = strip::region::attempt(trial, unit, trace, worker.packed()) {
                #[cfg(test)]
                { worker.control.last.engine = Some(super::adaptive::Engine::Strips); }
                let take = if LOCAL { answer.score >= self.limit } else { answer.score <= self.limit };
                return Ok(take.then_some(answer));
            }
        }
        #[cfg(test)]
        { worker.control.last.engine = Some(super::adaptive::Engine::Wide); }
        if trace {
            let stride = trace::spacing::<N>(self.query.len(), self.dag.width());
            self.place(worker.wide(), stride)
        } else {
            Ok(self.score(worker.wide())?.map(|score| Answer { score, hit: None }))
        }
    }

    const ZERO: Cell<N> = Cell { best: 0, insert: [0; N], delete: [0; N] };

    pub(super) fn first(self, row: &mut [Cell<N>]) {
        if LOCAL {
            row.fill(Self::ZERO);
        } else {
            self.prices.seeded(self.dag, None, row, |v| self.cuts[v].prefix <= self.free.graph_prefix);
        }
    }

    pub(super) fn layer(self, i: usize, prev: &[Cell<N>], row: &mut [Cell<N>]) {
        let byte = self.query[i - 1];
        let p = self.prices;
        if !LOCAL {
            p.seeded(self.dag, Some((prev, byte)), row, |v| v == 0 && i <= self.free.query_prefix);
            return;
        }
        // A zero gap value stands for a nonpositive paid offer. No
        // further extension can make it positive. Only H can restart.
        // At most i matches can earn points, so even the largest
        // reward times any addressable query length fits in u128.
        let gap = |h: u128, open: [u128; N]| -> [u128; N] {
            std::array::from_fn(|f| {
                h.saturating_sub(p.first[f]).max(open[f].saturating_sub(p.extend[f]))
            })
        };
        row[0] = Self::ZERO;
        for v in 1..self.dag.width() {
            let (mut best, mut continuing, mut pair) = (0, [0; N], 0);
            for &u in self.dag.incoming(v) {
                pair = pair.max(prev[u].best);
                best = best.max(row[u].best);
                for (value, offer) in continuing.iter_mut().zip(row[u].delete) {
                    *value = (*value).max(offer);
                }
            }
            let delete = gap(best, continuing);
            let insert = gap(prev[v].best, prev[v].insert);
            let mut h = if byte == self.dag.byte(v) { pair + self.reward }
                else { pair.saturating_sub(p.mismatch) };
            for f in 0..N { h = h.max(insert[f]).max(delete[f]); }
            row[v] = Cell { best: h, insert, delete };
        }
    }

    fn scan(self, end: &mut End, i: usize, row: &[Cell<N>]) {
        if LOCAL || i == self.query.len() {
            for (v, cell) in row.iter().enumerate() {
                if LOCAL || self.cuts[v].suffix <= self.free.graph_suffix {
                    end.offer::<LOCAL>(self.dag, i, v, cell.best);
                }
            }
        } else if i >= self.query.len() - self.free.query_suffix {
            // A free query suffix requires a real stop at this cut.
            for &v in self.dag.incoming(self.dag.width()) {
                end.offer::<false>(self.dag, i, v, row[v].best);
            }
        }
    }

    fn score(self, cache: &mut Vec<Cell<N>>) -> Result<Option<usize>, Error> {
        let width = self.dag.width();
        let mut spill = Vec::new();
        let rows = scalar::storage(cache, &mut spill, width, 2)?;
        let (mut prev, mut next) = rows.split_at_mut(width);
        self.first(prev);
        let mut end = End::new::<LOCAL>();
        self.scan(&mut end, 0, prev);
        for i in 1..=self.query.len() {
            self.layer(i, prev, next);
            self.scan(&mut end, i, next);
            std::mem::swap(&mut prev, &mut next);
        }
        end.accept::<LOCAL>(self.limit)
    }

    // Fill or replay one slab. Its initial row is already complete.
    fn fill(self, table: &mut [Cell<N>], from: usize, len: usize, mut end: Option<&mut End>) {
        let mut rows = table.chunks_exact_mut(self.dag.width());
        let mut prev = rows.next().unwrap();
        for (j, row) in rows.take(len).enumerate() {
            let i = from + j + 1;
            self.layer(i, prev, row);
            if let Some(e) = &mut end { self.scan(e, i, row); }
            prev = row;
        }
    }

    pub(super) fn place(
        self, cache: &mut Vec<Cell<N>>, stride: usize,
    ) -> Result<Option<Answer>, Error> {
        let width = self.dag.width();
        let mut spill = Vec::new();
        let (checkpoints, table) = trace::history(self.query.len(), width, stride, cache, &mut spill)?;
        self.first(&mut table[..width]);
        let mut end = End::new::<LOCAL>();
        self.scan(&mut end, 0, &table[..width]);
        let saved = checkpoints.len() / width;
        for block in 0..=saved {
            let from = block * stride;
            let len = stride.min(self.query.len() - from);
            self.fill(table, from, len, Some(&mut end));
            if block < saved {
                let copy = &mut checkpoints[block * width..][..width];
                copy.copy_from_slice(&table[len * width..][..width]);
                table[..width].copy_from_slice(copy);
            }
        }
        let Some(score) = end.accept::<LOCAL>(self.limit)? else { return Ok(None) };
        let mut cursor = Cursor::new(end.row, score, end.rank);
        // At a seam trace the previous slab, which owns all deletions
        // at that row. The endpoint may precede the final slab entirely.
        let last = end.row.saturating_sub(1) / stride;
        for block in (0..=last).rev() {
            let from = block * stride;
            let len = stride.min(end.row - from);
            if block != saved {
                if block == 0 {
                    self.first(&mut table[..width]);
                } else {
                    table[..width].copy_from_slice(&checkpoints[(block - 1) * width..][..width]);
                }
                self.fill(table, from, len, None);
            }
            let part = &self.query[from..][..len];
            if cursor.clipped::<LOCAL, _>(self.prices, self.reward, self.dag, from, part,
                |i| &table[i * width..][..width])?
            {
                break;
            }
        }
        Ok(Some(Answer { score, hit: Some(cursor.placement(self.dag, end.rank)) }))
    }
}
