//! Exact second search, excluding every history with the winning walk.
//! At each cut keep an unrestricted cell and one that excludes the
//! winning prefix through that cut (empty off the winning walk).
use super::{
    Cell, Dag, Error, FreeEnds, Placement, Prices,
    batch::Mode,
    clipped::{self, End, Flanks},
    reserved,
    scalar::{INF, Row},
    trace::{self, Cursor},
};

// A rank cannot be this sentinel. Source rank zero denotes the first
// charged byte, regardless of the cut immediately preceding that byte.
const OFF: usize = usize::MAX;

pub(super) struct Exclusion<'a> {
    dag: &'a Dag,
    prior: Vec<usize>,
    last: usize,
    width: usize,
    cuts: Vec<Flanks>,
}

impl<'a> Exclusion<'a> {
    pub fn new(dag: &'a Dag, walk: &[usize], mode: Mode) -> Result<Self, Error> {
        let width = dag.width().checked_mul(2).ok_or(Error::InputTooLong)?;
        let mut prior = reserved(dag.width())?;
        let mut last = 0;
        let mut ids = walk.iter().copied();
        let mut next = ids.next();
        // The canonical walk is already topologically ordered.
        for v in 0..dag.width() {
            prior.push(if Some(dag.id(v)) == next {
                next = ids.next();
                std::mem::replace(&mut last, v)
            } else {
                OFF
            });
        }
        debug_assert!(next.is_none());
        let cuts = if matches!(mode, Mode::Local { .. }) {
            Vec::new()
        } else {
            clipped::distances(dag)?
        };
        Ok(Self {
            dag,
            prior,
            last,
            width,
            cuts,
        })
    }

    pub fn solve<const N: usize>(
        &self,
        prices: Prices<N>,
        mode: Mode,
        q: &[u8],
        bound: Option<usize>,
    ) -> Result<Option<Placement>, Error> {
        self.with_stride(
            prices,
            mode,
            q,
            bound,
            trace::spacing::<N>(q.len(), self.width),
        )
    }

    pub(super) fn with_stride<const N: usize>(
        &self,
        prices: Prices<N>,
        mode: Mode,
        q: &[u8],
        bound: Option<usize>,
        stride: usize,
    ) -> Result<Option<Placement>, Error> {
        let free = match mode {
            Mode::Global => FreeEnds::default(),
            Mode::Infix => FreeEnds {
                graph_prefix: usize::MAX,
                graph_suffix: usize::MAX,
                ..Default::default()
            },
            Mode::Prefix => FreeEnds {
                graph_suffix: usize::MAX,
                ..Default::default()
            },
            Mode::Overlap(free) => free,
            Mode::Local { reward } => {
                return Search::<N, true> {
                    graph: self,
                    q,
                    prices,
                    free: FreeEnds::default(),
                    reward: reward as u128,
                }
                .place(bound, stride);
            }
        };
        Search::<N, false> {
            graph: self,
            q,
            prices,
            free,
            reward: 0,
        }
        .place(bound, stride)
    }

    fn terminal(&self, v: usize) -> bool {
        self.last == 0 || v == self.last
    }
}

// Inserts stay at v. Moving back from v to a predecessor u can keep
// matching the forbidden prefix only at the expected predecessor.
// At the first byte we must exclude every empty predecessor history.
#[derive(Default, Clone, Copy)]
struct Choice {
    rank: usize,
    prior: usize,
    restricted: bool,
}
impl Choice {
    fn keep(self, u: usize) -> bool {
        self.restricted && (u == self.rank || self.prior == 0 || self.prior == u)
    }
    fn index(self, u: usize) -> usize {
        2 * u + usize::from(self.keep(u))
    }
}

#[derive(Default, Clone, Copy)]
struct Layer<'a, const N: usize> {
    cells: &'a [Cell<N>],
    choice: Choice,
}
impl<const N: usize> Row<N> for Layer<'_, N> {
    fn at(self, u: usize) -> Cell<N> {
        self.cells[self.choice.index(u)]
    }
}

struct Search<'a, const N: usize, const LOCAL: bool> {
    graph: &'a Exclusion<'a>,
    q: &'a [u8],
    prices: Prices<N>,
    free: FreeEnds,
    reward: u128,
}

impl<const N: usize, const LOCAL: bool> Search<'_, N, LOCAL> {
    // INF means no history. In local mode this differs from a restart
    // at score zero. In cost mode a reachable overflow differs from INF.
    fn choose(x: u128, y: u128) -> u128 {
        if !LOCAL {
            x.min(y)
        } else if x == INF {
            y
        } else if y == INF {
            x
        } else {
            x.max(y)
        }
    }

    fn pay(x: u128, fee: u128) -> u128 {
        if x == INF {
            INF
        } else if LOCAL {
            if x > fee { x - fee } else { INF }
        } else {
            // Both operands are bounded by twice the largest word.
            (x + fee).min(usize::MAX as u128 + 1)
        }
    }

    fn gaps(&self, best: u128, active: [u128; N]) -> [u128; N] {
        std::array::from_fn(|f| {
            Self::choose(
                Self::pay(best, self.prices.first[f]),
                Self::pay(active[f], self.prices.extend[f]),
            )
        })
    }

    fn row(&self, i: usize, above: &[Cell<N>], cells: &mut [Cell<N>]) {
        let g = self.graph;
        for v in 0..g.dag.width() {
            let seed = LOCAL
                || i == 0 && g.cuts[v].prefix <= self.free.graph_prefix
                || v == 0 && i <= self.free.query_prefix;
            for restricted in [false, true] {
                let choice = Choice {
                    rank: v,
                    prior: g.prior[v],
                    restricted,
                };
                let mut best = if seed && (!restricted || choice.prior != OFF) {
                    0
                } else {
                    INF
                };
                let mut delete = [INF; N];
                let mut insert = [INF; N];
                // A free cut may itself be forbidden. Keep paid arrivals
                // including deletions in row zero and insertions at source.
                if v != 0 {
                    let mut pair = INF;
                    let mut open = INF;
                    let mut extend = [INF; N];
                    for &u in g.dag.incoming(v) {
                        let k = choice.index(u);
                        open = Self::choose(open, cells[k].best);
                        for (x, y) in extend.iter_mut().zip(cells[k].delete) {
                            *x = Self::choose(*x, y);
                        }
                        if i != 0 {
                            pair = Self::choose(pair, above[k].best);
                        }
                    }
                    delete = self.gaps(open, extend);
                    if pair != INF {
                        let offer = if self.q[i - 1] == g.dag.byte(v) {
                            pair + self.reward
                        } else {
                            Self::pay(pair, self.prices.mismatch)
                        };
                        best = Self::choose(best, offer);
                    }
                }
                let k = choice.index(v);
                if i != 0 {
                    insert = self.gaps(above[k].best, above[k].insert);
                }
                for f in 0..N {
                    best = Self::choose(best, Self::choose(insert[f], delete[f]));
                }
                cells[k] = Cell {
                    best,
                    insert,
                    delete,
                };
            }
        }
    }

    fn scan(&self, end: &mut End, i: usize, cells: &[Cell<N>]) {
        let g = self.graph;
        let mut offer = |v| {
            let value = cells[2 * v + usize::from(g.terminal(v))].best;
            if value != INF {
                end.offer::<LOCAL>(g.dag, i, v, value);
            }
        };
        if LOCAL || i == self.q.len() {
            for v in 0..g.dag.width() {
                if LOCAL || g.cuts[v].suffix <= self.free.graph_suffix {
                    offer(v);
                }
            }
        } else if i >= self.q.len() - self.free.query_suffix {
            for &v in g.dag.incoming(g.dag.width()) {
                offer(v);
            }
        }
    }

    // A saved row contains both cells and all open gap families.
    fn fill(&self, table: &mut [Cell<N>], from: usize, len: usize, mut end: Option<&mut End>) {
        let width = self.graph.width;
        let mut rows = table.chunks_exact_mut(width);
        let mut prev = rows.next().unwrap();
        for (j, row) in rows.take(len).enumerate() {
            let i = from + j + 1;
            self.row(i, prev, row);
            if let Some(e) = &mut end {
                self.scan(e, i, row);
            }
            prev = row;
        }
    }

    fn place(&self, bound: Option<usize>, stride: usize) -> Result<Option<Placement>, Error> {
        let g = self.graph;
        let width = g.width;
        // All extra storage belongs to this call. Reuse the ordinary
        // checked allocation and checkpoint budget without touching a worker.
        let mut cache = Vec::new();
        let mut spill = Vec::new();
        let (saved, table) = trace::history(self.q.len(), width, stride, &mut cache, &mut spill)?;
        let mut end = End::new::<LOCAL>();
        self.row(0, &[], &mut table[..width]);
        self.scan(&mut end, 0, &table[..width]);
        let last = saved.len() / width;
        for block in 0..=last {
            let from = block * stride;
            let len = stride.min(self.q.len() - from);
            self.fill(table, from, len, Some(&mut end));
            if block < last {
                let copy = &mut saved[block * width..][..width];
                copy.copy_from_slice(&table[len * width..][..width]);
                table[..width].copy_from_slice(copy);
            }
        }
        if end.value == INF || LOCAL && end.value == 0 {
            return Ok(None);
        }
        if !LOCAL && bound.is_none() && end.value > usize::MAX as u128 {
            return Err(Error::ScoreOverflow);
        }
        let limit = bound.unwrap_or(if LOCAL { 0 } else { usize::MAX });
        let Some(score) = end.accept::<LOCAL>(limit)? else {
            return Ok(None);
        };
        let mut cursor = Cursor::new(end.row, score, end.rank);
        let mut restricted = g.terminal(end.rank);
        // Carry rank, open families and the exclusion state across
        // seams. The preceding block owns deletions at a boundary.
        let mut i = end.row;
        'blocks: for block in (0..=end.row.saturating_sub(1) / stride).rev() {
            let from = block * stride;
            if block != last {
                if block == 0 {
                    self.row(0, &[], &mut table[..width]);
                } else {
                    table[..width].copy_from_slice(&saved[(block - 1) * width..][..width]);
                }
                self.fill(table, from, i - from, None);
            }
            while i > from || from == 0 {
                let v = cursor.rank();
                let choice = Choice {
                    rank: v,
                    prior: g.prior[v],
                    restricted,
                };
                let row = |j: usize| Layer {
                    choice,
                    cells: &table[j * width..][..width],
                };
                if (LOCAL || i == 0 || v == 0) && row(i - from).at(v).best == 0 && cursor.restart(i)
                {
                    break 'blocks;
                }
                i -= cursor.take::<LOCAL, _>(
                    self.prices,
                    self.reward,
                    g.dag,
                    &self.q[from..i],
                    &row,
                )?;
                restricted = choice.keep(cursor.rank());
            }
        }
        Ok(Some(cursor.placement(g.dag, end.rank)))
    }
}
