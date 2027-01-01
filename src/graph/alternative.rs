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
mod price;
use price::{Entry, Value, narrow};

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

/// Global trial rows hold two cells per retained rank. If a complete
/// alignment costs at most k it inserts at most r = prices.gaps(k)
/// bytes. At rank v it could have spelled at most v bytes so far and
/// can spell at most V - v more. Thus i - r <= v <= V + r - (m - i).
#[derive(Clone, Copy)]
pub(super) struct Band {
    radius: usize,
    width: usize,
}

impl Band {
    fn first<const COMPACT: bool>(self, i: usize) -> usize {
        if COMPACT {
            i.saturating_sub(self.radius)
        } else {
            0
        }
    }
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

    pub(super) fn band<const N: usize>(
        &self,
        prices: Prices<N>,
        m: usize,
        k: usize,
    ) -> Option<Band> {
        let radius = prices.gaps(k);
        let ranks = self
            .dag
            .width()
            .checked_add(radius)?
            .checked_add(radius)?
            .checked_sub(m)?;
        // A winner through k guarantees a nonempty row even at i = m.
        (ranks > 0 && m.saturating_sub(radius) < self.dag.width()).then(|| Band {
            radius,
            width: 2 * ranks.min(self.dag.width()),
        })
    }

    pub(super) fn trial<const N: usize>(
        &self,
        prices: Prices<N>,
        m: usize,
        winner: usize,
        bound: Option<usize>,
    ) -> Option<(usize, Band)> {
        // An artificial cap must never hide an overflow on the other
        // strand. Inserting the read and deleting any one walk gives a
        // representable upper bound for every walk in either orientation.
        if m < 32
            || bound.is_none()
                && prices.first[0].saturating_mul(m as u128 + self.dag.width() as u128)
                    > usize::MAX as u128
        {
            return None;
        }
        let k = winner.saturating_add(8).min(bound.unwrap_or(usize::MAX));
        let band = self.band(prices, m, k)?;
        (band.width <= self.width / 2).then_some((k, band))
    }

    pub fn solve<const N: usize>(
        &self,
        prices: Prices<N>,
        mode: Mode,
        q: &[u8],
        bound: Option<usize>,
        band: Option<Band>,
    ) -> Result<Option<Placement>, Error> {
        let stride = trace::spacing::<N>(q.len(), band.map_or(self.width, |b| b.width));
        if narrow(prices, mode, q.len(), self.dag.nodes().len()) {
            self.typed::<u32, N>(prices, mode, q, bound, band, stride)
        } else {
            self.typed::<u128, N>(prices, mode, q, bound, band, stride)
        }
    }

    // The script and checkpoint tests force every legal representation.
    #[cfg(test)]
    pub(super) fn with_stride<const N: usize>(
        &self,
        prices: Prices<N>,
        mode: Mode,
        q: &[u8],
        bound: Option<usize>,
        band: Option<Band>,
        stride: usize,
    ) -> Result<Option<Placement>, Error> {
        let wide = self.typed::<u128, N>(prices, mode, q, bound, band, stride);
        if narrow(prices, mode, q.len(), self.dag.nodes().len()) {
            assert_eq!(
                self.typed::<u32, N>(prices, mode, q, bound, band, stride),
                wide
            );
        }
        wide
    }

    fn typed<T: Value, const N: usize>(
        &self,
        prices: Prices<N>,
        mode: Mode,
        q: &[u8],
        bound: Option<usize>,
        band: Option<Band>,
        stride: usize,
    ) -> Result<Option<Placement>, Error> {
        let full = Band {
            radius: 0,
            width: self.width,
        };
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
                    band: full,
                }
                .place::<T, false>(bound, stride);
            }
        };
        let search = Search::<N, false> {
            graph: self,
            q,
            prices,
            free,
            reward: 0,
            band: band.unwrap_or(full),
        };
        if band.is_some() {
            debug_assert!(mode == Mode::Global && bound.is_some());
            search.place::<T, true>(bound, stride)
        } else {
            search.place::<T, false>(bound, stride)
        }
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
struct Layer<'a, T, const N: usize, const COMPACT: bool> {
    cells: &'a [Entry<T, N>],
    choice: Choice,
    base: usize,
}
impl<T: Value, const N: usize, const COMPACT: bool> Layer<'_, T, N, COMPACT> {
    fn read(self, u: usize) -> Entry<T, N> {
        let k = self.choice.index(u);
        if COMPACT {
            // A predecessor below the origin wraps outside the slice.
            self.cells
                .get(k.wrapping_sub(self.base))
                .copied()
                .unwrap_or(Entry::DEAD)
        } else {
            self.cells[k]
        }
    }
}

impl<T: Value, const N: usize, const COMPACT: bool> Row<N> for Layer<'_, T, N, COMPACT> {
    fn at(self, u: usize) -> Cell<N> {
        self.read(u).wide()
    }
}

struct Search<'a, const N: usize, const LOCAL: bool> {
    graph: &'a Exclusion<'a>,
    q: &'a [u8],
    prices: Prices<N>,
    free: FreeEnds,
    reward: u128,
    band: Band,
}

impl<const N: usize, const LOCAL: bool> Search<'_, N, LOCAL> {
    // DEAD means no history. In local mode this differs from a restart
    // at score zero. In cost mode a reachable overflow differs from INF.
    fn choose<T: Value>(x: T, y: T) -> T {
        if !LOCAL {
            x.min(y)
        } else if x == T::DEAD {
            y
        } else if y == T::DEAD {
            x
        } else {
            x.max(y)
        }
    }

    fn pay<T: Value>(x: T, fee: u128) -> T {
        let fee = T::fee(fee);
        if x == T::DEAD {
            T::DEAD
        } else if LOCAL {
            if x > fee { x - fee } else { T::DEAD }
        } else {
            x.charge(fee)
        }
    }

    fn gaps<T: Value>(&self, best: T, active: [T; N]) -> [T; N] {
        std::array::from_fn(|f| {
            Self::choose(
                Self::pay(best, self.prices.first[f]),
                Self::pay(active[f], self.prices.extend[f]),
            )
        })
    }

    fn ranks<const COMPACT: bool>(&self, i: usize) -> std::ops::Range<usize> {
        let first = self.band.first::<COMPACT>(i);
        // Both summands are bounded by the checked full rank count.
        first..(first + self.band.width / 2).min(self.graph.dag.width())
    }

    fn row<T: Value, const COMPACT: bool>(
        &self,
        i: usize,
        above: &[Entry<T, N>],
        cells: &mut [Entry<T, N>],
    ) {
        let g = self.graph;
        let ranks = self.ranks::<COMPACT>(i);
        let base = 2 * ranks.start;
        let prev = 2 * self.band.first::<COMPACT>(i.saturating_sub(1));
        for v in ranks {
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
                    T::ZERO
                } else {
                    T::DEAD
                };
                let mut delete = [T::DEAD; N];
                let mut insert = [T::DEAD; N];
                let previous = Layer::<T, N, COMPACT> {
                    cells: above,
                    choice,
                    base: prev,
                };
                // A free cut may itself be forbidden. Keep paid arrivals
                // including deletions in row zero and insertions at source.
                if v != 0 {
                    let mut pair = T::DEAD;
                    let mut open = T::DEAD;
                    let mut extend = [T::DEAD; N];
                    let current = Layer::<T, N, COMPACT> {
                        cells,
                        choice,
                        base,
                    };
                    for &u in g.dag.incoming(v) {
                        let from = current.read(u);
                        open = Self::choose(open, from.best);
                        for (x, y) in extend.iter_mut().zip(from.delete) {
                            *x = Self::choose(*x, y);
                        }
                        if i != 0 {
                            pair = Self::choose(pair, previous.read(u).best);
                        }
                    }
                    delete = self.gaps(open, extend);
                    if pair != T::DEAD {
                        let offer = if self.q[i - 1] == g.dag.byte(v) {
                            pair + T::fee(self.reward)
                        } else {
                            Self::pay(pair, self.prices.mismatch)
                        };
                        best = Self::choose(best, offer);
                    }
                }
                if i != 0 {
                    let from = previous.read(v);
                    insert = self.gaps(from.best, from.insert);
                }
                for f in 0..N {
                    best = Self::choose(best, Self::choose(insert[f], delete[f]));
                }
                cells[choice.index(v) - base] = Entry {
                    best,
                    insert,
                    delete,
                };
            }
        }
    }

    fn scan<T: Value, const COMPACT: bool>(&self, end: &mut End, i: usize, cells: &[Entry<T, N>]) {
        let g = self.graph;
        let ranks = self.ranks::<COMPACT>(i);
        let first = ranks.start;
        let mut offer = |v| {
            let value = cells[2 * (v - first) + usize::from(g.terminal(v))].best;
            if value != T::DEAD {
                end.offer::<LOCAL>(g.dag, i, v, value.into());
            }
        };
        if LOCAL || i == self.q.len() {
            for v in ranks {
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
    fn fill<T: Value, const COMPACT: bool>(
        &self,
        table: &mut [Entry<T, N>],
        from: usize,
        len: usize,
        mut end: Option<&mut End>,
    ) {
        let width = self.band.width;
        let mut rows = table.chunks_exact_mut(width);
        let mut prev = rows.next().unwrap();
        for (j, row) in rows.take(len).enumerate() {
            let i = from + j + 1;
            self.row::<T, COMPACT>(i, prev, row);
            if let Some(e) = &mut end {
                self.scan::<T, COMPACT>(e, i, row);
            }
            prev = row;
        }
    }

    fn place<T: Value, const COMPACT: bool>(
        &self,
        bound: Option<usize>,
        stride: usize,
    ) -> Result<Option<Placement>, Error> {
        let g = self.graph;
        let width = self.band.width;
        let (mut data, split) = Entry::<T, N>::history(self.q.len(), width, stride)?;
        let (saved, table) = data.split_at_mut(split);
        let mut end = End::new::<LOCAL>();
        self.row::<T, COMPACT>(0, &[], &mut table[..width]);
        self.scan::<T, COMPACT>(&mut end, 0, &table[..width]);
        let last = saved.len() / width;
        for block in 0..=last {
            let from = block * stride;
            let len = stride.min(self.q.len() - from);
            self.fill::<T, COMPACT>(table, from, len, Some(&mut end));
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
                    self.row::<T, COMPACT>(0, &[], &mut table[..width]);
                } else {
                    table[..width].copy_from_slice(&saved[(block - 1) * width..][..width]);
                }
                self.fill::<T, COMPACT>(table, from, i - from, None);
            }
            while i > from || from == 0 {
                let v = cursor.rank();
                let choice = Choice {
                    rank: v,
                    prior: g.prior[v],
                    restricted,
                };
                let row = |j: usize| Layer::<T, N, COMPACT> {
                    choice,
                    cells: &table[j * width..][..width],
                    base: 2 * self.band.first::<COMPACT>(from + j),
                };
                if (LOCAL || i == 0 || v == 0)
                    && row(i - from).read(v).best == T::ZERO
                    && cursor.restart(i)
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
