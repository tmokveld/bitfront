//! One query layer at a time. Each byte vertex reads the previous layer and
//! only earlier ranks of the current layer. A score needs two layers, O(V)
//! space and O((query length + 1) * (V + E)) time including initialization.

use super::{Dag, Ends, Error};
use crate::affine::Gap;

// Every charge is nonnegative. Saturation above usize::MAX cannot affect a
// representable winner. In particular an *exact* usize::MAX is still finite.
pub(super) const INF: u128 = u128::MAX;

// Only N = 1 and N = 2 are used. The one-line worker pays for three
// prices per cell, the two-line worker for five.
#[derive(Clone, Copy)]
pub(super) struct Prices<const N: usize = 1> {
    pub mismatch: u128,
    pub first: [u128; N],
    pub extend: [u128; N],
}

#[derive(Clone, Copy)]
pub(super) struct Cell<const N: usize = 1> {
    pub best: u128,
    pub insert: [u128; N],
    pub delete: [u128; N],
}

impl<const N: usize> Cell<N> {
    pub const DEAD: Self = Self { best: INF, insert: [INF; N], delete: [INF; N] };

    pub fn complete(pair: u128, insert: [u128; N], delete: [u128; N]) -> Self {
        let mut best = pair;
        for f in 0..N { best = best.min(insert[f]).min(delete[f]); }
        Self { best, insert, delete }
    }
}

// Full rows have direct indices. A restricted row can give a
// predecessor outside its span an unreachable price instead.
pub(super) trait Row<const N: usize = 1>: Copy + Default {
    fn at(self, rank: usize) -> Cell<N>;
}

impl<const N: usize> Row<N> for &[Cell<N>] {
    fn at(self, rank: usize) -> Cell<N> { self[rank] }
}

// Outliers use a temporary allocation, including on a miss or error.
pub(super) const KEEP_BYTES: usize = 2 * 1024 * 1024;

pub(super) fn storage<'a, const N: usize>(
    cached: &'a mut Vec<Cell<N>>, spill: &'a mut Vec<Cell<N>>, width: usize, rows: usize,
) -> Result<&'a mut [Cell<N>], Error> {
    let len = width.checked_mul(rows)
        .filter(|&n| n <= isize::MAX as usize / size_of::<Cell<N>>())
        .ok_or(Error::InputTooLong)?;
    let buffer = if len <= KEEP_BYTES / size_of::<Cell<N>>() { cached } else { spill };
    if len > buffer.capacity() {
        *buffer = Vec::new();
        buffer.try_reserve_exact(len)?;
    }
    buffer.resize(len, Cell::DEAD);
    Ok(buffer)
}

impl<const N: usize> Prices<N> {
    // The most gap bytes a price can buy. Splitting them over several
    // gaps or both lines never makes them cheaper.
    pub(super) fn gaps(self, price: usize) -> usize {
        (0..N).map(|f| {
            let open = self.first[f] - self.extend[f];
            ((price as u128).saturating_sub(open) / self.extend[f]) as usize
        }).max().unwrap_or(0)
    }

    pub(super) fn new(mismatch: usize, gaps: [Gap; N]) -> Result<Self, Error> {
        if mismatch == 0 || gaps.iter().any(|g| g.extend == 0) {
            return Err(Error::InvalidPenalties);
        }
        Ok(Self {
            mismatch: mismatch as u128,
            first: gaps.map(|g| g.open as u128 + g.extend as u128),
            extend: gaps.map(|g| g.extend as u128),
        })
    }

    pub(super) fn gap(self, best: u128, continuing: [u128; N]) -> [u128; N] {
        std::array::from_fn(|f| {
            best.saturating_add(self.first[f]).min(continuing[f].saturating_add(self.extend[f]))
        })
    }

    // At layer zero only deletions can leave the origin. At the source
    // only insertions can advance the query. A gap can open from any best
    // state, including a gap in the opposite direction.
    pub(super) fn layer(self, dag: &Dag, above: Option<(&[Cell<N>], u8)>, row: &mut [Cell<N>]) {
        self.seeded(dag, above, row, |_| false);
    }

    // A legal free cut on an axis dominates a paid arrival there.
    // The next gap must pay a fresh opening, even on a longer branch.
    pub(super) fn seeded(
        self, dag: &Dag, above: Option<(&[Cell<N>], u8)>, row: &mut [Cell<N>],
        free: impl Fn(usize) -> bool,
    ) {
        let origin = Cell { best: 0, ..Cell::DEAD };
        row[0] = if let Some((prev, _)) = above && !free(0) {
            Cell::complete(INF, self.gap(prev[0].best, prev[0].insert), [INF; N])
        } else { origin };
        for v in 1..dag.width() {
            if free(v) {
                row[v] = origin;
                continue;
            }
            // Each open deletion can arrive on a different edge than
            // the best completed prefix or the other gap family.
            let (mut best, mut continuing, mut pair) = (INF, [INF; N], INF);
            for &p in dag.incoming(v) {
                best = best.min(row[p].best);
                for (price, offer) in continuing.iter_mut().zip(row[p].delete) {
                    *price = (*price).min(offer);
                }
                if let Some((prev, _)) = above { pair = pair.min(prev[p].best); }
            }
            let delete = self.gap(best, continuing);
            let mut insert = [INF; N];
            if let Some((prev, byte)) = above {
                insert = self.gap(prev[v].best, prev[v].insert);
                if byte != dag.byte(v) { pair = pair.saturating_add(self.mismatch); }
            }
            row[v] = Cell::complete(pair, insert, delete);
        }
    }

    pub(super) fn score(
        self, ends: Ends, query: &[u8], dag: &Dag, k: usize, scratch: &mut Vec<Cell<N>>,
    ) -> Result<Option<usize>, Error> {
        let mut spill = Vec::new();
        let rows = storage(scratch, &mut spill, dag.width(), 2)?;
        let (mut prev, mut next) = rows.split_at_mut(dag.width());
        ends.start(self, dag, prev);
        for &byte in query {
            self.layer(dag, Some((prev, byte)), next);
            std::mem::swap(&mut prev, &mut next);
        }
        Ok(ends.finish(dag, &*prev, k).map(|(cost, _)| cost))
    }
}

impl Ends {
    pub(super) fn anchored(self) -> bool { matches!(self, Self::Global | Self::Prefix) }

    pub(super) fn start<const N: usize>(self, prices: Prices<N>, dag: &Dag, row: &mut [Cell<N>]) {
        if self.anchored() {
            prices.layer(dag, None, row);
        } else {
            // Every vertex is reachable from the source. Nothing is open
            // at a free cut. Dropping a whole initial deletion run and
            // starting at its end would strictly improve the price.
            row.fill(Cell { best: 0, ..Cell::DEAD });
        }
    }

    // Every rank, including the source, can continue to the sink. With
    // a free suffix we may stop there regardless of a direct sink edge.
    pub(super) fn finish<const N: usize>(
        self, dag: &Dag, row: impl Row<N>, k: usize,
    ) -> Option<(usize, usize)> {
        let key = |&v: &usize| (row.at(v).best, dag.id(v));
        let rank = match self {
            Self::Global => dag.incoming(dag.width()).iter().copied().min_by_key(key),
            Self::Prefix | Self::Infix => (0..dag.width()).min_by_key(key),
        }.expect("a valid DAG has at least one legal end");
        let price = usize::try_from(row.at(rank).best).ok()?;
        (price <= k).then_some((price, rank))
    }
}
