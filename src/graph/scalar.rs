//! One query layer at a time. Each byte vertex reads the previous layer and
//! only earlier ranks of the current layer. A score needs two layers, O(V)
//! space and O((query length + 1) * (V + E)) time including initialization.

use super::{Dag, Ends, Error};

// Every charge is nonnegative. Saturation above usize::MAX cannot affect a
// representable winner. In particular an *exact* usize::MAX is still finite.
pub(super) const INF: u128 = u128::MAX;

#[derive(Clone, Copy)]
pub(super) struct Prices {
    pub mismatch: u128,
    pub first: u128,
    pub extend: u128,
}

#[derive(Clone, Copy)]
pub(super) struct Cell {
    pub best: u128,
    pub insert: u128,
    pub delete: u128,
}

pub(super) const DEAD: Cell = Cell { best: INF, insert: INF, delete: INF };

// Full rows have direct indices. A restricted row can give a
// predecessor outside its span an unreachable price instead.
pub(super) trait Row: Copy + Default {
    fn at(self, rank: usize) -> Cell;
}

impl Row for &[Cell] {
    fn at(self, rank: usize) -> Cell { self[rank] }
}

// Outliers use a temporary allocation, including on a miss or error.
pub(super) const KEEP_BYTES: usize = 2 * 1024 * 1024;

pub(super) fn storage<'a>(
    cached: &'a mut Vec<Cell>, spill: &'a mut Vec<Cell>, width: usize, rows: usize,
) -> Result<&'a mut [Cell], Error> {
    let len = width.checked_mul(rows)
        .filter(|&n| n <= isize::MAX as usize / size_of::<Cell>())
        .ok_or(Error::InputTooLong)?;
    let buffer = if len <= KEEP_BYTES / size_of::<Cell>() { cached } else { spill };
    if len > buffer.capacity() {
        *buffer = Vec::new();
        buffer.try_reserve_exact(len)?;
    }
    buffer.resize(len, DEAD);
    Ok(buffer)
}

impl Prices {
    pub(super) fn gap(self, best: u128, continuing: u128) -> u128 {
        best.saturating_add(self.first).min(continuing.saturating_add(self.extend))
    }

    // At layer zero only deletions can leave the origin. At the source
    // only insertions can advance the query. A gap can open from any best
    // state, including a gap in the opposite direction.
    pub(super) fn layer(self, dag: &Dag, above: Option<(&[Cell], u8)>, row: &mut [Cell]) {
        row[0] = if let Some((prev, _)) = above {
            let insert = self.gap(prev[0].best, prev[0].insert);
            Cell { best: insert, insert, delete: INF }
        } else {
            Cell { best: 0, insert: INF, delete: INF }
        };
        for v in 1..dag.width() {
            // The best open deletion can come from a different predecessor
            // than the best completed prefix. Minimize the offers separately.
            let (mut best, mut continuing, mut pair) = (INF, INF, INF);
            for &p in dag.incoming(v) {
                best = best.min(row[p].best);
                continuing = continuing.min(row[p].delete);
                if let Some((prev, _)) = above { pair = pair.min(prev[p].best); }
            }
            let delete = self.gap(best, continuing);
            let mut insert = INF;
            if let Some((prev, byte)) = above {
                insert = self.gap(prev[v].best, prev[v].insert);
                if byte != dag.byte(v) { pair = pair.saturating_add(self.mismatch); }
            }
            row[v] = Cell { best: pair.min(delete).min(insert), insert, delete };
        }
    }

    pub(super) fn score(
        self, ends: Ends, query: &[u8], dag: &Dag, k: usize, scratch: &mut Vec<Cell>,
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

    pub(super) fn start(self, prices: Prices, dag: &Dag, row: &mut [Cell]) {
        if self.anchored() {
            prices.layer(dag, None, row);
        } else {
            // Every vertex is reachable from the source. Nothing is open
            // at a free cut. Dropping a whole initial deletion run and
            // starting at its end would strictly improve the price.
            row.fill(Cell { best: 0, ..DEAD });
        }
    }

    // Every rank, including the source, can continue to the sink. With
    // a free suffix we may stop there regardless of a direct sink edge.
    pub(super) fn finish(self, dag: &Dag, row: impl Row, k: usize) -> Option<(usize, usize)> {
        let key = |&v: &usize| (row.at(v).best, dag.id(v));
        let rank = match self {
            Self::Global => dag.incoming(dag.width()).iter().copied().min_by_key(key),
            Self::Prefix | Self::Infix => (0..dag.width()).min_by_key(key),
        }.expect("a valid DAG has at least one legal end");
        let price = usize::try_from(row.at(rank).best).ok()?;
        (price <= k).then_some((price, rank))
    }
}
