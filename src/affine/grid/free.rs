//! Unpruned rectangles with free ends. Each incoming edge has a free
//! prefix. Integrate the two outgoing edges to choose the preferred end.

use super::{Decline, Edge, MAX_EDGES, Model, PAD, Slab, TILE, Workspace, band::checkpoint, direct, fill, grow, kernel};
use std::cmp::Reverse;

// Prices are relative to the start of the edge, including its corner.
fn prices(edges: &[Edge], start: i64) -> impl Iterator<Item = i64> + '_ {
    std::iter::once(start).chain(edges.iter().scan(start, |price, edge| {
        *price += i64::from(edge.delta);
        Some(*price)
    }))
}

impl Workspace {
    pub(in crate::affine) fn free<const TRACE: bool, const REVERSE: bool>(
        &mut self, model: Model, query: &[u8], target: &[u8], [qp, qs, tp, ts]: [usize; 4],
    ) -> Result<(usize, usize, usize), Decline> {
        let (n, m) = (query.len(), target.len());
        self.band = Default::default();
        self.rows.active = false;
        grow(&mut self.symbols, m + 2 * PAD)?;
        let symbols = &mut self.symbols[..m + 2 * PAD];
        for (j, slot) in symbols[PAD..PAD + m].iter_mut().enumerate() {
            *slot = target[if REVERSE { j } else { m - 1 - j }] as i8;
        }

        grow(&mut self.edges, n + m + PAD)?;
        let (left, top) = self.edges.split_at_mut(n);
        left[..qp].fill(Edge::default());
        top[..tp].fill(Edge::default());
        model.axis(&mut left[qp..]);
        model.axis(&mut top[tp..m]);
        if REVERSE {
            // Backward searches only need an endpoint. Reverse one slab
            // at a time, using the same rolling edges as in a forward fill.
            debug_assert!(!TRACE);
            let mut buffer = [0; TILE];
            for (rows, side) in query.rchunks(TILE).zip(left.chunks_mut(TILE)) {
                let q = &mut buffer[..rows.len()];
                q.copy_from_slice(rows);
                q.reverse();
                fill::<false>(model, q, symbols, top, side, &mut []);
            }
        } else if TRACE && !direct(n, m) {
            grow(&mut self.history, kernel::vectors(TILE, TILE))?;
            grow(&mut self.slabs, n.div_ceil(TILE))?;
            self.saved.clear();
            self.height = TILE;
            for (k, (rows, side)) in query.chunks(TILE).zip(left.chunks_mut(TILE)).enumerate() {
                self.slabs[k] = Slab { column: 0, offset: self.saved.len() };
                for j in (0..m).step_by(TILE) {
                    let width = TILE.min(m - j);
                    checkpoint(&mut self.saved, side, &top[j..j + width], MAX_EDGES)?;
                    let s = kernel::columns(symbols, j, width);
                    fill::<false>(model, rows, s, &mut top[j..], side, &mut []);
                }
            }
        } else {
            if TRACE { grow(&mut self.history, kernel::vectors(n, m))?; }
            fill::<TRACE>(model, query, symbols, top, left, &mut self.history);
        }

        // Earliest target end, then latest query end. Include zero-length
        // intervals when the corresponding allowance spans an entire side.
        let bottom = prices(&top[..m], model.gap(n - qp)).enumerate().skip(m - ts);
        let right = prices(left, model.gap(m - tp)).enumerate().skip(n - qs);
        let (cost, j, Reverse(i)) = bottom.map(|(j, h)| (h, j, Reverse(n)))
            .chain(right.map(|(i, h)| (h, m, Reverse(i)))).min().unwrap();
        debug_assert!(cost >= 0);
        Ok((cost as usize, i, j))
    }
}
