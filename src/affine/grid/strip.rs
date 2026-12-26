//! Confine every optimal global path using a feasible guide and bounds
//! on the price of excursions between two shared paired edges. Words
//! propose the guide only. No particular anchor has to be optimal.

use super::{Decline, Edge, Model, PAD, TILE, Workspace, fill, grow, kernel, rise};

use super::anchors::{self, letter};
mod fine;
mod scan;
mod witness;

pub(super) use scan::{Script, costly};
pub(in crate::affine) use scan::{brisk, compact, rivals, unsuited};

// Rows between two moves of the walls. Lower slabs only pay if the pair fits
// a single table, see LOW.
const HEIGHT: usize = 128;

// Inclusive column bounds for all vertices in one horizontal slab.
// Adjacent slabs overlap. The last bound is duplicated as a sentinel.
#[derive(Clone, Copy, Default)]
struct Walls {
    lo: usize,
    hi: usize,
}

// An optional observation of an absolute price along a pilot.
#[derive(Clone, Copy)]
struct Sample {
    column: usize,
    price: i64,
}

impl Workspace {
    // Extend from the actual corner offers as the strip moves right.
    // The first pass samples prefix prices. Only an unsuccessful
    // repair needs a second pass that saves rows for a traceback.
    fn fill_strip<const SAVE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], rows: &[Walls], samples: &mut [Sample],
    ) -> Result<i64, Decline> {
        let m = t.len();
        self.load(t)?;
        grow(&mut self.edges, TILE + m + PAD)?;
        self.saved.clear();
        // The two-contact test has already enclosed every optimum. Save
        // occasional rows and recover their tiles with the ordinary
        // moving-corridor trace.
        if SAVE { self.rows.begin((q.len(), m)); }
        let symbols = &self.symbols[..m + 2 * PAD];
        let (side, top) = self.edges.split_at_mut(TILE);
        let (mut bottom, mut east) = (Edge::default(), Edge::default());
        let (mut origin, mut cost, mut end) = (0, 0, 0);
        for (k, chunk) in q.chunks(HEIGHT).enumerate() {
            let i = k * HEIGHT + chunk.len();
            let next = rows[k + 1];
            let row = rows[k];
            let (lo, hi) = (row.lo, row.hi);
            debug_assert!(lo < hi && lo <= next.lo && next.lo <= hi && hi <= m);
            // Save the overlap of adjacent slabs after moving the
            // left wall and before growing the top or left edges.
            // Refill operates on TILE-high blocks, even though the
            // forward fill moves its walls more often.
            if SAVE && (k * HEIGHT).is_multiple_of(TILE) {
                self.rows.record(k * HEIGHT / TILE, lo, origin, [bottom, east], &top[lo..end])?;
            }
            let side = &mut side[..chunk.len()];
            let (extra, corner) = model.wall(bottom, side);
            bottom = corner;
            origin += extra;
            cost = origin;
            model.wall(east, &mut top[end..hi]);
            fill::<false>(model, chunk, kernel::columns(symbols, lo, hi - lo), &mut top[lo..], side, &mut []);
            if i == q.len() { cost += rise(&top[lo..hi]); }
            if let Some(sample) = samples.get_mut(k)
                && (lo..=hi).contains(&sample.column)
            {
                sample.price = origin + rise(&top[lo..sample.column]);
            }
            if next.lo > lo {
                origin += rise(&top[lo..next.lo]);
                bottom = top[next.lo - 1];
            }
            end = hi;
            east = side[chunk.len() - 1];
        }
        debug_assert_eq!(end, m);
        if SAVE { self.trace_rows(q.len())?; }
        Ok(cost)
    }
}

// Count the pairs of equal projected eight-letter words, or six on a short
// target. Too many predict an expensive enumeration and loose bounds.
fn pairs(q: &[u8], t: &[u8]) -> Result<u64, Decline> {
    let keys = if t.len() <= 4096 { 1 << 12 } else { 1 << 16 };
    let mut counts = Vec::<u16>::new();
    grow(&mut counts, keys as usize)?;
    let mut word = 0;
    let mut next = |x: u8| {
        word = (word << 2 | letter(x)) & (keys - 1);
        word as usize
    };
    for &x in t {
        let count = &mut counts[next(x)];
        *count = count.saturating_add(1);
    }
    Ok(q.iter().map(|&x| u64::from(counts[next(x)])).sum())
}
