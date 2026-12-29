//! Each tip covers earlier *legal* offsets on its own segment, diagonal
//! and field. Recovery needs the first price to reach each offset. A
//! parent chosen during greedy extension would lose canonical ties.

use super::{H, Layout, Limits, Stop, del, filled, ins};
use crate::graph::scalar::{Cell, INF, Row};

#[derive(Clone, Copy)]
struct Advance {
    prior: u32,
    height: u16,
    price: u16,
    depth: u8,
}

struct Band {
    first: i32,
    base: usize,
    width: usize,
}

pub(super) struct Reach<'a, const F: usize> {
    layout: &'a Layout<'a>,
    // Centre a speculative interval at the first arrival in each segment.
    // A write outside the interval refuses the whole attempt.
    bands: Vec<Band>,
    // Score uses height + 1. Trace uses a one-based link into advances.
    heads: Vec<[u32; F]>,
    advances: Vec<Advance>,
    cap: usize,
    free: bool,
}

impl<'a, const F: usize> Reach<'a, F> {
    pub fn new(layout: &'a Layout<'a>, l: Limits, extend: u16, m: usize, free: bool) -> Result<Self, Stop> {
        let count = layout.segments.len();
        let radius = 2 * usize::from(l.price / extend);
        let pitch = if free {
            // Infix starts span the whole chain. Require all diagonals
            // up front, including the isolated source.
            usize::MAX
        } else {
            (l.slots / count).min((2 * radius + 1).max(5))
        };
        if pitch == 0 { return Err(Stop::Width); }
        let mut bands = super::reserved(count)?;
        let mut base = 0;
        for part in &layout.segments {
            let all = m + usize::from(part.len) + 1;
            let width = all.min(pitch);
            let first = if width == all { -i32::from(part.len) } else { i32::MIN };
            bands.push(Band { first, base, width });
            // Each addition is at most m + u16::MAX + 1 and the
            // preceding total never exceeds the checked slot cap.
            base += width;
            if base > l.slots { return Err(Stop::Width); }
        }
        Ok(Self {
            layout, bands, heads: filled(base, [0; F])?,
            advances: Vec::new(), cap: l.records, free,
        })
    }

    pub fn slot(&mut self, s: u16, i: u16, j: u16) -> Result<usize, Stop> {
        let k = i32::from(i) - i32::from(j);
        let band = &mut self.bands[s as usize];
        if band.first == i32::MIN { band.first = k - (band.width / 2) as i32; }
        let offset = (k - band.first) as usize;
        if offset >= band.width { return Err(Stop::Width); }
        Ok(band.base + offset)
    }

    pub fn covered<const TRACE: bool>(&self, slot: usize, field: u16, j: u16) -> bool {
        let head = self.heads[slot][field as usize];
        if TRACE {
            head != 0 && self.advances[head as usize - 1].height >= j
        } else {
            head > u32::from(j)
        }
    }

    pub fn record<const TRACE: bool>(
        &mut self, slot: usize, field: u16, height: u16, price: u16,
    ) -> Result<(), Stop> {
        let head = &mut self.heads[slot][field as usize];
        if !TRACE {
            *head = u32::from(height) + 1;
            return Ok(());
        }
        let len = self.advances.len();
        if len >= self.cap { return Err(Stop::History); }
        // Bound the cost of every reverse lookup, including losing fields.
        let depth = if *head == 0 { 1 } else {
            let old = self.advances[*head as usize - 1];
            if old.depth == 64 { return Err(Stop::History); }
            old.depth + 1
        };
        if len == self.advances.capacity() {
            self.advances.try_reserve_exact(len.max(32).min(self.cap - len))?;
        }
        self.advances.push(Advance { prior: *head, height, price, depth });
        *head = (len + 1) as u32;
        Ok(())
    }

    fn price(&self, mut head: u32, j: u16) -> u128 {
        let mut price = INF;
        while head != 0 {
            let step = self.advances[head as usize - 1];
            if step.height < j { break; }
            price = u128::from(step.price);
            head = step.prior;
        }
        price
    }

    pub fn row(&self, i: usize) -> Layer<'_, F> { Layer(Some((self, i))) }
}

#[derive(Default, Clone, Copy)]
pub(super) struct Layer<'a, const F: usize>(Option<(&'a Reach<'a, F>, usize)>);

impl<const N: usize, const F: usize> Row<N> for Layer<'_, F> {
    fn at(self, v: usize) -> Cell<N> {
        let Some((r, i)) = self.0 else { return Cell::DEAD; };
        let (s, j) = r.layout.position(v);
        let band = &r.bands[s as usize];
        if band.first == i32::MIN { return Cell::DEAD; }
        let offset = (i as i32 - i32::from(j) - band.first) as usize;
        if offset >= band.width { return Cell::DEAD; }
        let heads = r.heads[band.base + offset];
        Cell {
            best: r.price(heads[H as usize], j),
            insert: std::array::from_fn(|f| {
                if i == 0 { INF } else { r.price(heads[ins(f) as usize], j) }
            }),
            delete: std::array::from_fn(|f| {
                if v == 0 || (r.free && i == 0) { INF } else { r.price(heads[del(f) as usize], j) }
            }),
        }
    }
}
