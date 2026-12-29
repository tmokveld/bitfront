//! Each tip covers earlier *legal* offsets on its own segment, diagonal
//! and field. Recovery needs the first price to reach each offset. A
//! parent chosen during greedy extension would lose canonical ties.

use super::{D, H, I, Layout, Limits, Stop, filled};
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

pub(super) struct Reach<'a> {
    layout: &'a Layout<'a>,
    // Centre a speculative interval at the first arrival in each segment.
    // A write outside the interval refuses the whole attempt.
    bands: Vec<Band>,
    // Score uses height + 1. Trace uses a one-based link into advances.
    heads: Vec<[u32; 3]>,
    advances: Vec<Advance>,
    cap: usize,
}

impl<'a> Reach<'a> {
    pub fn new(layout: &'a Layout<'a>, l: Limits, extend: u16, m: usize) -> Result<Self, Stop> {
        let count = layout.segments.len();
        let radius = 2 * usize::from(l.price / extend);
        let pitch = (l.slots / count).min((2 * radius + 1).max(5));
        if pitch == 0 { return Err(Stop::Width); }
        let mut bands = super::reserved(count)?;
        let mut base = 0;
        for part in &layout.segments {
            let all = m + usize::from(part.len) + 1;
            let width = all.min(pitch);
            let first = if width == all { -i32::from(part.len) } else { i32::MIN };
            bands.push(Band { first, base, width });
            base += width; // At most count * pitch, bounded by l.slots.
        }
        Ok(Self {
            layout, bands, heads: filled(base, [0; 3])?,
            advances: Vec::new(), cap: l.records,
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

    pub fn row(&self, i: usize) -> Layer<'_> { Layer(Some((self, i))) }
}

#[derive(Default, Clone, Copy)]
pub(super) struct Layer<'a>(Option<(&'a Reach<'a>, usize)>);

impl Row for Layer<'_> {
    fn at(self, v: usize) -> Cell {
        let Some((r, i)) = self.0 else { return Cell::DEAD; };
        let (s, j) = r.layout.position(v);
        let band = &r.bands[s as usize];
        if band.first == i32::MIN { return Cell::DEAD; }
        let offset = (i as i32 - i32::from(j) - band.first) as usize;
        if offset >= band.width { return Cell::DEAD; }
        let heads = r.heads[band.base + offset];
        Cell {
            best: r.price(heads[H as usize], j),
            insert: [if i == 0 { INF } else { r.price(heads[I as usize], j) }],
            delete: [if v == 0 { INF } else { r.price(heads[D as usize], j) }],
        }
    }
}
