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

// The centers and widths are fixed once an event claims a slot.
// Initializing a second interval cannot remap any previous key.
enum Second { Disabled, Unused, At(i32) }

struct Band {
    first: Option<i32>,
    second: Second,
    base: u32,
    width: u32,
}

impl Band {
    // |k| <= 65534 and |start| <= 131068, including half the width.
    // A negative difference cast to u32 fails the width test.
    fn address(&self, k: i32) -> Option<usize> {
        let offset = (k - self.first?) as u32;
        if offset < self.width {
            return Some((self.base + offset) as usize);
        }
        let Second::At(start) = self.second else { return None; };
        let offset = (k - start) as u32;
        (offset < self.width).then(|| (self.base + self.width + offset) as usize)
    }

    fn claim(&mut self, k: i32) -> Result<usize, Stop> {
        let start = k - (self.width / 2) as i32;
        self.first.get_or_insert(start);
        if let Some(slot) = self.address(k) { return Ok(slot); }
        if matches!(self.second, Second::Unused) {
            self.second = Second::At(start);
            return self.address(k).ok_or(Stop::Width);
        }
        Err(Stop::Width)
    }
}

pub(super) struct Reach<'a, const F: usize> {
    layout: &'a Layout<'a>,
    // A write outside a segment's storage refuses the entire attempt.
    bands: Vec<Band>,
    // Score uses height + 1. Trace uses a one-based link into advances.
    heads: Vec<[u32; F]>,
    advances: Vec<Advance>,
    cap: usize,
    free: bool,
}

impl<'a, const F: usize> Reach<'a, F> {
    pub fn new(layout: &'a Layout<'a>, l: Limits, m: usize, free: bool) -> Result<Self, Stop> {
        let count = layout.segments.len();
        // P = i + T - j never exceeds S + B, with S the longest
        // spelling and T this segment's total. A checked destination
        // has P >= m - B. Include the anchored source even if S < m.
        // With only jumps checked a further B deletions can follow.
        let total = usize::from(layout.segments[0].longest);
        let budget = usize::from(l.price);
        let below = if l.interior::<F>() { budget } else { 2 * budget };
        let span = total.saturating_sub(m) + below + budget + 1;
        let pitch = (l.slots / count).min(span);
        if pitch == 0 { return Err(Stop::Width); }
        let mut bands = super::reserved(count)?;
        let mut base = 0;
        for part in &layout.segments {
            let all = m + usize::from(part.len) + 1;
            let width = all.min(pitch);
            let low = -i32::from(part.len);
            let first = if width == all {
                Some(low)
            } else if pitch == span {
                let start = m.min(total) as i32 - i32::from(part.longest) - below as i32;
                Some(start.clamp(low, m as i32 + 1 - width as i32))
            } else {
                None
            };
            // Many free starts can be far from another cluster of
            // arrivals via a join. If neither range fits, allow two
            // fixed intervals in the original space, rounded down.
            let split = free && first.is_none() && width >= 2;
            let second = if split { Second::Unused } else { Second::Disabled };
            let size = if split { width / 2 } else { width };
            // base ≤ 2^20, width ≤ 1 + 2 * 65534.
            bands.push(Band { first, second, base: base as u32, width: size as u32 });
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
        self.bands[s as usize].claim(i32::from(i) - i32::from(j))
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
        let Some(slot) = band.address(i as i32 - i32::from(j)) else { return Cell::DEAD; };
        let heads = r.heads[slot];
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
