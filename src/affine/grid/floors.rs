//! Lower bounds on what a global script still has to pay. Every 512 bytes of
//! the query get a floor. Near a guide it is the scheme's own price. Further
//! away only inserted and deleted bytes count.

use super::anchors::letter;
use super::{Decline, Edge, Model, PAD, TILE, fill};

// Letters of the query under one floor, and columns per cell of its table.
pub(super) const PIECE: usize = 2 * TILE;
const WORD: usize = 64;

// The bound below each row of tiles, as one value or by cells of `group`
// columns along that row.
#[derive(Default)]
pub(super) struct Rest {
    flat: Vec<i64>,
    table: Vec<i32>,
    stride: usize,
    group: usize,
    left: usize,
    // The missing words below a slab or beside a column, on top of the drift.
    down: Vec<i64>,
    across: Vec<i64>,
}

impl Rest {
    pub(super) fn at(&self, k: usize, j: usize) -> i64 {
        if self.stride == 0 { return self.flat.get(k).copied().unwrap_or(0); }
        // Cell b of row i holds columns i - left + b * group + (0, group].
        (j + self.left - 1).checked_sub(k * TILE)
            .and_then(|a| self.table[k * self.stride..].get(..self.stride)?.get(a / self.group))
            .map_or(0, |&v| i64::from(v))
    }

    pub(super) fn missing(
        model: Model, q: &[u8], t: &[u8], height: usize, reach: (usize, usize),
    ) -> Result<Self, Decline> {
        // Short pairs would not earn back the index.
        if q.len().min(t.len()) < 2048 || model.disruption() == 0 { return Ok(Self::default()); }
        let (down, across) = super::missing::suffixes(model, q, t, height, reach)?;
        Ok(Self { down, across, ..Self::default() })
    }

    pub(super) fn down(&self, k: usize) -> i64 { self.down.get(k).copied().unwrap_or(0) }

    pub(super) fn across(&self, j: usize) -> i64 { self.across.get(j.div_ceil(TILE)).copied().unwrap_or(0) }

    // One floor per piece, then the cheapest way between places if the floors
    // alone would leave a wide corridor. `at` holds the guide's column at
    // every 256th row.
    pub(super) fn new(
        model: Model, q: &[u8], t: &[u8], at: &[usize], band: (usize, usize), upper: i64, places: Option<bool>,
    ) -> Result<Self, Decline> {
        let (n, m) = (q.len(), t.len());
        let e = model.extend() as i64;
        // A piece lies in the window, wholly to one side of the guide, or it
        // spans over `pad` extra columns. So no floor may exceed e * pad.
        let mean = upper / n.div_ceil(PIECE) as i64;
        let pad = [64, 128, 256].into_iter().find(|&p| e * p as i64 >= 3 * mean).unwrap_or(PIECE);
        let span = |k: usize| (at[2 * k], at[(2 * k + 2).min(at.len() - 1)]);
        let mut scratch = Near::default();
        let near: Vec<i64> = q.chunks(PIECE).enumerate().map(|(k, x)| {
            let ((a, b), w) = (span(k), PIECE + pad);
            scratch.price(model, x, &t[a.saturating_sub(w)..(b + w).min(m)]).min(e * pad as i64)
        }).collect();
        drop(scratch);

        // Sum over all whole pieces below each row of tiles.
        let mut flat = vec![0; n.div_ceil(TILE) + 1];
        for (k, x) in q.chunks(PIECE).enumerate().rev() {
            let ((a, b), row) = (span(k), k * PIECE);
            let before = &t[row.saturating_sub(band.0).min(a)..a];
            let after = &t[b..(row + x.len() + band.1).clamp(b, m)];
            let price = [before, after].into_iter().fold(near[k], |v, side| far(x, side, v, e));
            let below = flat.get(2 * k + 2).copied().unwrap_or(0);
            flat[2 * k] = below + price;
            if 2 * k + 2 < flat.len() { flat[2 * k + 1] = below; }
        }
        // The scan by places costs as much as a sweep of some 4% of the band.
        let slack = (upper - flat[0].max(e * n.abs_diff(m) as i64)) / e;
        let wide = slack > 4096 && slack > (band.0 + band.1) as i64 / 8;
        if places.unwrap_or(wide) {
            return Self::by_place(q, t, at, &near, pad, e, band);
        }
        Ok(Self { flat, ..Self::default() })
    }

    // The cheapest way through a coarse grid of pieces by cells of 64 columns.
    // To pass a piece costs its price at the cell where it ends, or e times
    // its net shift. Both can count the same bytes, so take the larger.
    fn by_place(
        q: &[u8], t: &[u8], at: &[usize], near: &[i64], pad: usize, e: i64, (left, right): (usize, usize),
    ) -> Result<Self, Decline> {
        const FAR: i32 = i32::MAX / 4;
        // A wall is tested up to a tile above the row of its bound, and no
        // path moves back by more columns than it passes rows.
        const BACK: usize = (PIECE + TILE) / WORD + 1;
        const ALONG: usize = PIECE / WORD + 1;
        let (n, m) = (q.len(), t.len());
        let left = (left + PIECE).next_multiple_of(TILE);
        let count = (left + right + 2 * PIECE).next_multiple_of(TILE) / WORD;
        let slabs = n.div_ceil(TILE);
        // Join cells while the table would outgrow the target. A joined cell
        // keeps its least bound. A much longer query can need one per row.
        let mut group = WORD;
        while group < count * WORD && (slabs + 1) * (count * WORD).div_ceil(group) * size_of::<i32>() > m { group *= 2; }
        let stride = (count * WORD).div_ceil(group);
        let mut table = Vec::new();
        table.try_reserve_exact((slabs + 1) * stride)?;
        table.resize((slabs + 1) * stride, 0);
        let mut put = |k: usize, h: &[i32]| {
            for (v, part) in table[k * stride..].iter_mut().zip(h.chunks(group / WORD)) { *v = *part.iter().min().unwrap(); }
        };

        // Below the last whole piece only the shift counts. The last row stays
        // at zero, since the pair can end above the row of its cells.
        let last = n / PIECE;
        let mut next: Vec<i32> = (0..count).map(|b| {
            let first = (n + b * WORD + 1) as i64 - left as i64;
            (e * (first - m as i64).max(m as i64 - first - WORD as i64 + 1).max(0)) as i32
        }).collect();
        for k in 2 * last..slabs { put(k, &next); }

        let e = e as i32;
        let step = WORD as i32 * e;
        let mut jump = vec![0; count + ALONG + 2];
        let mut here = vec![0; count];
        let mut pass = |price: &[i32], next: &[i32], here: &mut [i32]| {
            // Any end further right than ALONG cells counts as one shift.
            jump[count..].fill(FAR);
            for b in (0..count).rev() { jump[b] = next[b].min(jump[b + 1] + step); }
            for b in 0..count { here[b] = jump[b + ALONG + 1] + step * ALONG as i32; }
            // Cells d apart can hold columns only 64 (d - 1) + 1 apart.
            let shift = |d: usize| step * d.saturating_sub(1) as i32;
            for d in 0..=ALONG.min(count - 1) {
                for ((h, &c), &v) in here.iter_mut().zip(&price[d..]).zip(&next[d..]) { *h = (*h).min(c.max(shift(d)) + v); }
            }
            for d in 1..=BACK.min(count - 1) {
                for ((h, &c), &v) in here[d..].iter_mut().zip(price).zip(next) { *h = (*h).min(c.max(shift(d)) + v); }
            }
        };
        let none = vec![0; count];
        let mut price = vec![0; count];
        for k in (0..last).rev() {
            // Halfway down a piece only the shift counts.
            pass(&none, &next, &mut here);
            put(2 * k + 1, &here);

            let row = (k + 1) * PIECE;
            price.fill(PIECE as i32 * e);
            let first = row.saturating_sub(left);
            let until = (row + count * WORD - left).min(m);
            let skip = (first + left - row) / WORD;
            if first < until { places(&q[k * PIECE..row], &t[first..until], e, &mut price[skip..]); }
            // The near price holds for an end at or past the guide, inside
            // the window. Raise the cells that hold no other end.
            let from = (at[2 * k] + left).saturating_sub(row).div_ceil(WORD);
            let end = at[2 * k + 2] + PIECE + pad;
            let to = (end.min(m) + left).saturating_sub(row);
            let to = if end >= m { to.div_ceil(WORD) } else { to / WORD };
            for v in price.iter_mut().take(to).skip(from) { *v = (*v).max(near[k] as i32); }
            for v in &mut price { *v = (*v).min(PIECE as i32 * e); }
            pass(&price, &next, &mut here);
            std::mem::swap(&mut here, &mut next);
            put(2 * k, &next);
        }
        Ok(Self { table, stride, group, left, ..Self::default() })
    }

    #[cfg(test)]
    pub(super) fn joined(&self) -> usize { self.group / WORD }

    // The bound on the whole pair.
    pub(super) fn total(&self) -> i64 { self.at(0, 0) }
}

// Exact price of a piece over any part of a window. It can start in any
// column, also inside a query gap that is already open.
#[derive(Default)]
struct Near { letters: Vec<i8>, top: Vec<Edge>, left: Vec<Edge> }

impl Near {
    fn price(&mut self, model: Model, x: &[u8], window: &[u8]) -> i64 {
        let e = model.first.extend;
        let deleted = i64::from(e) * x.len() as i64;
        if window.is_empty() { return deleted; }
        self.letters.clear();
        self.letters.resize(window.len() + 2 * PAD, 0);
        for (slot, &b) in self.letters[PAD..].iter_mut().zip(window.iter().rev()) { *slot = b as i8; }
        let open = Edge {
            delta: 0,
            first: model.first.extend - model.first.start,
            second: model.second.extend - model.second.start,
        };
        self.top.clear();
        self.top.resize(window.len(), open);
        self.top.resize(window.len() + PAD, Edge::default());
        self.left.clear();
        self.left.resize(x.len(), Edge::boundary(e));
        fill::<false>(model, x, &self.letters, &mut self.top, &mut self.left, &mut []);
        let mut h = deleted;
        self.top[..window.len()].iter().fold(deleted, |best, edge| {
            h += i64::from(edge.delta);
            best.min(h)
        })
    }
}

type Masks = Vec<[u64; 4]>;

// Other letters than A, C, G and T can share a code, which only lowers a
// bound.
fn masks(x: &[u8]) -> Masks {
    debug_assert!(x.len().is_multiple_of(WORD));
    x.chunks(WORD).map(|w| {
        let mut m = [0; 4];
        for (i, &b) in w.iter().enumerate() { m[letter(b) as usize] |= 1 << i; }
        m
    }).collect()
}

// Fewest inserted and deleted bytes that turn the piece into some infix of
// the text, a mismatch counting twice. Bit i of V says that the value grows
// from row i to row i + 1, and the carry that it falls along a row. An infix
// may start anywhere, but every step is up or down by one. So the top row
// alternates between 0 and 1 and a value can be one too high, never more.
// Report the least value of every 64 end columns.
fn scan<const N: usize>(masks: &[[u64; 4]], text: &[u8], mut hit: impl FnMut(usize, i32)) {
    let masks: [[u64; N]; 4] = std::array::from_fn(|c| std::array::from_fn(|w| masks[w][c]));
    let mut v = [u64::MAX; N];
    let mut d = (N * WORD) as i32;
    for (k, part) in text.chunks(WORD).enumerate() {
        let mut falls = 0u64;
        for (i, &b) in part.iter().enumerate() {
            let eq = &masks[letter(b) as usize];
            let mut carry = i & 1 == 1;
            for (v, eq) in v.iter_mut().zip(eq) {
                let (sum, over) = v.carrying_add(*v & eq, carry);
                *v = sum | *v & !eq;
                carry = over;
            }
            falls |= u64::from(carry) << i;
        }
        let mut least = i32::MAX;
        if part.len() == WORD {
            for b in falls.to_le_bytes() {
                let (step, low) = STEPS[usize::from(b)];
                least = least.min(d + i32::from(low));
                d += i32::from(step);
            }
        } else {
            for i in 0..part.len() {
                d += 1 - 2 * (falls >> i & 1) as i32;
                least = least.min(d);
            }
        }
        hit(k, least);
    }
}

// Sum and least prefix sum of eight steps, where a set bit goes down.
static STEPS: [(i8, i8); 256] = {
    let mut t = [(0, 0); 256];
    let mut b = 0;
    while b < 256 {
        let (mut d, mut least, mut i) = (0i8, 9i8, 0);
        while i < 8 {
            d += if b >> i & 1 == 1 { -1 } else { 1 };
            if d < least { least = d; }
            i += 1;
        }
        t[b] = (d, least);
        b += 1;
    }
    t
};

fn run(masks: &[[u64; 4]], text: &[u8], hit: impl FnMut(usize, i32)) {
    match masks.len() {
        1 => scan::<1>(masks, text, hit), 2 => scan::<2>(masks, text, hit),
        3 => scan::<3>(masks, text, hit), 4 => scan::<4>(masks, text, hit),
        5 => scan::<5>(masks, text, hit), 6 => scan::<6>(masks, text, hit),
        7 => scan::<7>(masks, text, hit), 8 => scan::<8>(masks, text, hit),
        _ => unreachable!("a piece has at most eight words"),
    }
}

// The larger part of `price` that also holds over any infix of the text. Try
// the last rows alone and read the whole piece only where they are too cheap.
// `price` is at most that of deleting the piece, so an end before the first
// byte of the text needs no test.
fn far(x: &[u8], text: &[u8], price: i64, e: i64) -> i64 {
    let need = ((price + e - 1) / e) as usize;
    let whole = x.len() / WORD;
    if whole == 0 || need == 0 { return 0; }
    let masks = masks(&x[x.len() - whole * WORD..]);
    // Random text costs about 0.6 per row.
    let words = (2 * need).div_ceil(WORD).min(whole);
    // An infix that starts earlier has more than `need` bytes too many.
    let before = x.len() + need;
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    let mut least = i32::MAX;
    run(&masks[whole - words..], text, |k, d| {
        if d > need as i32 { return; }
        least = least.min(d);
        let end = ((k + 1) * WORD).min(text.len());
        match ranges.last_mut() {
            Some(last) if k * WORD <= last.1 + PIECE => last.1 = end,
            _ => ranges.push(((k * WORD).saturating_sub(before), end)),
        }
    });
    if ranges.is_empty() { return price; }
    if words < whole {
        least = i32::MAX;
        for (a, b) in ranges { run(&masks, &text[a..b], |_, d| least = least.min(d)); }
    }
    price.min(e * i64::from(least - 1).max(0))
}

// The same by the place of the end, for every 64 columns of the text.
fn places(x: &[u8], text: &[u8], e: i32, out: &mut [i32]) {
    run(&masks(x), text, |k, d| out[k] = (d - 1).max(0) * e);
}
