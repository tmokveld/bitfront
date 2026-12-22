//! Fill only the diagonals of a small rectangle that an affordable path
//! can visit. The band slides along the antidiagonal, down and right in
//! turn, so each lane stays on one pair of neighboring diagonals.
//!
//! A cell just outside is priced as its neighbor inside plus one new gap
//! byte, u. Any use of it costs a second gap byte, at least 2u in total.
//! The two opposite gaps inside the band already cost at most that, so a
//! constant wall never beats a path that stays inside.

use super::kernel::{BIAS, Front, History, V, W, update};
use super::{Decline, Model, Workspace, grow};

// Below two blocks each clock waits for the last one. Charge for two.
const FLOOR: usize = 2;
const MAX_BLOCKS: usize = 6;

#[cfg(test)]
thread_local! {
    pub(super) static DISABLED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

// All diagonals i - j in -right ..= left, rounded out to whole vectors.
#[derive(Default, Clone, Copy)]
pub(super) struct Band {
    blocks: usize,
    pub(super) left: usize,
    pub(super) right: usize,
}

impl Band {
    fn new(left: usize, right: usize) -> Self {
        let right = right | 1;
        let blocks = (left + right + 1).div_ceil(2 * W);
        // Share the spare lanes between both sides. The right edge is
        // odd by construction, which leaves an even left edge.
        let spare = 2 * W * blocks - 1 - left - right;
        let right = (right + spare / 2) | 1;
        Self { blocks, left: 2 * W * blocks - 1 - right, right }
    }

    pub(super) fn active(self) -> bool { self.blocks != 0 }

    // Query row of lane zero on antidiagonal i + j - 2 = k.
    fn row(self, k: usize) -> isize { 1 - (self.right / 2) as isize + (k / 2) as isize }

    pub(super) fn residue(self, history: &[History], i: usize, j: usize) -> i8 {
        let k = i + j - 2;
        let lane = (i as isize - self.row(k)) as usize;
        history[k * self.blocks + lane / W][lane % W]
    }

    fn worthwhile(self, n: usize, m: usize) -> bool {
        self.blocks <= MAX_BLOCKS
            && 4 * (n + m) * self.blocks.max(FLOOR) <= 3 * super::kernel::vectors(n, m)
    }
}

#[inline(always)]
fn up(v: V, below: V) -> V {
    let (v, below) = (v.to_array(), below.to_array());
    V::from_array(std::array::from_fn(|i| if i == 0 { below[W - 1] } else { v[i - 1] }))
}

#[inline(always)]
fn down(v: V, above: V) -> V {
    let (v, above) = (v.to_array(), above.to_array());
    V::from_array(std::array::from_fn(|i| if i == W - 1 { above[0] } else { v[i + 1] }))
}

impl Front {
    #[inline(always)]
    fn zip(self, other: Self, f: impl Fn(V, V) -> V) -> Self {
        Self {
            delta: f(self.delta, other.delta),
            first: f(self.first, other.first),
            second: f(self.second, other.second),
        }
    }

    #[inline(always)]
    fn flat(delta: i8) -> Self {
        Self { delta: V::splat(delta), first: V::splat(delta ^ BIAS), second: V::splat(delta ^ BIAS) }
    }
}

impl Workspace {
    // A price must be affordable for a real path, or an inclusive limit
    // whose misses the caller rejects. Every tied optimum then stays
    // inside the band, so the restricted walk recovers the same path.
    // Without a price keep the rectangle. Guessing a band and checking
    // its answer lost up to 36% on noisy pairs.
    pub(super) fn corridor<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], price: usize,
    ) -> Result<Option<i64>, Decline> {
        let (n, m) = (q.len(), t.len());
        #[cfg(test)]
        if DISABLED.get() { return Ok(None); }
        if price <= i64::MAX as usize {
            let (left, right) = model.band(n, m, price as i64);
            let band = Band::new(left, right);
            if band.worthwhile(n, m) { return self.slide::<TRACE>(model, q, t, band).map(Some); }
        }
        Ok(None)
    }

    fn slide<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], band: Band,
    ) -> Result<i64, Decline> {
        self.band = band;
        let (n, m) = (q.len(), t.len());
        // Lanes can run past either end by at most the width of the band.
        let pad = 2 * W * band.blocks + 2;
        grow(&mut self.letters, n + m + 4 * pad)?;
        let (rows, columns) = self.letters.split_at_mut(n + 2 * pad);
        for (slot, &b) in rows[pad..].iter_mut().zip(q) { *slot = b as i8; }
        for (slot, &b) in columns[pad..].iter_mut().zip(t.iter().rev()) { *slot = b as i8; }
        if TRACE { grow(&mut self.history, (n + m - 1) * band.blocks)?; }
        let columns = &columns[..m + 2 * pad];
        let history = &mut self.history;
        macro_rules! run {
            ($($b:literal)*) => {
                match (band.blocks, model.dual()) {
                    $(($b, true) => run::<true, TRACE, $b>(model, band, rows, columns, history, [n, m, pad]),
                      ($b, false) => run::<false, TRACE, $b>(model, band, rows, columns, history, [n, m, pad]),)*
                    _ => unreachable!(),
                }
            };
        }
        Ok(run!(1 2 3 4 5 6))
    }
}

// Each clock depends on the last, so keep the whole band in registers.
#[inline(never)]
fn run<const DUAL: bool, const TRACE: bool, const B: usize>(
    model: Model, band: Band, rows: &[i8], columns: &[i8], history: &mut [History], [n, m, pad]: [usize; 3],
) -> i64 {
    let lanes = B * W;
    // Hide the constant. With a known splat LLVM turns each shift of the
    // outermost block into fifteen byte inserts instead of one extract.
    let wall = std::hint::black_box(Front::flat(model.gap(1) as i8));
    let ids: [V; B] = std::array::from_fn(|b| V::from_array(std::array::from_fn(|i| (b * W + i) as i8)));
    let mut west = [wall; B];
    let mut north = [wall; B];
    let mut price = [[V::ZERO; B]; 2];

    // The last cell's diagonal stays in one lane. Sum its steps there.
    let last = n + m - 2;
    let lane = (n as isize - band.row(last)) as usize;
    let mut cost = model.gap(n.abs_diff(m));
    let first = n.abs_diff(m);
    let mut edge = true;

    for k in 0..=last {
        let row = band.row(k);
        if edge {
            // Inject the paid axes where the first row and column enter.
            let top = 1 - row;
            let side = k as isize + 1 - row;
            edge = top >= 0 || side < lanes as isize;
            let step = Front::flat((model.gap(k + 1) - model.gap(k)) as i8);
            let start = V::splat(model.gap(k) as i8);
            let mark = |x: isize| V::splat(if (0..lanes as isize).contains(&x) { x as i8 } else { -1 });
            let (top, side) = (mark(top), mark(side));
            for b in 0..B {
                let (a, c) = (ids[b].simd_eq(top), ids[b].simd_eq(side));
                north[b] = step.zip(north[b], |x, y| a.select(x, y));
                west[b] = step.zip(west[b], |x, y| c.select(x, y));
                price[k & 1][b] = (a | c).select(start, price[k & 1][b]);
            }
        }
        // Lane r pairs query byte row + r - 1 and target byte k + 1 - row - r.
        let i = (row - 1 + pad as isize) as usize;
        let j = ((m + pad) as isize - (k as isize + 2 - row)) as usize;
        let (x, y) = (&rows[i..i + lanes], &columns[j..j + lanes]);
        let mut east = [wall; B];
        let mut south = [wall; B];
        for b in 0..B {
            let a = V::from_array(x[b * W..][..W].try_into().unwrap());
            (east[b], south[b]) = update::<DUAL>(model, a, &y[b * W..][..W], west[b], north[b]);
            let step = south[b].delta + west[b].delta;
            if TRACE { price[k & 1][b] += step; }
            if b == lane / W && k >= first && (k - first) % 2 == 0 {
                cost += i64::from(step.as_array()[lane % W]);
            }
        }
        if TRACE {
            for (slot, v) in history[k * B..][..B].iter_mut().zip(&price[k & 1]) { *slot = v.to_array(); }
        }
        if k % 2 == 0 {
            for b in 0..B { north[b] = south[b].zip(if b == 0 { wall } else { south[b - 1] }, up); }
            west = east;
        } else {
            for b in 0..B { west[b] = east[b].zip(if b == B - 1 { wall } else { east[b + 1] }, down); }
            north = south;
        }
    }
    cost
}
