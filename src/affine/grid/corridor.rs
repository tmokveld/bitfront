//! Fill only the diagonals of a small rectangle that an affordable path
//! can visit. The band slides along the antidiagonal, down and right in
//! turn, so each lane stays on one pair of neighboring diagonals.
//!
//! A cell just outside is priced as its neighbor inside plus one new gap
//! byte, u. Using it represents a real detour, so it cannot beat an
//! optimum known to stay inside. A speculative pilot also needs an
//! attaining path inside its band. There the pair costs at most u,
//! so even the offer to continue from outside loses to a fresh opening.

use super::kernel::{BIAS, Front, History, V, W, update};
use super::{Decline, Model, Workspace, grow};

mod returning;

// The widest band to take at once, without a search for walls.
const MAX_BLOCKS: usize = 6;
// Only a band of 160 diagonals stays in registers and beats a strip. One of
// 128 is not worth a search for walls, and can find a guide. One that replaces
// a table can use 384.
const SLIM: usize = 64 / W;
const SNUG: usize = 80 / W;
const WIDE: usize = 192 / W;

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
    pub(super) fn new(left: usize, right: usize) -> Self {
        let right = right | 1;
        let blocks = (left + right + 1).div_ceil(2 * W);
        let blocks = if blocks > 8 { blocks.next_multiple_of(2) } else { blocks };
        // Share the spare lanes between both sides. The right edge is
        // odd by construction, which leaves an even left edge.
        let spare = 2 * W * blocks - 1 - left - right;
        let right = (right + spare / 2) | 1;
        Self { blocks, left: 2 * W * blocks - 1 - right, right }
    }

    pub(super) fn slim(self) -> bool { self.blocks <= SLIM }
    pub(super) fn snug(self) -> bool { self.blocks <= SNUG }
    pub(super) fn fits(self) -> bool { self.blocks <= WIDE }

    pub(super) fn active(self) -> bool { self.blocks != 0 }

    // Query row of lane zero on antidiagonal i + j - 2 = k.
    fn row(self, k: usize) -> isize { 1 - (self.right / 2) as isize + (k / 2) as isize }

    pub(super) fn residue(self, history: &[History], i: usize, j: usize) -> i8 {
        let k = i + j - 2;
        let lane = (i as isize - self.row(k)) as usize;
        history[k * self.blocks + lane / W][lane % W]
    }

    pub(super) fn worthwhile(self, n: usize, m: usize) -> bool {
        self.blocks <= MAX_BLOCKS && self.pays(n, m)
    }

    pub(super) fn work(self, n: usize, m: usize) -> usize { (n + m) * self.blocks }

    pub(super) fn pays(self, n: usize, m: usize) -> bool {
        self.fits() && 4 * self.work(n, m) <= 3 * super::kernel::vectors(n, m)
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
        let Some(band) = self.narrow::<TRACE>(model, q, t)? else { return Ok(None) };
        self.slide::<TRACE>(model, q, t, band).map(Some)
    }

    pub(super) fn slide<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], band: Band,
    ) -> Result<i64, Decline> {
        self.fill_band::<TRACE, false>(model, q, t, band)
    }

    fn fill_band<const TRACE: bool, const BORDERS: bool>(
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
        if BORDERS {
            debug_assert!(!TRACE);
            grow(history, (2 * (n + m - 1)).div_ceil(W))?;
            macro_rules! borders {
                ($($b:literal)*) => {
                    match band.blocks {
                        $($b => if model.dual() {
                            run::<true, false, true, $b>(model, band, rows, columns, history, [n, m, pad])
                        } else {
                            run::<false, false, true, $b>(model, band, rows, columns, history, [n, m, pad])
                        },)*
                        _ => unreachable!(),
                    }
                };
            }
            return Ok(if W == 16 { borders!(3 4 5 6) } else { borders!(2 3) });
        }
        macro_rules! run {
            ($($b:literal)*) => {
                match (band.blocks, model.dual()) {
                    $(($b, true) => run::<true, TRACE, false, $b>(model, band, rows, columns, history, [n, m, pad]),
                      ($b, false) => run::<false, TRACE, false, $b>(model, band, rows, columns, history, [n, m, pad]),)*
                    _ => unreachable!(),
                }
            };
        }
        Ok(run!(1 2 3 4 5 6 7 8 10 12))
    }
}

// Each clock depends on the last, so keep the whole band in registers.
#[inline(never)]
fn run<const DUAL: bool, const TRACE: bool, const BORDERS: bool, const B: usize>(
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
    let inner = if BORDERS { band.inner_lanes(n, m) } else { [0; 2] };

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
            // The diagonal predecessor at k is in the band. The axis
            // cell at k + 1 may be just outside. Its cheaper extension
            // could feed a gap all the way across a speculative band.
            let above = if k == band.right { wall } else { step };
            let before = if k == band.left { wall } else { step };
            let start = V::splat(model.gap(k) as i8);
            let mark = |x: isize| V::splat(if (0..lanes as isize).contains(&x) { x as i8 } else { -1 });
            let (top, side) = (mark(top), mark(side));
            for b in 0..B {
                let (a, c) = (ids[b].simd_eq(top), ids[b].simd_eq(side));
                north[b] = above.zip(north[b], |x, y| a.select(x, y));
                west[b] = before.zip(west[b], |x, y| c.select(x, y));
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
            if TRACE || BORDERS { price[k & 1][b] += step; }
            if b == lane / W && k >= first && (k - first) % 2 == 0 {
                cost += i64::from(step.as_array()[lane % W]);
            }
        }
        if TRACE {
            for (slot, v) in history[k * B..][..B].iter_mut().zip(&price[k & 1]) { *slot = v.to_array(); }
        }
        if BORDERS {
            // Left and right exits have opposite parity. Save only
            // the prices on the two relevant diagonals at each clock.
            let row = &price[k & 1];
            let lane = inner[k & 1];
            let outer = if k & 1 == 0 { row[B - 1].as_array()[W - 1] } else { row[0].as_array()[0] };
            let pair = &mut history.as_flattened_mut()[2 * k..][..2];
            pair[0] = outer;
            pair[1] = row[lane / W].as_array()[lane % W];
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
