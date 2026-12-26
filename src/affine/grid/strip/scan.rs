//! Between consecutive shared paired edges (or the corners), an
//! optimal path cannot use a prescribed pair. Bound the credit such
//! an excursion can collect by a difference of prefix maxima. Two
//! monotone scans then enclose all its intermediate vertices.

use super::super::{Node, Region, corridor::Band};
use super::{
    Decline, HEIGHT, Model, Walls, Workspace, grow,
    witness::{Rate, Rolling},
};
use crate::{
    Op,
    affine::{Error, Summary},
    wavefront::matching_ends,
};

mod carry;
mod price;
mod repair;

#[derive(Clone, Copy)]
struct Balance {
    scale: i32,
    cap: i32,
}

impl Balance {
    // Reserve b per gap byte for displacement. Every run then pays
    // at least g(1)-b more. A reward x <= X per match lets us reuse
    // the short-cap masks whenever that premium is at least 3x/2.
    fn units(model: Model) -> (i32, i32) {
        let b = (model.extend() as i32).min(2);
        let x = (model.mismatch() as i32).min(2 * (model.gap(1) as i32 - b) / 3);
        (b, x)
    }

    fn diagonal(model: Model, k: usize) -> Self {
        let scale = k as i32;
        let (b, x) = Self::units(model);
        let rewards = if short(model) { scale * 3 / 2 } else { scale * 7 / 4 };
        debug_assert!(rewards * x <= scale * (model.gap(1) as i32 - b));
        Self { scale, cap: rewards * x }
    }
}

// Columns per block of marks, one bit each.
const BIN: usize = 128;
// A shorter side leaves a strip too little to save, unless `brief` holds.
const MIN: usize = 1024;
// Certified cuts on a shorter pair cost little to try first.
const RIVAL: usize = 12_288;
// Below this a guide may cost more, since a denser second scan is cheap.
const SHORT: usize = 1 << 16;
// At roughly four positions per projected eight-letter key with uniform
// frequencies, allow more hits before abandoning this longer search.
const LONG: usize = 4 * (1 << 16);
// Equal words per query letter. A strip with more rarely pays.
const CROWD: u64 = 48;
// The same for a pair that one table settles.
const FEW: u64 = 8;
// A pair that fits one table leaves less time for a search.
const LEAST: usize = 512;
// From here a search for walls costs less than the table it narrows. A
// wavefront still settles a cheap pair below LEAST.
const NARROW: usize = 384;
// The longest pair whose guide can come from one thin band.
const THIN: usize = 4096;
// Vector steps that take as long as the start of one table.
const TABLE: usize = 64;
// Rows between the walls that a band has to round out.
const LOW: usize = 16;
const NONE: i32 = i32::MIN / 2;

#[derive(Clone, Copy, Default)]
struct Step {
    di: u8,
    dj: u8,
    price: u8,
}

// Reuse an attaining guide only after pricing the entire certified
// strip. As with checkpoint history, its owner is this grid search.
#[derive(Default)]
pub(in crate::affine::grid) struct Script(Vec<Step>);

impl Script {
    pub fn known(&self) -> bool { !self.0.is_empty() }

    pub fn trace(
        &self, n: usize, m: usize, (prefix, suffix): (usize, usize), score: usize,
        mut emit: impl FnMut(Op, usize) -> Result<(), Error>,
    ) -> Result<Summary, Error> {
        let mut matches = prefix + suffix;
        emit(Op::Match, suffix)?;
        for step in self.0.iter().rev() {
            let op = match (step.di, step.dj, step.price) {
                (0, 1, _) => Op::Delete,
                (1, 0, _) => Op::Insert,
                (1, 1, 0) => { matches += 1; Op::Match }
                (1, 1, _) => Op::Mismatch,
                _ => unreachable!(),
            };
            emit(op, 1)?;
        }
        emit(Op::Match, prefix)?;
        Ok(Summary { query: 0..n, target: 0..m, score, matches })
    }
}

// Both ends of every prescribed pair, and the price paid to get there.
// Between these literal stretches a cost search needs no operations.
struct Flank {
    i: u32,
    j: u32,
    price: i32,
    len: u32,
}

#[derive(Default)]
struct Guide {
    flanks: Vec<Flank>,
    steps: Vec<Step>,
    // One position per row to exclude from the overflow events. In a
    // traced guide these are exactly the paired positions. A cost guide
    // can also exclude a few positions just beyond a literal stretch.
    paired: Vec<u32>,
    price: usize,
    i: usize,
    j: usize,
}

impl Guide {
    fn prescribe(&mut self, len: usize) {
        for d in 0..len {
            self.paired[self.i + d] = (self.j + d) as u32;
        }
    }

    // At the end of a literal stretch an excursion starts from zero
    // or has just paid for a gap. It cannot have used the last marked
    // edge. In either case its balance falls short of the cap by at
    // least four (short cap) or five match rewards. Follow this lower
    // bound on the deficit along the diagonal until it runs out.
    fn exclude_after_flanks(&mut self, model: Model, q: &[u8], t: &[u8]) {
        let initial = if short(model) { 4 } else { 5 };
        for pair in self.flanks.windows(2) {
            let f = &pair[0];
            let (i, j) = ((f.i + f.len) as usize, (f.j + f.len) as usize);
            let mut due = initial;
            for (d, (&a, &b)) in q[i..pair[1].i as usize].iter().zip(&t[j..]).enumerate() {
                self.paired[i + d] = (j + d) as u32;
                // An agreement earns one. A mismatch spends at least
                // two. Allow a fresh gap to arrive at every vertex.
                due = if a == b { due - 1 } else { initial.min(due + 2) };
                if due == 0 { break; }
            }
        }
    }

    fn pay(&mut self, n: usize, m: usize, amount: usize) {
        self.i += n;
        self.j += m;
        self.price += amount;
    }

    fn flank<const TRACE: bool>(&mut self, model: Model, len: usize) -> Result<(), Decline> {
        if TRACE {
            self.extend(model, Op::Match, len);
        } else if len != 0 || self.flanks.is_empty() || self.i == self.paired.len() {
            let (i, j) = (self.i as u32, self.j as u32);
            if let Some(f) = self.flanks.last_mut() && f.i + f.len == i && f.j + f.len == j {
                f.len += len as u32;
            } else {
                self.flanks.try_reserve(1)?;
                self.flanks.push(Flank { i, j, len: len as u32, price: self.price as i32 });
            }
            self.prescribe(len);
            self.pay(len, len, 0);
        }
        Ok(())
    }

    fn bridge<const TRACE: bool>(&mut self, model: Model, n: usize, m: usize) {
        if TRACE {
            self.extend(model, Op::Insert, n);
            self.extend(model, Op::Delete, m);
        } else {
            self.pay(n, m, (model.gap(n) + model.gap(m)) as usize);
        }
    }

    fn extend(&mut self, model: Model, op: Op, len: usize) {
        if len == 0 {
            return;
        }
        #[cfg(test)]
        crate::affine::tests::path_work();
        let di = u8::from(op != Op::Delete);
        let dj = u8::from(op != Op::Insert);
        if di + dj == 2 {
            let price = if op == Op::Match { 0 } else { model.mismatch() as u8 };
            self.prescribe(len);
            self.steps.resize(self.steps.len() + len, Step { di, dj, price });
            self.price += len * price as usize;
        } else {
            let line = if model.first.price(len) <= model.second.price(len) { model.first } else { model.second };
            self.steps.push(Step { di, dj, price: line.start as u8 });
            self.steps.resize(self.steps.len() + len - 1, Step { di, dj, price: line.extend as u8 });
            self.price += line.price(len) as usize;
        }
        self.i += di as usize * len;
        self.j += dj as usize * len;
    }

    // Expose both ends of every paired step, including substitutions.
    // Positions inside gaps can only raise the maxima. Keeping them
    // also encloses the entire guide in the next pass, since each
    // position can serve as both ends of a zero-length interval.
    fn contacts(&self) -> impl Iterator<Item = (usize, usize, i32)> {
        let (mut i, mut j, mut price) = (0, 0, 0);
        let last = self.flanks.is_empty().then_some(Step::default());
        let steps = self.steps.iter().copied().chain(last).map(move |s| {
            let point = (i, j, price);
            i += s.di as usize;
            j += s.dj as usize;
            price += i32::from(s.price);
            point
        });
        steps.chain(self.flanks.iter().flat_map(|f| {
            (0..=f.len).map(move |d| ((f.i + d) as usize, (f.j + d) as usize, f.price))
        }))
    }

    // Use the anchors only for feasible replacements. Trim exact
    // flanks of each interval and use small independent pilot tables.
    fn make<const TRACE: bool>(model: Model, q: &[u8], t: &[u8]) -> Result<Option<Self>, Decline> {
        let chain = super::anchors::Chain::new(model, q, t, 1)?;
        let anchors = chain.anchors();
        if anchors.len() * 1024 < q.len() {
            return Ok(None);
        }
        // Two gap pieces leave a small noisy table little to save.
        if q.len() < 800 && model.dual() && anchors.len() * 20 < q.len() { return Ok(None); }
        // A failed pilot dominates short searches when the anchors
        // are sparse. Estimate its work before paying for any tables.
        if q.len() < LONG && anchors.len() * 64 < q.len() {
            let mut cells = 0u64;
            let (mut i, mut j) = (0, 0);
            for (x, y) in anchors.clone().chain([(q.len(), t.len())]) {
                let (l, r) = matching_ends(&q[i..x], &t[j..y]);
                cells += (x - i - l - r) as u64 * (y - j - l - r) as u64;
                if cells > (512 * q.len()) as u64 { return Ok(None); }
                (i, j) = (x, y);
            }
        }
        let mut pilot = Workspace::default();
        let mut words = price::Words::default();
        let mut reverse = Vec::<Op>::new();
        let mut g = Self::default();
        if TRACE {
            g.steps.try_reserve_exact(q.len() + t.len())?;
        } else {
            g.flanks.try_reserve_exact(anchors.len() + 2)?;
        }
        grow(&mut g.paired, q.len())?;
        g.paired.fill(u32::MAX);
        // One band around all anchors can cost less than many small tables. A
        // walk back leaves it only if a gap beats a mismatch at its wall.
        if TRACE && q.len() <= THIN {
            let (left, right) = anchors.clone().fold((q.len().saturating_sub(t.len()), t.len().saturating_sub(q.len())),
                |(l, r), (i, j)| (l.max(i.saturating_sub(j)), r.max(j.saturating_sub(i))));
            let band = Band::new(left + 16, right + 16);
            if band.slim() && band.work(q.len(), t.len()) < tables(q, t, anchors.clone()) {
                debug_assert!(model.mismatch() <= model.gap(1) as usize);
                let price = pilot.slide::<true>(model, q, t, band)? as usize;
                g.append(&mut pilot, model, q, t, price, &mut reverse)?;
                return Ok(Some(g));
            }
        }
        let mut work = 0u64;
        let mut bridged = 0;
        for (i, j) in anchors.chain([(q.len(), t.len())]) {
            let (a, b) = (&q[g.i..i], &t[g.j..j]);
            let (before, after) = matching_ends(a, b);
            g.flank::<TRACE>(model, before)?;
            let q = &a[before..a.len() - after];
            let t = &b[before..b.len() - after];
            if q.is_empty() || t.is_empty() {
                g.bridge::<TRACE>(model, q.len(), t.len());
            } else if q.len() == t.len() && diagonal(model, q, t) {
                if TRACE {
                    for (&x, &y) in q.iter().zip(t) {
                        g.extend(model, if x == y { Op::Match } else { Op::Mismatch }, 1);
                    }
                } else {
                    let changes = q.iter().zip(t).filter(|(x, y)| x != y).count();
                    g.pay(q.len(), t.len(), changes * model.mismatch());
                }
            } else if q.len().min(t.len()) > 4096
                || work + q.len() as u64 * t.len() as u64 > g.paired.len() as u64 * 512
            {
                // Unsupported rectangles need only a feasible script.
                // Too many bridges usually defeat the displacement test.
                bridged += q.len() + t.len();
                if bridged > g.paired.len() / 4 { return Ok(None); }
                g.bridge::<TRACE>(model, q.len(), t.len());
            } else {
                // Below the probe threshold, including on a cropped gap.
                work += q.len() as u64 * t.len() as u64;
                if TRACE {
                    let price = pilot.compute::<true>(model, q, t, usize::MAX, usize::MAX)?.unwrap();
                    g.append(&mut pilot, model, q, t, price, &mut reverse)?;
                } else {
                    words.price(&mut g, &mut pilot, model, q, t)?;
                }
            }
            g.flank::<TRACE>(model, after)?;
            debug_assert_eq!((g.i, g.j), (i, j));
        }
        if !TRACE { g.exclude_after_flanks(model, q, t); }
        Ok(Some(g))
    }
}

// Vector steps to fill a table between each two anchors. Starting one costs
// about as much as TABLE steps.
fn tables(q: &[u8], t: &[u8], anchors: impl Iterator<Item = (usize, usize)>) -> usize {
    let (mut i, mut j, mut work) = (0, 0, 0);
    for (x, y) in anchors.chain([(q.len(), t.len())]) {
        let (l, r) = matching_ends(&q[i..x], &t[j..y]);
        let (n, m) = (x - i - l - r, y - j - l - r);
        if n.min(m) > 1 { work += TABLE + super::super::kernel::vectors(n, m); }
        (i, j) = (x, y);
    }
    work
}

// Any other path between these corners pays for two opposite gaps.
fn diagonal(model: Model, q: &[u8], t: &[u8]) -> bool {
    let most = 2 * model.gap(1) as usize / model.mismatch();
    q.len() <= most || q.iter().zip(t).filter(|(x, y)| x != y).nth(most).is_none()
}

fn max_both(values: &mut [[i32; 2]]) {
    let mut prev = NONE;
    for v in &mut *values {
        prev = prev.max(v[0]);
        v[0] = prev;
    }
    let mut prev = NONE;
    for v in values.iter_mut().rev() {
        prev = prev.max(v[1]);
        v[1] = prev;
    }
}

// The excluded position cannot supply an overflow on the excursion.
#[inline]
fn witness(marks: &mut [u128], paired: u32, position: u32) {
    if position != paired {
        let j = position as usize;
        marks[j / BIN] |= 1u128 << (j % BIN);
    }
}

fn envelope<const ROWS: usize>(g: &Guide, model: Model, q: &[u8], t: &[u8], rate: Rate) -> Result<Option<Vec<Walls>>, Decline> {
    let (n, m) = (q.len(), t.len());
    // The feasible guide price covers every optimum and every contact.
    // At each vertex the two total gap lengths bound displacement.
    // Clip hit endpoints only. The preceding letters of a projected
    // word can still be needed when the window starts inside it.
    let (left, right) = model.band(n, m, g.price as i64);
    let budget = if n >= LONG && rate.k == 8 { 96 * n } else { 72 * n };
    // At two or more positions per projected eight-letter key, a
    // linked traversal can cost more than it saves. Keep contiguous
    // lists if the affordable width also covers most of the target.
    let width = left + right;
    if width >= 2 * (1 << 16) && width * 2 >= m {
        let mut words = Rolling::new(q);
        let balance = Balance::diagonal(model, rate.k);
        let indexes = rate.indexes(t)?;
        let mut visits = 0;
        return bounds::<BIN, ROWS>(g, model, m, balance, |start, stop, marks| {
            let q = words.next(stop - start);
            for idx in &indexes {
                for (&raw, &paired) in q.iter().zip(&g.paired[start..stop]) {
                    let positions = idx.hits(raw);
                    visits += positions.len();
                    if visits > budget { return None; }
                    for &v in positions {
                        witness(marks, paired, v);
                    }
                }
            }
            Some(0..marks.len())
        });
    }
    if ROWS == LOW && m <= MIN {
        sliding::<ROWS, true>(g, model, q, t, rate, (left, right), budget)
    } else {
        sliding::<ROWS, false>(g, model, q, t, rate, (left, right), budget)
    }
}

fn sliding<const ROWS: usize, const SMALL: bool>(
    g: &Guide, model: Model, q: &[u8], t: &[u8], rate: Rate, (left, right): (usize, usize), mut budget: usize,
) -> Result<Option<Vec<Walls>>, Decline> {
    let m = t.len();
    let mut words = Rolling::new(q);
    let balance = Balance::diagonal(model, rate.k);
    let mut windows = rate.windows::<SMALL>(m)?;
    let (mut targets, mut known) = (Rolling::new(t), 0);
    bounds::<BIN, ROWS>(g, model, m, balance, |start, stop, marks| {
        let lo = start.saturating_sub(left);
        let hi = (stop + right).min(m);
        while known < hi {
            let len = BIN.min(hi - known);
            let block = targets.next(len);
            for window in &mut windows { window.advance(block, known); }
            known += len;
        }
        let q = words.next(stop - start);
        for window in &windows {
            for (&raw, &paired) in q.iter().zip(&g.paired[start..stop]) {
                for v in window.hits(raw, lo) {
                    budget = budget.checked_sub(1)?;
                    witness(marks, paired, v);
                }
            }
        }
        // A contact can be the far corner, past the last indexed letter.
        Some(lo / BIN..hi / BIN + 1)
    })
}

// Every vertex on every optimum is already inside rows. Reapply the
// same inequality with a denser event test only within that region.
// A partial second scan has no effect on the first result.
fn refine<const SIDE: usize, const ORDERED: bool>(
    g: &Guide, model: Model, q: &[u8], t: &[u8], rows: &mut [Walls], dense: bool,
) -> Result<bool, Decline> {
    // A completed refinement can avoid a very large fill on long,
    // displaced inputs. A partial one buys no reduction at all.
    let budget = if q.len() >= LONG { 192 } else { 128 };
    let mut events = super::fine::Triplets::<ORDERED>::new(t, budget * q.len(), short(model))?;
    let mut words = Rolling::new(q);
    // With a low pilot price, long drift or repeats can give wide
    // rows but a dearer event test rarely shrinks them.
    let carry = dense && carry::eligible(model);
    let balance = if carry { carry::RATE } else { Balance::diagonal(model, 3) };
    let fine = bounds::<SIDE, HEIGHT>(g, model, t.len(), balance, |start, stop, marks| {
        let row = rows[start / HEIGHT];
        let complete = events.mark(words.next(stop - start), row.lo, (row.hi + 1).min(t.len()), |i, j, x, y| {
            if g.paired[start + i] != j as u32 && (!carry || carry::possible(x, y)) {
                marks[j / SIDE] |= 1u128 << (j % SIDE);
            }
        });
        complete.then_some(row.lo / SIDE..row.hi / SIDE + 1)
    })?;
    let Some(fine) = fine else { return Ok(false) };
    for (row, r) in rows.iter_mut().zip(fine) {
        row.lo = row.lo.max(r.lo);
        row.hi = row.hi.min(r.hi);
    }
    Ok(true)
}

// The prefix potential counts each target position at most once in
// each bin. A chain to just before a's bin can always be followed by
// an excursion a..b, so its gain is bounded by after(b) - before(a).
fn bounds<const SIDE: usize, const ROWS: usize>(
    g: &Guide, model: Model, m: usize, balance: Balance,
    mut mark: impl FnMut(usize, usize, &mut [u128]) -> Option<std::ops::Range<usize>>,
) -> Result<Option<Vec<Walls>>, Decline> {
    let n = g.paired.len();
    let Balance { scale: k, cap } = balance;
    let (b, x) = Balance::units(model);
    // Scale actual prices by k. For P = kb j + (x-kb) i and Q with i,j
    // interchanged, Q-P = h (i-j). Each match gains x. Each
    // mismatch loses at least (k-1) x. A short gap can retain credit.
    let leg = k * b;
    let h = 2 * leg - x;
    let mut by_i = Vec::new();
    let mut by_j = Vec::new();
    let mut prefix = Vec::<[i32; 2]>::new();
    let mut marks = Vec::<u128>::new();
    // Row extrema are read only at slab boundaries. Map each
    // row i to ceil(i / ROWS) for the prefix and to
    // floor(i / ROWS) for the suffix. Keep maxima over blocks of
    // target columns too, relaxing the corresponding inequality.
    const GROUP: usize = 4;
    grow(&mut by_i, n.div_ceil(ROWS) + 1)?;
    grow(&mut by_j, m / GROUP + 1)?;
    by_i.fill([NONE; 2]);
    by_j.fill([NONE; 2]);
    grow(&mut prefix, m / SIDE + 1)?;
    grow(&mut marks, m / SIDE + 1)?;
    let mut contacts = g.contacts().peekable();
    let mut last = None;
    let (mut ready, mut edge) = (0, 0);
    for slab in 0..=n / SIDE {
        let start = slab * SIDE;
        let stop = (start + SIDE).min(n);
        let Some(span) = mark(start, stop, &mut marks) else { return Ok(None) };
        // When the active interval moves right, the value from
        // above at the first bin dominates every column to its left.
        // Unseen columns to the right share the last prefix value.
        prefix[ready..span.end].fill([edge; 2]);
        ready = span.end;
        let mut left = 0;
        for (cell, bits) in prefix[span.clone()].iter_mut().zip(&mut marks[span.clone()]) {
            let before = left.max(cell[1]);
            left = before + x * bits.count_ones() as i32;
            *bits = 0;
            *cell = [before, left];
        }
        edge = left;
        while let Some((i, j, u)) = contacts.next_if(|&(i, ..)| i / SIDE == slab) {
            debug_assert!(span.contains(&(j / SIDE)));
            let [before, after] = prefix[j / SIDE];
            let begin = -k * u - before;
            let end = k * u + after;
            let p = leg * j as i32 + (x - leg) * i as i32;
            let q = leg * i as i32 + (x - leg) * j as i32;
            by_i[i.div_ceil(ROWS)][0] = by_i[i.div_ceil(ROWS)][0].max(p + begin);
            by_i[i / ROWS][1] = by_i[i / ROWS][1].max(end - p);
            by_j[j / GROUP][0] = by_j[j / GROUP][0].max(q + begin);
            by_j[j / GROUP][1] = by_j[j / GROUP][1].max(end - q);
            last = Some((i, j, u as usize));
        }
    }
    debug_assert_eq!(last, Some((n, m, g.price)));
    debug_assert!(contacts.next().is_none());
    // On an optimum take a just after the previous shared paired
    // step, b just before the next, using the corners at either end.
    // No gap crosses either join. The guide segment costs U(b)-U(a)
    // and can replace the excursion without reopening any gap.
    // Arbitrary shared vertices would not suffice for this argument.
    //
    // Reaching (i,j) uses at least i-j-(a.i-a.j) vertical bytes,
    // each costing h beyond P and the gap premiums. Thus
    //   h(i-j) <= max_{a.j<=j} (Q(a)+begin(a))
    //           + max_{b.i>=i} (end(b)-P(b)) + cap.
    // Reflect for j-i. Both walls only advance.
    max_both(&mut by_i);
    max_both(&mut by_j);
    let mut rows = Vec::<Walls>::new();
    grow(&mut rows, n.div_ceil(ROWS) + 1)?;
    // Include one spare cell at artificial edges for refill.
    let mut lo = 0;
    let mut hi = 0;
    for (slab, pair) in by_i.windows(2).enumerate() {
        let start = (slab * ROWS) as i32;
        let stop = ((slab + 1) * ROWS).min(n) as i32;
        let back = pair[0][1];
        let out = pair[1][0];
        // Reject a block only if even its nearest column fails.
        while lo < m / GROUP && h * (start - ((lo + 1) * GROUP - 1) as i32) > by_j[lo][0] + back + cap {
            lo += 1;
        }
        while hi < m / GROUP && h * (((hi + 1) * GROUP) as i32 - stop) <= out + by_j[hi + 1][1] + cap {
            hi += 1;
        }
        rows[slab].lo = (lo * GROUP).saturating_sub(1);
        rows[slab].hi = ((hi + 1) * GROUP).min(m);
    }
    let end = rows.len() - 1;
    rows[end] = rows[end - 1];
    Ok(Some(rows))
}

fn mean_width(rows: &[Walls], n: usize) -> u64 {
    let total = rows[..rows.len() - 1].iter().map(|r| (r.hi - r.lo) as u64).sum::<u64>();
    total * HEIGHT as u64 / n as u64
}

// Estimate the wavefront work of separate pieces from their known
// prices. Leave out mandatory gaps, a long insertion needs little
// search. Each rest is nonnegative, and even the square of their sum
// fits i64 under MAX_SPAN and the grid's bound of 127 per input byte.
// A strip is slow on repeats. Those are expensive in few places only,
// so ask for errors everywhere as well.
pub(in crate::affine::grid) fn costly(model: Model, cuts: &[Node], per_byte: i64) -> bool {
    let end = cuts[cuts.len() - 1];
    let span = end.at[0].max(end.at[1]) as i64;
    let work = cuts.windows(2).map(|p| {
        let [i, j] = [0, 1].map(|k| p[1].at[k] - p[0].at[k]);
        let rest = p[1].sum - p[0].sum - model.gap(i.abs_diff(j));
        debug_assert!(rest >= 0);
        rest * rest
    }).sum::<i64>();
    4 * end.sum >= span && work >= per_byte * span
}

fn suits(model: Model, n: usize, m: usize) -> bool {
    n.min(m) >= MIN && n.max(m) <= 1_000_000 && n.abs_diff(m) <= n / 8
        && prices(model)
}

fn prices(model: Model) -> bool {
    let u = model.gap(1) as usize;
    if model.extend() == 1 {
        matches!((model.mismatch(), u), (2, 4) | (4, 8))
    } else {
        (7..=8).contains(&u) && (4..=u).contains(&model.mismatch())
    }
}

// Which diagonal allowance to use, in match rewards.
fn short(model: Model) -> bool { model.mismatch() == 2 || model.extend() >= 2 }

// Can a strip replace a search for cuts?
pub(in crate::affine) fn rivals(model: Model, n: usize, m: usize) -> bool {
    // With a discounted reward the walls are wider. Give the cuts
    // their full search before trying those prices.
    model.extend() == 1 && n.min(m) >= RIVAL && n.max(m) <= LONG && suits(model, n, m)
}

// Walls around a guide take time in proportion to the length. From what
// price do they beat wavefronts? Those are cheaper without a history.
// With one gap piece a narrow band of a single table does so sooner still.
pub(in crate::affine) fn brisk<const TRACE: bool>(model: Model, n: usize, m: usize) -> Option<usize> {
    if compact(n, m) && !model.dual() && prices(model) {
        return Some((n.max(m) * model.extend() * if TRACE { 18 } else { 12 }).isqrt());
    }
    let per_byte = if TRACE || model.dual() { 80 } else { 128 };
    (n.min(m) >= LEAST && brief(model, n, m)).then(|| (n.max(m) * per_byte).isqrt())
}

/// Does a pair fill one table, without any walls?
pub(in crate::affine) fn compact(n: usize, m: usize) -> bool { n.max(m) < LEAST }

// Walls are loose and slow to find among many equal words. A whole table
// takes its time even if the estimate is far too high.
pub(in crate::affine) fn unsuited(model: Model, q: &[u8], t: &[u8], price: usize) -> Result<bool, Decline> {
    let (n, m) = (q.len(), t.len());
    if compact(n, m) {
        let (left, right) = model.band(n, m, price as i64);
        return Ok(!Band::new(left, right).worthwhile(n, m));
    }
    Ok(super::pairs(q, t)? > FEW * n as u64)
}

fn brief(model: Model, n: usize, m: usize) -> bool {
    n.min(m) >= NARROW && n.max(m) <= THIN && n.abs_diff(m) <= n / 8 && prices(model)
}

// Join low slabs into the usual ones.
fn merge(low: &[Walls], n: usize) -> Result<Vec<Walls>, Decline> {
    let mut rows = Vec::<Walls>::new();
    grow(&mut rows, n.div_ceil(HEIGHT) + 1)?;
    for (row, part) in rows.iter_mut().zip(low[..low.len() - 1].chunks(HEIGHT / LOW)) {
        (row.lo, row.hi) = (part[0].lo, part[part.len() - 1].hi);
    }
    let end = rows.len() - 1;
    rows[end] = rows[end - 1];
    Ok(rows)
}

// The diagonals that these walls allow, below and above the main one.
fn drift<const ROWS: usize>(rows: &[Walls], n: usize) -> (usize, usize) {
    rows[..rows.len() - 1].iter().enumerate().fold((0, 0), |(left, right), (slab, row)| {
        let start = slab * ROWS;
        (left.max((start + ROWS).min(n).saturating_sub(row.lo)), right.max(row.hi.saturating_sub(start)))
    })
}

// Shorter words for a guide that pays a larger share of all mismatches.
fn rate(g: &Guide, model: Model) -> Rate {
    let (_, reward) = Balance::units(model);
    let k = match g.price as u64 * 400 / (g.paired.len() as u64 * reward as u64) {
        ..=40 => 8,
        // At this density a long input can pay for far more hits
        // than a short one. Keep a longer exact tail in its two
        // projections to limit the work of any later refinement.
        41..=55 if g.paired.len() >= SHORT => 6,
        41..=68 => 5,
        _ => 4,
    };
    Rate { k, short_cap: short(model) }
}

impl Workspace {
    // One band around the walls of a pair that fits a single table. They
    // hold every vertex of every optimal path. A predecessor in the band is
    // never priced too low, so the walk back makes the table's own choices.
    pub(in crate::affine::grid) fn narrow<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8],
    ) -> Result<Option<Band>, Decline> {
        let (n, m) = (q.len(), t.len());
        if !brief(model, n, m) { return Ok(None); }
        if super::pairs(q, t)? > FEW * n as u64 { return Ok(None); }
        let Some(g) = Guide::make::<TRACE>(model, q, t)? else { return Ok(None) };
        // The price of the guide can prove a band by itself.
        let (left, right) = model.band(n, m, g.price as i64);
        let known = Band::new(left, right);
        if known.slim() && known.pays(n, m) { return Ok(Some(known)); }
        let Some(rows) = envelope::<LOW>(&g, model, q, t, rate(&g, model))? else { return Ok(None) };
        let (left, right) = drift::<LOW>(&rows, n);
        let band = Band::new(left, right);
        Ok(band.pays(n, m).then_some(band))
    }

    // Try a whole strip before a trace of pieces that would cost more.
    // The cuts stay valid if it declines.
    pub(in crate::affine::grid) fn whole<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], cuts: &[Node],
    ) -> Result<Option<usize>, Decline> {
        self.begin_global();
        match self.scan::<TRACE>(model, q, t, cuts[cuts.len() - 1].sum as usize) {
            Ok(Some(price)) => {
                if !TRACE { self.release(); }
                Ok(Some(price as usize))
            }
            Err(Decline::Allocation) => Err(Decline::Allocation),
            _ => { self.release(); Ok(None) }
        }
    }

    // Only called on non-direct global pairs. Traces use the same upper
    // bound across successful cutoffs so their choice stays stable.
    pub(in crate::affine::grid) fn scan<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], upper: usize,
    ) -> Result<Option<i64>, Decline> {
        if upper < q.len() / 12 || !suits(model, q.len(), t.len()) { return Ok(None); }
        self.try_scan::<TRACE>(model, q, t)
    }

    fn try_scan<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8],
    ) -> Result<Option<i64>, Decline> {
        let n = q.len();
        // On short pairs the six-letter count predicts expensive
        // scans in repeats. A corridor costs little enough there to
        // skip even the guide, with or without a trace.
        let crowd = if n.max(t.len()) <= THIN {
            2 * FEW
        } else if model.extend() > 1 {
            // For discounted rewards tolerate random hits of an eight
            // letter word, but few additional copies in repeats.
            FEW + (t.len() >> 16) as u64
        } else {
            CROWD
        };
        if super::pairs(q, t)? > crowd * n as u64 { return Ok(None); }
        let Some(g) = Guide::make::<TRACE>(model, q, t)? else {
            return Ok(None);
        };
        // Even the guide charging a fresh gap every byte costs
        // at most 8 * (n+m). Scaled terms, indices and event counts
        // fit i32 at these lengths. Sum strip areas in u64.
        // At k=4 the diagonal allowance is x/4 per letter. A
        // second scan at k=3 can pay more, especially with all the
        // contacts of a traced guide on a short input.
        let retry = n < SHORT;
        let allowance = if retry { 5 } else { 4 };
        if g.price * 16 > n.max(t.len()) * model.mismatch() * allowance { return Ok(None); }
        let rate = rate(&g, model);
        let mut rows = if brief(model, n, t.len()) {
            let Some(short) = envelope::<LOW>(&g, model, q, t, rate)? else { return Ok(None) };
            let rows = merge(&short, n)?;
            let (left, right) = drift::<LOW>(&short, n);
            let band = Band::new(left, right);
            if band.snug() { return self.slide::<TRACE>(model, q, t, band).map(Some); }
            rows
        } else {
            let Some(rows) = envelope::<HEIGHT>(&g, model, q, t, rate)? else { return Ok(None) };
            rows
        };
        let wide = mean_width(&rows, n);
        // Five matches occur much more often than six. Wait for
        // a wider strip before paying for the denser second scan.
        let ceiling = n as u64 / if retry { 2 } else { 3 };
        let least = if short(model) { 700 } else { 450 };
        if (least..=50_000).contains(&wide) && wide <= ceiling {
            // With a dense guide, sorting long lists by key saves
            // repeated pointer walks. On sparser guides such a width
            // often means repeats, which need the finer slabs.
            if rate.k == 4 && wide >= 8192 && n >= SHORT {
                refine::<32, true>(&g, model, q, t, &mut rows, rate.k == 4)?;
            } else {
                refine::<16, false>(&g, model, q, t, &mut rows, rate.k == 4)?;
            }
        }
        // On a short input most of the work is already done, and even
        // half of the table costs less than starting again.
        let share = if retry { 2 } else { 8 };
        if mean_width(&rows, n) > n as u64 / share { return Ok(None); }
        // A price alone needs one pass and neither samples nor checkpoints.
        let price = if TRACE {
            self.with_pilot(model, q, t, &rows, g)?
        } else {
            self.fill_strip::<false>(model, q, t, &rows, &mut [])?
        };
        Ok(Some(price))
    }
}

#[cfg(test)]
mod tests;
