//! Nearly clean global pairs, without a table or a word index.
//!
//! Price one script from local repairs. Let g(n) be the cheapest price of a
//! gap of n letters and d the length difference. After a complete gap or
//! paired step on diagonal k the rest costs at least g(|d-k|). This need
//! not hold inside a gap. Adding this bound to the price so far and
//! subtracting g(d) gives an excess that no whole step can lower, because
//! g is increasing and subadditive.
//!
//! Take disjoint words from the matched stretches of the script that match on
//! none of these other diagonals. A cheaper script matches such a word in
//! place or damages it. The rule in `grid::cuts` then gives stretches that
//! some optimal path meets. It might as well start there with the stretch: it
//! crossed the row or column of that start before, and one gap from there to
//! the start costs no more than its own way to the diagonal of the stretch.
//! So cut at the start. Mostly one change is left between two cuts, and that
//! part of the script is optimal. Search the others in order of their excess.

use super::{Aligner, Error, Goal, Mode, Search};
use crate::affine::grid::{MAX_SPAN, Model};
use crate::alignment::push_run;
use crate::wavefront::{common_end, matching_words};
use crate::{Op, Run};
use std::ops::ControlFlow::{self, Break, Continue};

/// Most changes in the first script, and its largest excess in units of a
/// substitution. Beyond it the word index of `grid::cuts` is as fast.
const STEPS: usize = 64;
const EXCESS: usize = 64;
/// The words of a script have to be worth this many times its excess, once
/// it has five steps. In noisier pairs few cuts are left.
const CREDIT: usize = 3;
/// Most steps in a row without a matched word.
const LOST: usize = 8;
/// A gap this long is left to other solvers unless few changes are near it.
pub(super) const LONG: i32 = 128;
/// Letters per word.
const WORD: usize = 8;
/// Largest excess of a part to search here, in units of the cheapest change
/// that ends on the same diagonal, and the most rows this can take.
const CHANGES: usize = 8;
const MOST: usize = 64;
/// Most diagonals of such a part. Their set is kept in one word per row.
const WIDTH: usize = u32::BITS as usize;

/// A paid step and the matches after it. Shifts consume the longer input.
/// Zero is a substitution.
#[derive(Clone, Copy)]
struct Step {
    shift: i32,
    matched: u32,
    /// Where these matches start in the shorter input.
    at: u32,
}

/// Letters consumed by a substitution or a shift.
#[inline]
fn takes(shift: i32) -> [usize; 2] {
    if shift == 0 { [1; 2] } else { [-shift, shift].map(|n| n.max(0) as usize) }
}

/// Cumulative prices at candidate cuts suffice to price every piece.
/// The grid span bound keeps the price and the number of gap bytes in u32.
#[derive(Clone, Copy, Default)]
struct Prefix {
    price: u32,
    drift: i32,
    gaps: u32,
    steps: u32,
}

impl Prefix {
    #[inline]
    fn advance(&mut self, shift: i32, p: &Prices) {
        self.price += p.pay(shift) as u32;
        self.drift += shift;
        self.gaps += shift.unsigned_abs();
        self.steps += 1;
    }
}

/// A stretch with at least one disjoint word. The price is sampled at
/// its start. No individual changes have to be kept for a cost search.
#[derive(Clone, Copy)]
struct Stretch {
    prefix: Prefix,
    at: [usize; 2],
    matched: usize,
    /// Price of the script less all credit and drift, at its first word.
    rest: i64,
    /// The least such value at any earlier word.
    least: i64,
}

#[derive(Default)]
pub(super) struct Workspace {
    steps: Vec<Step>,
    stretches: Vec<Stretch>,
    better: Vec<Step>,
    reaches: Reaches,
}

/// The furthest start on each diagonal at each excess, the matches on that
/// diagonal since the last gap and the diagonal before (its own after a
/// substitution).
#[derive(Default)]
struct Reaches { cells: Vec<u64> }

struct Prices {
    model: Model,
    mismatch: usize,
    drift: i32,
    /// The least opening price of any piece.
    open: usize,
    /// Two runs in opposite directions with nothing in between can only beat
    /// substitutions if both have at least this length.
    opposed: u32,
}

/// The part has to go to another solver, or there is no memory.
enum Unfit { Shape, Memory }

impl Prices {
    #[inline]
    fn gap(&self, n: i32) -> usize { self.model.gap(n.unsigned_abs() as usize) as usize }

    #[inline]
    fn pay(&self, shift: i32) -> usize { if shift == 0 { self.mismatch } else { self.gap(shift) } }

    /// The largest excess of a part to search here.
    #[inline]
    fn widest(&self) -> usize { (CHANGES * self.mismatch).min(MOST) }

    /// What remains to be paid from diagonal k.
    #[inline]
    fn rest(&self, k: i32) -> usize { self.gap(self.drift - k) }

    /// Excess of a gap from diagonal k to another.
    #[inline]
    fn step(&self, k: i32, to: i32) -> usize { self.gap(to - k) + self.rest(to) - self.rest(k) }

    /// Lower bound on excess at a step boundary on diagonal k. It grows
    /// with distance outside [0, d], and inside from each end to the middle.
    #[inline]
    fn visit(&self, k: i32) -> usize { self.gap(k) + self.rest(k) - self.gap(self.drift) }
}

/// Matching letters, counting up to eight. All that is left counts as eight.
#[inline]
fn look(a: &[u8], b: &[u8]) -> usize {
    #[cold]
    #[inline(never)]
    fn short(a: &[u8], b: &[u8]) -> usize {
        let matched = matching_words::<false>(a, b);
        if matched == a.len().min(b.len()) { WORD } else { matched }
    }
    match (a.first_chunk(), b.first_chunk()) {
        (Some(&x), Some(&y)) => (u64::from_le_bytes(x) ^ u64::from_le_bytes(y)).trailing_zeros() as usize / 8,
        _ => short(a, b),
    }
}

/// Follow the best local repair at each difference. Any result is a script.
/// Give up on a pair without enough words to pay for its changes.
#[inline]
fn walk<const TRACE: bool>(s: &[u8], l: &[u8], p: &Prices, work: &mut Workspace) -> Result<Option<Prefix>, Error> {
    work.stretches.clear();
    if TRACE {
        work.steps.clear();
        work.steps.try_reserve(STEPS)?;
    }
    let mut prefix = Prefix::default();
    let required = p.gap(p.drift);
    let (charge, most) = (p.model.disruption(), EXCESS * p.mismatch);
    // A letter is worth a substitution. Chance matches are short.
    let unit = p.mismatch.min(8);
    let (mut x, mut y, mut excess, mut credit, mut lost) = (0, 0, 0, 0, 0);
    loop {
        let k = y as i32 - x as i32;
        let left = p.drift - k;
        let after = |to: i32| {
            let [a, b] = takes(to);
            if x + a <= s.len() && y + b <= l.len() { look(&s[x + a..], &l[y + b..]) } else { 0 }
        };
        let mut shift = 0;
        if x == s.len() || y == l.len() {
            if left == 0 { return Ok(Some(prefix)); }
            shift = left;
        } else {
            let (mut best, mut same) = (0, 0);
            for to in [0, 1, -1, 2, -2, 3, -3, left] {
                let matched = after(to);
                let gain = (matched * unit) as i64;
                if to == 0 {
                    (same, best) = (matched, gain - p.mismatch as i64);
                    if same >= 6 { break; }
                } else if matched >= 5 && gain > best {
                    let value = gain - p.step(k, k + to) as i64;
                    if value > best { (best, shift) = (value, to); }
                }
            }
            // Look farther for a whole word, also near the last gap.
            if shift == 0 && same < 4 && credit >= 2 * excess {
                let mut least = usize::MAX;
                for i in 0..34 {
                    let to = if i < 26 { 4 + i / 2 } else { i / 2 - 12 };
                    let to = if i % 2 == 0 { to } else { -to } + if i < 26 { 0 } else { left };
                    if after(to) == WORD && to != 0 && p.step(k, k + to) < least { (least, shift) = (p.step(k, k + to), to); }
                }
            }
        }
        prefix.advance(shift, p);
        excess = prefix.price as usize + p.rest(prefix.drift) - required;
        if excess > most || lost == LOST || prefix.steps > STEPS as u32 || (prefix.steps > 5 && credit < CREDIT * excess) {
            return Ok(None);
        }
        let [a, b] = takes(shift);
        (x, y) = (x + a, y + b);
        let matched = common_end::<false>(&s[x..], &l[y..]);
        if TRACE {
            #[cfg(test)]
            crate::affine::tests::path_work();
            work.steps.push(Step { shift, matched: matched as u32, at: x as u32 });
        }
        if matched < WORD {
            lost += 1;
        } else {
            lost = 0;
            credit += matched / WORD * charge;
            work.stretches.try_reserve(1)?;
            work.stretches.push(Stretch { prefix, at: [x, y], matched, rest: 0, least: 0 });
        }
        (x, y) = (x + matched, y + matched);
    }
}

/// Does the word of `s` at x, which matches at y, match on no other
/// diagonal from lo to hi? Its own can lie outside.
#[inline]
fn alone(s: &[u8], l: &[u8], x: usize, y: usize, lo: i32, hi: i32) -> bool {
    // One vector of letters, and the least window worth it.
    const LANES: usize = 16;
    const WIDE: usize = 64;
    let word: &[u8; WORD] = s[x..].first_chunk().unwrap();
    let from = (x as i32 + lo).max(0) as usize;
    let to = ((x + WORD) as i32 + hi).min(l.len() as i32) as usize;
    let mut l = &l[from..to];
    let own = u8::from((lo..=hi).contains(&(y as i32 - x as i32)));
    let mut found = 0;
    // Compare many positions at once, one letter of the word at a time.
    while l.len() >= WIDE && let Some(block) = l.first_chunk::<{ LANES + WORD - 1 }>() {
        let mut same = [1u8; LANES];
        for (row, &letter) in block.windows(LANES).zip(word) {
            for (same, &c) in same.iter_mut().zip(row) { *same &= u8::from(c == letter); }
        }
        found += same.iter().sum::<u8>();
        if found > own { return false; }
        l = &l[LANES..];
    }
    let word = u64::from_le_bytes(*word);
    let rest = l.windows(WORD).map(|w| u64::from(u64::from_le_bytes(w.try_into().unwrap()) == word));
    u64::from(found) + rest.sum::<u64>() == u64::from(own)
}

impl Reaches {
    /// Find the least excess up to `limit`, below MOST, and its steps, last one first.
    fn search<const TRACE: bool>(
        &mut self, s: &[u8], l: &[u8], p: &Prices, limit: usize, steps: &mut Vec<Step>,
    ) -> Result<Option<usize>, Unfit> {
        let d = p.drift;
        let mut outside = 0;
        while p.visit(-outside - 1) <= limit { outside += 1; }
        let mut inside = 0;
        while 2 * inside < d && inside < WIDTH as i32 && p.visit(inside + 1) <= limit { inside += 1; }
        let split = inside.max(d - inside);
        let first = if 2 * inside >= d { d } else { inside };
        let mut at = [0; WIDTH];
        let mut width = 0;
        for k in (-outside..=first).chain(split.max(first + 1)..=d + outside) {
            if width == WIDTH { return Err(Unfit::Shape); }
            at[width] = k;
            width += 1;
        }
        let at = &at[..width];
        let end = at.iter().position(|&k| k == d).unwrap();
        let size = (limit + 1) * width;
        self.cells.clear();
        if self.cells.try_reserve(size).is_err() { return Err(Unfit::Memory); }
        self.cells.resize(size, 0);
        let cells = &mut self.cells[..];
        let mut live = [0u32; MOST];
        let mut best = [-1i32; WIDTH];
        // No gap came before the first matches.
        cells[outside as usize] = 255 << 8 | outside as u64;
        live[0] = 1 << outside;
        for e in 0..=limit {
            // Only the unavoidable gap has no excess. It ends on d.
            for part in [!(1 << end), 1 << end] {
                let mut row = live[e] & part;
                while row != 0 {
                    let c = row.trailing_zeros() as usize;
                    row &= row - 1;
                    let cell = cells[e * width + c];
                    let (start, from, k) = ((cell >> 16) as i32, (cell & 255) as usize, at[c]);
                    if start <= best[c] { continue; }
                    let x = (start - k) as usize;
                    let matched = matching_words::<false>(&s[x..], &l[start as usize..]);
                    let reach = start + matched as i32;
                    best[c] = reach;
                    if c == end && reach as usize == l.len() {
                        if TRACE { self.trace(at, end, e, reach, p, steps)?; }
                        return Ok(Some(e));
                    }
                    // Matches on this diagonal since the last gap.
                    let kept = matched.saturating_add((cell >> 8 & 255) as usize).min(255);
                    let next = e + p.mismatch.min(MOST);
                    if next <= limit && (reach as usize) < l.len() && ((reach - k) as usize) < s.len() {
                        let cell = &mut cells[next * width + c];
                        *cell = (*cell).max((reach as u64 + 1) << 16 | (kept as u64) << 8 | c as u64);
                        live[next] |= 1 << c;
                    }
                    // Gaps of a and b letters with k matches in between cost
                    // at least an opening more than one gap for both, which
                    // could turn the matches into substitutions. A gap also
                    // never has to follow a substitution directly. If b goes
                    // against a, its b letters are left to pair, too.
                    let first = e == 0 && c == outside as usize;
                    if matched == 0 && from == c && !first { continue; }
                    let worth = kept * p.mismatch.min(MOST) > p.open;
                    let mut jump = |to: usize, j: i32| {
                        let next = e + p.step(k, j);
                        if next > limit { return false; }
                        let start = reach + (j - k).max(0);
                        if start > best[to] && start as usize <= l.len() && (start - j) as usize <= s.len() {
                            let cell = &mut cells[next * width + to];
                            *cell = (*cell).max((start as u64) << 16 | c as u64);
                            live[next] |= 1 << to;
                        }
                        true
                    };
                    // Beyond both corners every further letter costs more.
                    let opposed = p.opposed != u32::MAX;
                    if worth || (opposed && at[from] >= k) {
                        for to in c + 1..width {
                            let j = at[to];
                            if !worth && kept == 0 && j.abs_diff(k) < p.opposed { continue; }
                            if !jump(to, j) && j > d { break; }
                        }
                    }
                    if worth || (opposed && at[from] <= k) {
                        for to in (0..c).rev() {
                            let j = at[to];
                            if !worth && kept == 0 && j.abs_diff(k) < p.opposed { continue; }
                            if !jump(to, j) && j < 0 { break; }
                        }
                    }
                }
            }
        }
        Ok(None)
    }

    fn trace(&self, at: &[i32], mut c: usize, mut e: usize, mut reach: i32, p: &Prices, steps: &mut Vec<Step>) -> Result<(), Unfit> {
        #[cfg(test)]
        crate::affine::tests::path_work();
        loop {
            let cell = self.cells[e * at.len() + c];
            let (start, from) = ((cell >> 16) as i32, (cell & 255) as usize);
            let matched = (reach - start) as u32;
            if e == 0 && from == c { debug_assert_eq!(start, 0); return Ok(()); }
            let shift = at[c] - at[from];
            if steps.try_reserve(1).is_err() { return Err(Unfit::Memory); }
            steps.push(Step { shift, matched, at: (start - at[c]) as u32 });
            reach = start - if shift == 0 { 1 } else { shift.max(0) };
            e -= if shift == 0 { p.mismatch } else { p.step(at[from], at[c]) };
            c = from;
        }
    }
}

impl Workspace {
    /// Mark one cut per stretch where the script is safe, if there is any.
    #[inline]
    fn cut(&mut self, s: &[u8], l: &[u8], p: &Prices, total: Prefix) -> bool {
        let stretches = &mut self.stretches;
        let charge = p.model.disruption() as i64;
        let excess = total.price as usize - p.gap(p.drift);
        let mut out = 0;
        while p.visit(-out - 1) < excess { out += 1; }
        let (lo, hi) = (-out, p.drift + out);
        let e = p.model.extend() as i64;
        let rate = |v: Prefix| i64::from(v.price) - e * i64::from(v.drift);
        // Both sides of a step need words to pay for it, each compared with
        // the whole band. Allow a few passes over the inputs for this.
        let words = 2 * rate(total) / charge;
        if words * i64::from(hi - lo + WORD as i32) > (1 << 14) + 4 * (s.len() + l.len()) as i64 { return false; }
        let (mut credit, mut least, mut keep, mut next) = (0, 0, 0, 0);
        for i in 0..stretches.len() {
            let Stretch { prefix, at: [x, y], matched, .. } = stretches[i];
            // Pay for the changes through the next stretch of two words.
            next = next.max(i + 1);
            while next < stretches.len() && stretches[next].matched < 2 * WORD { next += 1; }
            let until = stretches.get(next).map_or(total, |s| s.prefix);
            let need = (rate(until) - credit - least + charge - 1) / charge;
            let mut words = 0;
            for w in 0..(matched / WORD).min(2 * need as usize).min(64) {
                if alone(s, l, x + w * WORD, y + w * WORD, lo, hi) {
                    words += 1;
                    if words == need { break; }
                }
            }
            if words != 0 {
                let rest = rate(prefix) - credit - charge;
                stretches[keep] = Stretch { rest, least, ..stretches[i] };
                keep += 1;
                credit += charge * words;
                least = least.min(rate(prefix) - credit);
            }
        }
        stretches.truncate(keep);
        // Within a stretch these values fall by the charge. So it has a word
        // for a cut if the least one before the stretch is at least a charge
        // above the largest after it. Both corners count as words.
        let mut later = rate(total) - credit - charge;
        for i in (0..stretches.len()).rev() {
            let Stretch { rest, least, .. } = stretches[i];
            if least < later + charge { stretches.remove(i); }
            later = later.max(rest);
        }
        true
    }
}

/// The runs so far, last one first, and the matches in them.
struct Output<'a> { runs: Option<&'a mut Vec<Run>>, matches: usize, flip: bool }

impl Output<'_> {
    fn push(&mut self, op: Op, n: usize) -> Result<(), Error> {
        #[cfg(test)]
        crate::affine::tests::path_work();
        if op == Op::Match { self.matches += n; }
        if let Some(runs) = &mut self.runs { push_run(runs, op, n).map_err(|_| Error::InputTooLong)?; }
        Ok(())
    }

    fn step(&mut self, shift: i32, flip: bool) -> Result<(), Error> {
        match shift {
            0 => self.push(Op::Mismatch, 1),
            n => self.push(if (n > 0) == flip { Op::Insert } else { Op::Delete }, n.unsigned_abs() as usize),
        }
    }
}

impl Aligner {
    /// Are these prices fit for `near`? Without an opening price, or with
    /// substitutions above two gaps, other rules hold.
    #[inline(always)]
    pub(super) fn repairs(&self, model: Model) -> bool {
        self.first.open != 0 && self.second.is_none_or(|s| s.gap.open != 0)
            && self.mismatch <= 2 * model.gap(1) as usize && model.disruption() != 0
    }

    /// Continue means that the pair is not clean enough. That and the script
    /// depend on the inputs and prices only. Returns the price and the matches.
    #[inline(never)]
    pub(super) fn near<const TRACE: bool>(
        &mut self, search: &Search<'_>, cutoff: usize, required: usize, ends: (usize, usize),
        runs: Option<&mut Vec<Run>>,
    ) -> ControlFlow<Result<Option<(usize, usize)>, Error>> {
        let Some(model) = Model::new(self).filter(|&model| self.repairs(model)) else { return Continue(()) };
        let (query, target) = (search.query, search.target);
        let flip = query.len() > target.len();
        let (s, l) = if flip { (target, query) } else { (query, target) };
        let (s, l) = (&s[ends.0..s.len() - ends.1], &l[ends.0..l.len() - ends.1]);
        // Bound signed displacements and sums of gap prices even on a
        // 32-bit target. This shortcut can run before grid selection.
        if s.len() + l.len() > MAX_SPAN { return Continue(()); }
        let p = Prices { model, mismatch: self.mismatch, drift: (l.len() - s.len()) as i32, open: 0, opposed: 0 };
        let mut work = std::mem::take(&mut self.workspace.near);
        let result = match walk::<TRACE>(s, l, &p, &mut work) {
            Ok(None) => Ok(None),
            Err(e) => Err(e),
            Ok(Some(total)) => {
                let excess = total.price as usize - required;
                // A cutoff far below this script is hard to meet. Ask for
                // that alone first. A hit still needs the usual path.
                let missed = excess / 2 > cutoff - required && {
                    let search = Search { goal: Goal::Score, script: total.price as usize, ..*search };
                    matches!(self.solve_or_split::<false, false>(&search, cutoff, required, Some(ends), None), Ok(None))
                };
                if missed { Ok(Some(None)) } else {
                    self.settle::<TRACE>(&mut work, s, l, p, total, cutoff, ends, &mut Output { runs, matches: 0, flip })
                }
            }
        };
        // Nothing was allocated in its place.
        std::mem::forget(std::mem::replace(&mut self.workspace.near, work));
        match result {
            Ok(None) => Continue(()),
            Ok(Some(hit)) => Break(Ok(hit)),
            Err(Error::InputTooLong) if !TRACE => Continue(()),
            Err(error) => Break(Err(error)),
        }
    }

    /// Improve the script found by `walk`. The outer None means unfit, the
    /// inner one that the price exceeds the cutoff.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn settle<const TRACE: bool>(
        &mut self, work: &mut Workspace, s: &[u8], l: &[u8], mut p: Prices, total: Prefix, cutoff: usize,
        (prefix, suffix): (usize, usize), out: &mut Output<'_>,
    ) -> Result<Option<Option<(usize, usize)>>, Error> {
        // Runs of a and b <= a letters cost at least g(a-b), b extensions and
        // g(b). Pairing b letters instead costs g(a-b) and b substitutions.
        let pieces = || [Some(self.first), self.second.map(|s| s.gap)].into_iter().flatten();
        p.opposed = pieces().filter_map(|g| {
            let gain = self.mismatch.checked_sub(p.model.extend() + g.extend).filter(|&n| n != 0)?;
            Some((g.open / gain + 1) as u32)
        }).min().unwrap_or(u32::MAX);
        p.open = pieces().map(|g| g.open).min().unwrap();
        let p = &p;
        // One gap for the whole drift is optimal. So are substitutions that
        // cost no more than two gaps.
        let twice = 2 * p.gap(1);
        let price = |a: Prefix, b: Prefix| {
            let (cost, drift) = ((b.price - a.price) as usize, b.drift - a.drift);
            let known = cost <= p.gap(drift) || (cost <= twice && a.gaps == b.gaps);
            (cost, drift, known)
        };
        let origin = Prefix::default();
        if price(origin, total).2 {
            work.stretches.clear();
        } else if !work.cut(s, l, p, total) {
            return Ok(None);
        }

        // No part costs less than one gap for its drift. This matters only
        // if the cutoff is below the price of the script.
        let tight = cutoff < total.price as usize;
        // Without this much shift no part can be declined below. So whether
        // one is does not depend on the cutoff.
        let long = total.gaps >= LONG as u32;
        let (mut score, mut rest) = (0, 0);
        if tight || long {
            let mut last = total;
            for first in work.stretches.iter().rev().map(|c| c.prefix).chain([origin]) {
                let (cost, drift, known) = price(first, last);
                // If a path can stop anywhere inside a long gap, the search
                // by excess does not fit. Others take the whole pair as fast.
                let inside = p.gap(drift / 2) + p.gap(drift - drift / 2);
                if !known && drift.abs() >= LONG && cost > inside.min(p.gap(drift) + p.widest()) { return Ok(None); }
                rest += p.gap(drift);
                last = first;
            }
            if rest > cutoff { return Ok(Some(None)); }
            if !tight { rest = 0; }
        }

        if TRACE { out.push(Op::Match, suffix)?; }
        // Settle the parts from the last one. Letters of `s` from `left` on
        // are done, and those up to the next step are matches.
        let (mut end, mut last, mut left) = ([s.len(), l.len()], total, s.len());
        loop {
            let cut = work.stretches.pop();
            let (from, first) = cut.map_or(([0; 2], origin), |c| (c.at, c.prefix));
            let (cost, drift, known) = price(first, last);
            if tight { rest -= p.gap(drift); }
            let better = if known { None } else {
                let (s, l) = (&s[from[0]..end[0]], &l[from[1]..end[1]]);
                let room = cutoff - score - rest;
                self.part::<TRACE>(&mut work.reaches, &mut work.better, s, l, p, (cost, drift), room, left - end[0], out)?
            };
            score += better.unwrap_or(cost);
            if score + rest > cutoff { return Ok(Some(None)); }
            if better.is_some() {
                left = from[0];
            } else if TRACE {
                for &step in work.steps[first.steps as usize..last.steps as usize].iter().rev() {
                    out.push(Op::Match, left - step.at as usize)?;
                    out.step(step.shift, out.flip)?;
                    left = step.at as usize - takes(step.shift)[0];
                }
            }
            if cut.is_none() { break; }
            (end, last) = (from, first);
        }
        if TRACE { out.push(Op::Match, left + prefix)?; }
        Ok(Some(Some((score, out.matches))))
    }

    /// Solve one part, given the price and the shift of a script for it, and
    /// write it after `matched` matches. None means that the script is optimal.
    /// A price above the cutoff need not be exact.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn part<const TRACE: bool>(
        &mut self, reaches: &mut Reaches, better: &mut Vec<Step>, s: &[u8], l: &[u8], p: &Prices,
        (cost, drift): (usize, i32), cutoff: usize, matched: usize, out: &mut Output<'_>,
    ) -> Result<Option<usize>, Error> {
        let least = p.gap(drift);
        if cost - least <= p.widest() {
            let (s, l, flip) = if drift < 0 { (l, s, !out.flip) } else { (s, l, out.flip) };
            let p = Prices { drift: drift.abs(), ..*p };
            better.clear();
            match reaches.search::<TRACE>(s, l, &p, cost - least - 1, better) {
                Ok(None) => return Ok(None),
                Ok(Some(excess)) => {
                    if !TRACE { return Ok(Some(least + excess)); }
                    out.push(Op::Match, matched)?;
                    let mut left = s.len();
                    for &step in &*better {
                        out.push(Op::Match, step.matched as usize)?;
                        out.step(step.shift, flip)?;
                        left = step.at as usize - takes(step.shift)[0];
                    }
                    out.push(Op::Match, left)?;
                    return Ok(Some(least + excess));
                }
                Err(Unfit::Shape) => {}
                Err(Unfit::Memory) => return Err(Error::InputTooLong),
            }
        }
        if TRACE { out.push(Op::Match, matched)?; }
        let (query, target) = if out.flip { (l, s) } else { (s, l) };
        self.elsewhere::<TRACE>(query, target, cost, cutoff, out).map(Some)
    }

    #[inline(never)]
    fn elsewhere<const TRACE: bool>(
        &mut self, query: &[u8], target: &[u8], script: usize, cutoff: usize, out: &mut Output<'_>,
    ) -> Result<usize, Error> {
        let mut search = Search::new(query, target, Mode::Global)?;
        search.script = script;
        if !TRACE { search.goal = Goal::Score; }
        let most = script.min(cutoff);
        let Some(hit) = self.other::<TRACE>(search, most, out.runs.as_deref_mut())? else {
            assert!(most < script, "a script has this price");
            return Ok(most + 1);
        };
        let score = hit.score;
        if TRACE { out.matches += self.trace(query, target, hit, out.runs.as_deref_mut())?.matches; }
        Ok(score)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::wavefront::matching_ends;
    use crate::affine::{Alignment, Mode, compute::cuts::tests::{Random, TARIFFS}, tests::oracle::{Costs, global_score, replay}};
    use crate::affine::grid::SIMD;

    // The search alone, on inputs that `trivial` has not settled.
    fn run(a: &mut Aligner, q: &[u8], t: &[u8], cutoff: usize) -> Option<Option<Alignment>> {
        let search = Search::new(q, t, Mode::Global).unwrap();
        let Continue((required, flanks)) = a.trivial::<false>(&search, cutoff) else { return None };
        let ends = flanks.unwrap_or_else(|| matching_ends(q, t));
        let mut runs = Vec::new();
        let Break(hit) = a.near::<true>(&search, cutoff, required, ends, Some(&mut runs)) else { return None };
        runs.reverse();
        Some(hit.unwrap().map(|(score, matches)| {
            let path = Alignment { score, query: 0..q.len(), target: 0..t.len(), runs };
            assert_eq!(path.runs.iter().filter(|r| r.op == Op::Match).map(|r| r.len).sum::<usize>(), matches);
            path
        }))
    }

    #[test]
    fn a_cheap_excess_is_exact_at_every_cutoff() {
        if !SIMD { return; }
        let rounds = std::env::var("BITFRONT_NEAR_ROUNDS").map_or(20_000, |n| n.parse().unwrap());
        let mut random = Random::new(std::env::var("BITFRONT_NEAR_SEED").map_or(7, |n| n.parse().unwrap()));
        let more = [
            Costs { mismatch: 4, gaps: &[(1, 1)] },
            Costs { mismatch: 9, gaps: &[(1, 1)] },
            Costs { mismatch: 7, gaps: &[(2, 3), (9, 1)] },
            Costs { mismatch: 200, gaps: &[(3, 1)] },
            Costs { mismatch: 3, gaps: &[(1, 4), (12, 1)] },
        ];
        let mut found = [0; 2];
        for i in 0..rounds {
            let costs = if i % 3 == 0 { more[random.below(more.len())] } else { TARIFFS[random.below(TARIFFS.len())] };
            let (n, every) = if i % 8 == 0 { (100 + random.below(400), 8 + random.below(60)) } else { (1 + random.below(120), 2 + random.below(40)) };
            let (q, t) = match i % 4 {
                0 | 1 => random.pair(n, every, 30),
                2 => random.rivals(30, 24),
                _ => random.runs(WORD),
            };
            let mut a = costs.aligner();
            let Some(hit) = run(&mut a, &q, &t, usize::MAX) else { found[1] += 1; continue };
            let path = hit.unwrap();
            found[0] += 1;
            // The search counts in the common unit of all prices.
            let priced = Alignment { score: path.score * a.unit, ..path.clone() };
            assert_eq!(priced.score, global_score(&q, &t, costs), "{q:?} {t:?} {costs:?}");
            replay(&q, &t, Mode::Global, costs, &priced);
            for k in [path.score, path.score + 1, path.score + random.below(80)] {
                assert_eq!(run(&mut a, &q, &t, k), Some(Some(path.clone())), "{q:?} {t:?} {costs:?} {k}");
            }
            // `trivial` settles a cutoff below the unavoidable gap.
            assert!(matches!(run(&mut a, &q, &t, path.score - 1), None | Some(None)));
        }
        assert!(found[0] > rounds / 4, "{found:?}");
        eprintln!("{found:?}");
    }

    // Two gaps that are long only together. Found at random, then shortened.
    #[test]
    fn a_cutoff_does_not_change_who_answers() {
        if !SIMD { return; }
        let (q, t) = (b"GAGCCG", b"AGAGCCAGTACTACCTTATAAATTGCACTTATAAATTGCAGGGGTTAGAGCCGTCAGCGAGTTCAGAGCAATCAGCGAAGTGGCCTTATAAATGAGGCCTTGTTCAGAGCCGTCAGCGAAACGAAGTCAGCGAA");
        let costs = Costs { mismatch: 5, gaps: &[(5, 3)] };
        for (q, t) in [(&q[..], &t[..]), (&t[..], &q[..])] {
            let mut a = costs.aligner();
            let whole = run(&mut a, q, t, usize::MAX);
            let score = global_score(q, t, costs) / a.unit;
            for k in score..score + 200 { assert_eq!(run(&mut a, q, t, k), whole, "{k}"); }
        }
    }

    #[test]
    fn sliding_a_gap_can_remove_one_substitution_between_cuts() {
        // A:B looks like a good repair because six matches follow it.
        // Skipping Babcdef! before pairing the A saves one unit.
        let mut q: Vec<u8> = (0..73).collect();
        let mut t = q.clone();
        t[32] = 255;
        t.extend_from_slice(b"Babcdef!");
        let at = q.len();
        q.extend_from_slice(b"Aabcdef");
        q.extend(120..160);
        t.extend_from_slice(&q[at..]);
        q.push(2);
        t.push(4);
        let costs = Costs { mismatch: 1, gaps: &[(2, 1)] };
        assert_eq!(global_score(&q, &t, costs), 12);
        let mut a = costs.aligner();
        for (q, t) in [(&q[..], &t[..]), (&t[..], &q[..])] {
            let path = run(&mut a, q, t, usize::MAX).unwrap().unwrap();
            assert_eq!(path.score, 12);
            replay(q, t, Mode::Global, costs, &path);
            use crate::affine::tests::observe;
            let (aligned, work) = observe(|| a.align_at_most(q, t, Mode::Global, 12).unwrap());
            assert_eq!(aligned, Some(path));
            assert!(work > 0);
            assert_eq!(observe(|| a.score(q, t, Mode::Global)), (Ok(12), 0));
            assert_eq!(observe(|| a.locate(q, t, Mode::Global).unwrap().score), (12, 0));
            assert_eq!(a.locate_at_most(q, t, Mode::Global, 11), Ok(None));
        }
    }

    // Found with a fault in the code, then shortened. In order, a word that
    // also counts for its own diagonal outside the band, one more unit of
    // charge, and a band without its last diagonal. A word of a script has no
    // room to spare in any of them.
    #[test]
    fn close_calls() {
        if !SIMD { return; }
        let (one, two) = (Costs { mismatch: 6, gaps: &[(4, 3), (24, 2)] }, Costs { mismatch: 5, gaps: &[(5, 3)] });
        let (cheap, late) = (Costs { mismatch: 1, gaps: &[(3, 1)] }, Costs { mismatch: 9, gaps: &[(24, 2), (3, 5)] });
        for (costs, q, t) in [
            (one, "GCATCGCATCGCATCGCATCGCATCGCATCGCATCGCT", "CGCATCGCATCGCATCGCATCGCATCGCATCGC"),
            (two, "AGGAGGAGGAGGAGGAGGAGGAGGAGGAGGAGGAGGAGGAG", "TAGAGGAGGAGGAGGAGGAGGAGGAGGAGGAGGAGGAGGAGGA"),
            (
                cheap,
                "GCGTTCTTTCTTTTTTTTTTTATTTATTCGTTCGTGCGTGCGTGCATGCATCCATCCATA",
                "TCGTGCGTTCTTTCTTTTTTTTTTTATTTATTCGTTCGTGCGTGCGTGCATGCATCCATC",
            ),
            (late, "AGGGGGGGGGGGGGGGGGGGGGGGGG", "GGGGGGGGGGGGGGGGGGGGGGGGGA"),
        ] {
            for (q, t) in [(q, t), (t, q)] {
                let (q, t) = (q.as_bytes(), t.as_bytes());
                let mut a = costs.aligner();
                let path = run(&mut a, q, t, usize::MAX).unwrap().unwrap();
                assert_eq!(path.score * a.unit, global_score(q, t, costs));
            }
        }
    }

    // The cuts have to be safe in any script, not only in one from `walk`.
    // Take scripts that are optimal under other prices.
    #[test]
    fn any_script_leads_to_the_optimum() {
        if !SIMD { return; }
        let rounds = std::env::var("BITFRONT_NEAR_ROUNDS").map_or(20_000, |n| n.parse().unwrap());
        let mut random = Random::new(std::env::var("BITFRONT_NEAR_SEED").map_or(8, |n| n.parse().unwrap()));
        let mut found = [0; 3];
        for i in 0..rounds {
            let costs = TARIFFS[random.below(TARIFFS.len())];
            let (n, every) = (1 + random.below(300), 4 + random.below(40));
            let (q, t) = match i % 4 {
                0 => random.pair(n, every, 30),
                1 => random.rivals(30, 24),
                _ => random.runs(WORD),
            };
            let (prefix, suffix) = matching_ends(&q, &t);
            let (s, l) = if q.len() > t.len() { (&t, &q) } else { (&q, &t) };
            let (s, l) = (&s[prefix..s.len() - suffix], &l[prefix..l.len() - suffix]);
            let mut a = costs.aligner();
            let Some(model) = Model::new(&a).filter(|&m| a.repairs(m)) else { continue };
            if s.is_empty() { continue; }
            let p = Prices { model, mismatch: a.mismatch, drift: (l.len() - s.len()) as i32, open: 0, opposed: 0 };
            let (x, o, e) = (1 + random.below(9), random.below(9), 1 + random.below(3));
            let script = Aligner::new(x, o, e).unwrap().align(s, l, Mode::Global).unwrap();
            let mut work = Workspace::default();
            let mut at = 0;
            let mut total = Prefix::default();
            for run in script.runs {
                let n = run.len;
                let shift = match run.op {
                    Op::Match => {
                        if n >= WORD {
                            let pos = [at, (at as i32 + total.drift) as usize];
                            work.stretches.push(Stretch { prefix: total, at: pos, matched: n, rest: 0, least: 0 });
                        }
                        at += n;
                        work.steps.last_mut().unwrap().matched = n as u32;
                        continue;
                    }
                    Op::Mismatch => 0,
                    Op::Delete => n as i32,
                    Op::Insert => -(n as i32),
                };
                for _ in 0..if shift == 0 { n } else { 1 } {
                    let step = Step { shift, matched: 0, at: 0 };
                    at += takes(step.shift)[0];
                    total.advance(shift, &p);
                    work.steps.push(Step { at: at as u32, ..step });
                }
            }
            let mut runs = Vec::new();
            let mut out = Output { runs: Some(&mut runs), matches: 0, flip: false };
            let cost = total.price as usize;
            let hit = a.settle::<true>(&mut work, s, l, p, total, usize::MAX, (0, 0), &mut out).unwrap();
            let Some(Some((score, _))) = hit else { found[0] += 1; continue };
            runs.reverse();
            let path = Alignment { score: score * a.unit, query: 0..s.len(), target: 0..l.len(), runs };
            assert_eq!(path.score, global_score(s, l, costs), "{s:?} {l:?} {costs:?} {x} {o} {e}");
            replay(s, l, Mode::Global, costs, &path);
            found[if score < cost { 1 } else { 2 }] += 1;
        }
        assert!(found.iter().all(|&n| n > rounds / 50), "{found:?}");
        eprintln!("{found:?}");
    }
}
