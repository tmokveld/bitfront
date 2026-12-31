//! Fold a periodic query onto its residues. For each possible cheapest
//! vertical slope, subtract it per query byte and mark paths using it.
//! An attaining path can spend any missing full periods at a marked gap.
//! See docs/proofs/period.md.

use super::{Decline, Model, Piece, Workspace};
use crate::{Op, affine::{Error, Summary}};

const MAX: usize = 64;
// Order by adjusted price, then query span. At most m+1 vertical
// gaps of length <= MAX and m pairs, m <= 1,000,000. Even charging
// 127 for every byte gives less than 2^61 in the packed units.
const UNIT: i64 = 1 << 27;
const INF: i64 = 1 << 61;

// The low two bits choose a pair (0) or horizontal piece (1 or 2).
// Each horizontal run has its own continuation bit, 4 or 8.
const STEEP: u8 = 16;
const MORE: u8 = 32;
const MARK: u8 = 64;

struct Column {
    p: usize,
    best: [i64; 2 * MAX],
    first: [i64; 2 * MAX],
    second: [i64; 2 * MAX],
    // Last step consumed a target letter, or this is the origin.
    base: [i64; 2 * MAX],
}

fn opening(g: Piece) -> i64 { i64::from(g.start - g.extend) * UNIT }

impl Column {
    fn new(p: usize) -> Self {
        let mut base = [INF; 2 * MAX];
        base[0] = 0;
        Self { p, best: base, first: [INF; 2 * MAX], second: [INF; 2 * MAX], base }
    }

    // Two copies of each residue, before and after using the selected
    // slope. Pairs and horizontal gaps preserve the copy.
    fn advance<const DUAL: bool, const TRACE: bool>(
        &mut self, model: Model, motif: &[u8], b: u8, slope: i64, bits: &mut [u8],
    ) {
        let (a, c) = (model.first, model.second);
        let p = self.p;
        for offset in [0, p] {
            let mut prev = p - 1;
            for u in 0..p {
                let k = offset + u;
                let price = if motif[prev] == b { 0 } else { i64::from(model.mismatch) };
                let pair = self.best[offset + prev] + (price - slope) * UNIT + 1;
                let open = self.best[k] + opening(a);
                let mut tag = if self.first[k] < open { 4 } else { 0 };
                self.first[k] = self.first[k].min(open) + i64::from(a.extend) * UNIT;
                let mut base = pair.min(self.first[k]);
                tag |= u8::from(self.first[k] < pair);
                if DUAL {
                    let open = self.best[k] + opening(c);
                    if self.second[k] < open { tag |= 8; }
                    self.second[k] = self.second[k].min(open) + i64::from(c.extend) * UNIT;
                    if self.second[k] < base {
                        base = self.second[k];
                        tag = (tag & 12) | 2;
                    }
                }
                if TRACE { bits[k] = tag; }
                self.base[k] = base;
                prev = u;
            }
        }
    }

    // Zero residual slope. Choose by cost and complete turns, then
    // earliest residue. If that residue needs to wrap, every other
    // start with the same complete turns needs to wrap too.
    fn mark<const TRACE: bool>(&mut self, gap: Piece, bits: &mut [u8]) {
        let p = self.p;
        let mut value = INF;
        let mut from = 0;
        for u in 0..p {
            let (a, b) = (self.base[u], self.base[p + u]);
            let rank = a.min(b) - u as i64;
            if rank < value {
                value = rank;
                from = if a <= b { u } else { p + u };
            }
        }
        if TRACE { bits[2 * p] = from as u8; }
        let start = from % p;
        for v in 0..p {
            let end = if v > start { v } else { v + p };
            let price = value + opening(gap) + end as i64;
            if price < self.best[p + v] {
                self.best[p + v] = price;
                if TRACE { bits[p + v] |= MARK; }
            }
        }
    }

    // A more expensive vertical piece has positive residual slope.
    // Settle residue zero from all possible starts. One trip around
    // the ring now suffices, since extra turns strictly increase cost.
    fn steep<const TRACE: bool>(&mut self, gap: Piece, slope: i64, bits: &mut [u8]) {
        let p = self.p;
        let step = (i64::from(gap.extend) - slope) * UNIT + 1;
        let open = opening(gap);
        for offset in [0, p] {
            let mut run = INF;
            for u in 0..p {
                run = run.min(self.base[offset + u] + (p - u) as i64 * step);
            }
            run += open;
            // Compare with opening at p-1, as at all other residues.
            run -= step;
            let mut prev = offset + p - 1;
            for (k, tag) in (offset..offset + p).zip(&mut bits[offset..offset + p]) {
                let fresh = self.base[prev] + open;
                if TRACE && run < fresh { *tag |= MORE; }
                run = run.min(fresh) + step;
                if run < self.best[k] {
                    self.best[k] = run;
                    if TRACE { *tag |= STEEP; }
                }
                prev = k;
            }
        }
    }
}

#[derive(Clone, Copy)]
struct Bound {
    price: i64,
    span: usize,
}

fn solve<const DUAL: bool, const TRACE: bool>(
    model: Model, q: &[u8], t: &[u8], p: usize, gap: Piece, history: &mut [u8],
) -> Bound {
    let slope = i64::from(gap.extend);
    let mut col = Column::new(p);
    let mut scratch = [0; 2 * MAX + 1];
    let stride = 2 * p + 1;
    for j in 0..=t.len() {
        let bits = if TRACE { &mut history[j * stride..][..stride] } else { &mut scratch[..stride] };
        if j > 0 {
            col.advance::<DUAL, TRACE>(model, &q[..p], t[j - 1], slope, bits);
        } else if TRACE {
            bits.fill(0);
        }
        col.best[..2 * p].copy_from_slice(&col.base[..2 * p]);
        if DUAL && model.second.extend > gap.extend {
            col.steep::<TRACE>(model.second, slope, bits);
        }
        col.mark::<TRACE>(gap, bits);
    }
    let v = col.best[p + q.len() % p];
    Bound { price: v.div_euclid(UNIT) + q.len() as i64 * slope, span: v.rem_euclid(UNIT) as usize }
}

pub(super) struct Trace {
    history: Vec<u8>,
    p: usize,
    extra: usize,
}

impl Trace {
    pub(super) fn trace(
        &self, q: &[u8], t: &[u8], (prefix, suffix): (usize, usize), score: usize,
        mut emit: impl FnMut(Op, usize) -> Result<(), Error>,
    ) -> Result<Summary, Error> {
        let (query, target) = (0..q.len(), 0..t.len());
        let (q, t, vertical, horizontal) = if q.len() > t.len() {
            (q, t, Op::Insert, Op::Delete)
        } else {
            (t, q, Op::Delete, Op::Insert)
        };
        let p = self.p;
        let mut extra = self.extra;
        let mut k = p + (q.len() - prefix - suffix) % p;
        let mut j = t.len() - prefix - suffix;
        let get = |k, j| self.history[j * (2 * p + 1) + k];
        let prev = |k: usize| if k.is_multiple_of(p) { k + p - 1 } else { k - 1 };
        let mut matches = prefix + suffix;
        emit(Op::Match, suffix)?;
        loop {
            if get(k, j) & MARK != 0 {
                let from = get(2 * p, j) as usize;
                let len = (k % p + p - 1 - from % p) % p + 1;
                let pad = if from < p { std::mem::take(&mut extra) } else { 0 };
                emit(vertical, len + pad)?;
                k = from;
            } else if get(k, j) & STEEP != 0 {
                let mut len = 1;
                while get(k, j) & MORE != 0 {
                    k = prev(k);
                    len += 1;
                }
                k = prev(k);
                emit(vertical, len)?;
            }
            if j == 0 { break; }
            let piece = get(k, j) & 3;
            if piece == 0 {
                k = prev(k);
                j -= 1;
                let same = q[prefix + k % p] == t[prefix + j];
                matches += usize::from(same);
                emit(if same { Op::Match } else { Op::Mismatch }, 1)?;
            } else {
                let end = j;
                while get(k, j) & (2 << piece) != 0 { j -= 1; }
                j -= 1;
                emit(horizontal, end - j)?;
            }
        }
        debug_assert_eq!((k, extra), (0, 0));
        emit(Op::Match, prefix)?;
        Ok(Summary { query, target, score, matches })
    }
}

impl Workspace {
    // Check the entire period, including the last partial copy.
    pub(in crate::affine) fn period<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8],
    ) -> Result<Option<usize>, Decline> {
        let (q, t) = if q.len() > t.len() { (q, t) } else { (t, q) };
        let (n, m) = (q.len(), t.len());
        if m < 128 || !(384..=1_000_000).contains(&n) || n == m { return Ok(None); }
        // A short pair fits in one table. Ask for more copies and
        // a substantial length difference before replacing it.
        let limit = if n < 1024 {
            if 8 * (n - m) < n { return Ok(None); }
            n / 96
        } else {
            (n / 64).min(MAX)
        };
        let Some(p) = (1..=limit).find(|&p| {
            q[..8] == q[p..p + 8] && q[..n - p] == q[p..]
        }) else { return Ok(None) };
        // A narrow wavefront is cheaper on small shifts. Compare its
        // estimated area to the two copies of the folded table. One
        // period plus seven letters contains all eight-byte words.
        let enough = |work: usize| (work as u64).pow(2) >= 16 * p as u64 * m as u64;
        let drift = n - m;
        if !enough(drift) {
            if !enough(drift + m / 4) { return Ok(None); }
            let (missing, _) = super::disjoint(t, &q[..p + 7]);
            if !enough(drift + 2 * missing) { return Ok(None); }
        }
        self.fold::<TRACE>(model, q, t, p)
    }

    fn fold<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], p: usize,
    ) -> Result<Option<usize>, Decline> {
        let (n, m) = (q.len(), t.len());
        let len = (2 * p + 1) * (m + 1);
        if len > 16 << 20 { return Ok(None); }
        self.begin_global();
        let mut history = Vec::new();
        if TRACE {
            #[cfg(test)]
            crate::affine::tests::path_work();
            history.try_reserve_exact(len)?;
            history.resize(len, 0);
        }

        let (a, b) = (model.first, model.second);
        let same = a.extend == b.extend;
        let cheapest = if same && b.start < a.start { b } else { a };
        let mut answer = if model.dual() {
            solve::<true, TRACE>(model, q, t, p, cheapest, &mut history)
        } else {
            solve::<false, TRACE>(model, q, t, p, cheapest, &mut history)
        };
        // Without a cheap vertical gap all the excess query letters
        // must pay at least the more expensive slope. If that could win,
        // price the second class without overwriting an attaining trace.
        if !same && i64::from(b.extend) * ((n - m) as i64) < answer.price {
            let other = solve::<true, false>(model, q, t, p, b, &mut []);
            if other.price < answer.price || (other.price == answer.price && answer.span > n) {
                answer = other;
                if TRACE && answer.span <= n {
                    solve::<true, true>(model, q, t, p, b, &mut history);
                }
            }
        }
        if answer.span > n { return Ok(None); }
        if TRACE { self.period = Some(Trace { history, p, extra: n - answer.span }); }
        Ok(Some(answer.price as usize))
    }
}

#[cfg(test)]
mod tests;
