//! A draft byte emits zero, one or two observed bytes. Sum over
//! alignments in a band centered on the linear length interpolation.
//! The same forward and backward rows score all edits at one cut.
//! These are approximate likelihoods, distinct from graph support.

use super::{Result, changes, copy, filled, push, reset};
use std::cmp::Reverse;
use wide::f64x2;

pub(super) const UNIT: f64 = 4096.0;

#[derive(Clone, Copy, Debug)]
pub(super) struct Rates {
    pub add: f64,
    pub drop: f64,
    pub sub: f64,
    pub copy: f64,
    pub first: f64,
}

impl Rates {
    pub fn balanced(error: f64) -> Self {
        let q = error.clamp(0.003, 0.36) / 3.;
        Self { add: q, drop: q, sub: q, copy: 0., first: 0.5 }
    }

    pub fn kernel(self, alphabet: usize) -> Channel {
        let k = alphabet.max(2) as f64;
        // A pair may be a duplicate, a match with an independent
        // neighbor on either side, or (rarely) two random bytes.
        let background = self.add * 0.01;
        let directed = (self.add - background) * (1. - self.copy);
        Channel {
            drop: self.drop,
            same: 1. - self.add - self.drop - self.sub,
            sub: self.sub / (k - 1.),
            left: directed * self.first / k,
            right: directed * (1. - self.first) / k,
            both: (self.add - background) * self.copy,
            noise: background / (k * k),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Channel {
    pub drop: f64,
    same: f64,
    sub: f64,
    left: f64,
    right: f64,
    both: f64,
    noise: f64,
}

impl Channel {
    pub fn single(self, byte: u8, observed: u8) -> f64 {
        if byte == observed { self.same } else { self.sub }
    }

    pub fn pair(self, byte: u8, a: u8, b: u8) -> f64 {
        let left = if byte == a { self.left } else { 0. };
        let right = if byte == b { self.right } else { 0. };
        self.noise + left + right + if byte == a && byte == b { self.both } else { 0. }
    }

    // Separate the incomplete windows so each interior cell uses the same
    // three consecutive values. Never reassociate the row sums.
    fn advance(self, byte: u8, read: &[u8], lo: usize, prev: &[f64], row: &mut [f64]) {
        let left = 2usize.saturating_sub(lo).min(row.len());
        for (k, value) in row[..left].iter_mut().enumerate() {
            *value = prev[k + 2] * self.drop;
            if lo + k == 1 {
                *value += prev[k + 1] * self.single(byte, read[0]);
            }
        }
        if left < row.len() {
            let observed = read[lo + left - 2..].windows(2);
            for ((x, a), out) in prev[left..].windows(3).zip(observed).zip(&mut row[left..]) {
                *out = x[2] * self.drop
                    + x[1] * self.single(byte, a[1])
                    + x[0] * self.pair(byte, a[0], a[1]);
            }
        }
    }

    fn retreat(self, byte: u8, read: &[u8], lo: usize, after: &[f64], row: &mut [f64]) {
        let suffix = &read[lo..];
        let next = &after[lo..];
        let right = suffix.len().saturating_sub(1).min(row.len());
        let pairs = suffix.windows(2);
        for ((x, a), out) in next.windows(3).zip(pairs).zip(&mut row[..right]) {
            *out = self.drop * x[0]
                + self.single(byte, a[0]) * x[1]
                + self.pair(byte, a[0], a[1]) * x[2];
        }
        for j in right..row.len() {
            let mut v = self.drop * next[j];
            if j < suffix.len() {
                v += self.single(byte, suffix[j]) * next[j + 1];
            }
            row[j] = v;
        }
    }
}

#[derive(Default, Clone, Copy)]
pub(super) struct Counts {
    pub add: f64,
    pub drop: f64,
    pub sub: f64,
    pub total: f64,
    pub left: f64,
    pub right: f64,
    pub both: f64,
}

impl Counts {
    pub fn plus(&mut self, other: Self, weight: f64) {
        self.add += weight * other.add;
        self.drop += weight * other.drop;
        self.sub += weight * other.sub;
        self.total += weight * other.total;
        self.left += weight * other.left;
        self.right += weight * other.right;
        self.both += weight * other.both;
    }
}

pub(super) fn gain(offer: f64, current: f64) -> i64 {
    ((offer / current).clamp(1e-50, 1e50).ln() * UNIT).round() as i64
}

#[derive(Default)]
pub(super) struct Workspace {
    width: usize,
    starts: Vec<usize>,
    rows: Vec<f64>,
    scales: Vec<f64>,
    later: Vec<f64>,
    here: Vec<f64>,
    // A worker saves one update per position in the same reverse order.
    pending: Option<Vec<(Counts, f64)>>,
}

fn usable(mass: f64) -> bool {
    mass >= 1e-240 && mass.is_finite()
}

impl Workspace {
    pub fn defer(&mut self, len: usize) -> Result<()> {
        let events = self.pending.get_or_insert_with(Vec::new);
        events.clear();
        events.try_reserve_exact(len).map_err(|_| super::InputTooLong)
    }

    pub fn replay(&mut self, amounts: &mut Counts) {
        let events = self.pending.as_mut().unwrap();
        for &(count, weight) in events.iter() {
            amounts.plus(count, weight);
        }
        events.clear();
    }

    fn forward<const KEEP: bool>(
        &mut self,
        w: &[u8],
        read: &[u8],
        radius: usize,
        ch: Channel,
    ) -> Result<Option<f64>> {
        let (m, n) = (w.len(), read.len());
        if n > 2 * m {
            return Ok(None);
        }
        let width = (n + 1).min(2 * radius + 1);
        self.width = width;
        // The band slides by 0..=2 places. Two zeros on either
        // side make every predecessor slice contiguous.
        let stride = width + 4;
        reset(&mut self.starts, m + 1, 0)?;
        reset(&mut self.scales, m + 1, 1.)?;
        // Edit scoring needs every prefix. Likelihood alone can use
        // two rows. Each step overwrites all interior cells, leaving
        // the two zero padding cells on each side intact.
        let rows = if KEEP { m + 1 } else { 2 };
        reset(&mut self.rows, rows * stride, 0.)?;
        for (i, start) in self.starts.iter_mut().enumerate() {
            let mid = i * n / m.max(1);
            *start = mid.saturating_sub(radius).min(n + 1 - width);
        }
        self.rows[2] = 1.;
        for (i, &byte) in w.iter().enumerate() {
            let lo = self.starts[i + 1];
            let shift = lo - self.starts[i];
            let start = if KEEP { i * stride } else { 0 };
            let (a, b) = self.rows[start..].split_at_mut(stride);
            let (previous, rest) = if KEEP || i % 2 == 0 { (a, b) } else { (b, a) };
            let prev = &previous[shift..];
            let row = &mut rest[2..][..width];
            ch.advance(byte, read, lo, prev, row);
            let z: f64 = row.iter().sum();
            if !usable(z) {
                return Ok(None);
            }
            let inv = 1. / z;
            for value in row {
                *value *= inv;
            }
            self.scales[i + 1] = z;
        }
        let last = if KEEP { m } else { m % 2 };
        let end = self.rows[last * stride + width + 1];
        if !usable(end) {
            return Ok(None);
        }
        Ok(Some(self.scales.iter().map(|x| x.ln()).sum::<f64>() + end.ln()))
    }

    pub fn likelihood(
        &mut self,
        w: &[u8],
        r: &[u8],
        radius: usize,
        ch: Channel,
    ) -> Result<Option<f64>> {
        self.forward::<false>(w, r, radius, ch)
    }

    fn row(&self, i: usize) -> &[f64] {
        &self.rows[i * (self.width + 4) + 2..][..self.width]
    }

    fn join(&self, i: usize, suffix: &[f64]) -> f64 {
        self.row(i).iter().zip(&suffix[self.starts[i]..]).map(|(a, b)| a * b).sum()
    }
}

// At a given draft cut, collect the contributions shared by all
// letters (0, 1 or 2 emitted) and the additional mass for each match.
// Lane 0 inserts before the suffix. Lane 1 replaces its first byte.
// Positions are still accumulated in order within each lane.
#[derive(Clone, Copy, Default)]
struct Matches {
    single: f64x2,
    first: f64x2,
    last: f64x2,
    both: f64x2,
}

impl Matches {
    fn emit(self, ch: Channel, [zero, one, two]: [f64x2; 3]) -> [f64; 2] {
        (zero * ch.drop
            + one * ch.sub
            + self.single * (ch.same - ch.sub)
            + two * ch.noise
            + self.first * ch.left
            + self.last * ch.right
            + self.both * ch.both)
            .to_array()
    }
}

#[derive(Clone, Copy)]
pub(super) struct CopyChange {
    pub pos: usize,
    pub span: usize,
    pub active: usize,
    pub gain: i64,
}

pub(super) struct Scores {
    pub changes: Vec<i64>,
    pub letters: Vec<u8>,
    pub pitch: usize,
    pub amounts: Counts,
    pub copies: Vec<CopyChange>,
    pub log: f64,
}

impl Scores {
    pub fn new(w: &[u8], letters: &[u8], copies: Vec<CopyChange>) -> Result<Self> {
        let pitch = 1 + letters.len() * 2;
        Ok(Self {
            changes: filled((w.len() + 1) * pitch, 0)?,
            letters: copy(letters)?,
            pitch,
            amounts: Counts::default(),
            copies,
            log: 0.,
        })
    }

    pub fn observe(
        &mut self,
        w: &[u8],
        read: &[u8],
        radius: usize,
        ch: Channel,
        weights: &[f64],
        work: &mut Workspace,
    ) -> Result<bool> {
        let Some(log) = work.forward::<true>(w, read, radius, ch)? else { return Ok(false) };
        self.log += log;
        let (m, n) = (w.len(), read.len());
        let mut after = std::mem::take(&mut work.later);
        let mut here = std::mem::take(&mut work.here);
        reset(&mut after, n + 3, 0.)?;
        reset(&mut here, n + 3, 0.)?;
        here[n] = 1.;
        let mut bins = [Matches::default(); 256];
        let mut remaining = self.copies.len();
        for i in (0..=m).rev() {
            let lo = work.starts[i];
            let hi = lo + work.width;
            if i < m {
                if i + 2 <= m {
                    let stale = work.starts[i + 2];
                    here[stale..stale + work.width].fill(0.);
                }
                ch.retreat(w[i], read, lo, &after, &mut here[lo..hi]);
            }
            // Sum both offers using the same prefix.
            let mut base = [f64x2::default(); 3];
            for (k, &prefix) in work.row(i).iter().enumerate() {
                let j = lo + k;
                let mass = |j: usize| f64x2::from([here[j], after[j]]) * prefix;
                base[0] += mass(j);
                if j == n {
                    continue;
                }
                let a = read[j] as usize;
                let single = mass(j + 1);
                bins[a].single += single;
                base[1] += single;
                if j + 1 == n {
                    continue;
                }
                let b = read[j + 1] as usize;
                let pair = mass(j + 2);
                base[2] += pair;
                bins[a].first += pair;
                bins[b].last += pair;
                if a == b {
                    bins[a].both += pair;
                }
            }
            let [z, shorter] = base[0].to_array();
            if !usable(z) {
                return Ok(false);
            }
            let row = &mut self.changes[i * self.pitch..][..self.pitch];
            if i < m {
                row[0] += gain(shorter, z);
                // Only the replacement lane contributes to rate estimates.
                let x = bins[w[i] as usize];
                let left = x.first.to_array()[1] * ch.left;
                let right = x.last.to_array()[1] * ch.right;
                let both = x.both.to_array()[1] * ch.both;
                let count = Counts {
                    total: z,
                    left,
                    right,
                    both,
                    add: ch.noise * base[2].to_array()[1] + left + right + both,
                    drop: shorter * ch.drop,
                    sub: (base[1].to_array()[1] - x.single.to_array()[1]).max(0.) * ch.sub,
                };
                let weight = weights[i] / z;
                if let Some(events) = &mut work.pending {
                    // defer reserved space for all m positions.
                    events.push((count, weight));
                } else {
                    self.amounts.plus(count, weight);
                }
            }
            // Letters include every read byte. Clearing just those
            // entries avoids initializing 256 counters at every cut.
            for (k, &letter) in self.letters.iter().enumerate() {
                let [insert, replace] = std::mem::take(&mut bins[letter as usize]).emit(ch, base);
                row[2 * k + 1] += gain(insert, z);
                if i < m {
                    row[2 * k + 2] += gain(replace, z);
                }
            }
            // Join to the opposite end of a repeated piece. Undo the
            // intervening row normalizations for a removal or duplication.
            while remaining > 0 && self.copies[remaining - 1].active == i {
                remaining -= 1;
                let edit = &mut self.copies[remaining];
                let end = edit.pos + edit.span;
                let ratio = work.scales[edit.pos + 1..=end].iter().product::<f64>();
                if ratio < 1e-190 || !ratio.is_finite() {
                    return Ok(false);
                }
                let offer = if i == edit.pos {
                    ratio * work.join(end, &here)
                } else {
                    work.join(edit.pos, &here) / ratio
                };
                edit.gain += gain(offer, z);
            }
            let high = here[lo..hi].iter().copied().fold(0., f64::max);
            if !usable(high) {
                return Ok(false);
            }
            let inv = 1. / high;
            for value in &mut here[lo..hi] {
                *value *= inv;
            }
            std::mem::swap(&mut after, &mut here);
        }
        debug_assert_eq!(remaining, 0);
        work.later = after;
        work.here = here;
        Ok(true)
    }

    pub fn offers<'a>(&'a self, w: &'a [u8], minimum: i64) -> Result<Vec<changes::Change<'a>>> {
        let mut edits = changes::single(w, &self.letters, &self.changes, minimum)?;
        for edit in self.copies.iter().filter(|e| e.gain > minimum) {
            let (i, n) = (edit.pos, edit.span);
            let (take, give) = if i == edit.active { (0, &w[i..i + n]) } else { (n, &[][..]) };
            push(&mut edits, (Reverse(edit.gain), i, take, give))?;
        }
        Ok(edits)
    }
}

#[cfg(test)]
mod tests;
