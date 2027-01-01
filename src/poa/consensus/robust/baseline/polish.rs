//! Refine a single draft. At a draft boundary, sum over alignments
//! arriving there before any read-only insertions. The backward rows
//! give the weights of possible continuations. The band and the edit
//! batch are heuristic choices. No likelihood is reported to the user.

use super::super::{
    MAX_LENGTH, Reads, Result, alphabet, buffer, changes, collect, filled, join, limit, pileup,
    push, reset, total,
};
use std::cmp::Reverse;

mod groups;

#[derive(Clone, Copy)]
struct Weights {
    same: f64,
    other: f64,
    skip: f64,
    extra: f64,
}

impl Weights {
    fn fit(w: &[u8], reads: &Reads, size: usize) -> Result<Self> {
        let volume = reads.len() * w.len().max(1);
        let rate = (total(w, reads)? as f64 / volume as f64).clamp(0.004, 0.30);
        let size = size.max(2) as f64;
        let gap = rate / 3.;
        let base = 1. - gap;
        Ok(Self {
            same: base * (1. - 2. * gap),
            other: base * gap / (size - 1.),
            skip: base * gap,
            extra: gap / size,
        })
    }

    fn emit(self, a: u8, b: u8) -> f64 {
        if a == b { self.same } else { self.other }
    }
}

#[derive(Default)]
struct Row {
    start: usize,
    left: usize,
    right: usize,
    scale: f64,
}

#[derive(Default)]
struct Forward {
    rows: Vec<Row>,
    values: Vec<f64>,
}

impl Forward {
    fn row(&self, i: usize) -> &[f64] {
        let r = &self.rows[i];
        &self.values[r.start..=r.start + r.right - r.left]
    }

    fn dot(&self, i: usize, back: &[f64], lo: usize, hi: usize) -> f64 {
        let r = &self.rows[i];
        let start = lo.max(r.left);
        let end = hi.min(r.right);
        (start..=end).map(|j| self.values[r.start + j - r.left] * back[j]).sum()
    }

    fn fill(&mut self, w: &[u8], r: &[u8], radius: usize, t: Weights) -> Result<bool> {
        let (m, n) = (w.len(), r.len());
        self.rows.clear();
        self.rows.try_reserve_exact(m + 1).map_err(|_| super::super::InputTooLong)?;
        let mut size = 0;
        for i in 0..=m {
            let center = i * n / m.max(1);
            let left = center.saturating_sub(radius);
            let right = (center + radius).min(n);
            self.rows.push(Row { start: size, left, right, scale: 1. });
            size += right - left + 1;
        }
        reset(&mut self.values, size, 0.)?;
        self.values[0] = 1.;
        for (i, &byte) in w.iter().enumerate() {
            let prev = &self.rows[i];
            let row = &self.rows[i + 1];
            let (past, next) = self.values.split_at_mut(row.start);
            let out = &mut next[..=row.right - row.left];
            let mut carry = 0.;
            for (j, &x) in (prev.left..=prev.right).zip(&past[prev.start..]) {
                carry = x + t.extra * carry;
                if j >= row.left {
                    out[j - row.left] += t.skip * carry;
                }
                if j + 1 >= row.left && j < row.right {
                    out[j + 1 - row.left] += carry * t.emit(byte, r[j]);
                }
            }
            let sum = out.iter().sum::<f64>();
            if sum <= 0. || !sum.is_finite() {
                return Ok(false);
            }
            let factor = 1. / sum;
            for x in out {
                *x *= factor;
            }
            self.rows[i + 1].scale = sum;
        }
        Ok(true)
    }
}

fn gain(offer: f64, current: f64) -> i64 {
    ((offer / current).clamp(1e-60, 1e60).ln() * 1024.).round() as i64
}

#[derive(Default)]
struct Pass {
    forward: Forward,
    now: Vec<f64>,
    next: Vec<f64>,
}

// A repeat has one offer for adding a copy at its start, one for
// removing the copy ending at its next boundary.
#[derive(Default, Clone, Copy)]
struct Repeat {
    period: usize,
    longer: i64,
    shorter: i64,
}

const PERIOD: usize = 10;

fn repeats(w: &[u8]) -> Result<Vec<Vec<Repeat>>> {
    let mut sites = collect((0..=w.len()).map(|_| Vec::new()))?;
    for (i, site) in sites.iter_mut().enumerate() {
        for p in 2..=PERIOD.min((w.len() - i) / 4) {
            let span = 24.max(4 * p);
            if i + span > w.len() || i > 0 && w[i - 1] == w[i + p - 1] {
                continue;
            }
            if w[i..i + span - p] != w[i + p..i + span] {
                continue;
            }
            if (1..p).any(|h| p % h == 0 && w[i + h..i + p] == w[i..i + p - h]) {
                continue;
            }
            push(site, Repeat { period: p, ..Repeat::default() })?;
        }
    }
    Ok(sites)
}

enum Votes<'a> {
    Letters(&'a [u8], &'a mut [i64]),
    Copies(&'a mut [Vec<Repeat>]),
}

struct Sample<'a> {
    read: &'a [u8],
    first: usize,
    count: i64,
}

// A pass depends on the whole observation and a fixed draft, radius
// and model. Equal observations give the same decision and integer votes.
// Retain their first occurrence so a declined fit still stops in order.
fn counted(reads: &Reads) -> Result<Vec<Sample<'_>>> {
    let mut samples =
        collect(reads.iter().enumerate().map(|(first, read)| Sample { read, first, count: 1 }))?;
    samples.sort_unstable_by_key(|s| (s.read, s.first));
    samples.dedup_by(|next, first| {
        if next.read != first.read {
            return false;
        }
        first.count += 1;
        true
    });
    samples.sort_unstable_by_key(|s| s.first);
    Ok(samples)
}

impl Pass {
    fn observe(
        &mut self,
        w: &[u8],
        sample: &Sample<'_>,
        radius: usize,
        t: Weights,
        mut votes: Votes<'_>,
    ) -> Result<bool> {
        let r = sample.read;
        // Scale only after rounding. Each entry gets at most 512
        // contributions of magnitude at most 142,000.
        let weighted = |offer, current| gain(offer, current) * sample.count;
        let f = &mut self.forward;
        if !f.fill(w, r, radius, t)? {
            return Ok(false);
        }
        let n = r.len();
        let (mut now, mut after) = (&mut self.now, &mut self.next);
        reset(now, n + 2, 0.)?;
        reset(after, n + 2, 0.)?;
        let mut bins = [[0.; 2]; 256];
        for i in (0..=w.len()).rev() {
            let row = &f.rows[i];
            let (lo, hi) = (row.left, row.right);
            now[hi + 1] = 0.;
            if i == w.len() {
                now[n] = 1.;
                for j in (lo..n).rev() {
                    now[j] = t.extra * now[j + 1];
                }
            } else {
                for j in (lo..=hi).rev() {
                    let pair = if j < n { t.emit(w[i], r[j]) * after[j + 1] } else { 0. };
                    now[j] = t.extra * now[j + 1] + t.skip * after[j] + pair;
                }
            }
            match &mut votes {
                Votes::Copies(sites) => {
                    let ends_here =
                        (2..=i.min(PERIOD)).any(|p| sites[i - p].iter().any(|s| s.period == p));
                    if !sites[i].is_empty() || ends_here {
                        let z = f.dot(i, now, lo, hi);
                        if z <= 1e-250 || !z.is_finite() {
                            return Ok(false);
                        }
                        for site in &mut sites[i] {
                            let end = i + site.period;
                            let scale: f64 = f.rows[i + 1..=end].iter().map(|r| r.scale).product();
                            site.longer += weighted(f.dot(end, now, lo, hi) * scale, z);
                        }
                        for p in 2..=i.min(PERIOD) {
                            if let Some(site) = sites[i - p].iter_mut().find(|s| s.period == p) {
                                let scale: f64 =
                                    f.rows[i - p + 1..=i].iter().map(|r| r.scale).product();
                                site.shorter += weighted(f.dot(i - p, now, lo, hi) / scale, z);
                            }
                        }
                    }
                }
                Votes::Letters(letters, scores) => {
                    let pitch = 2 * letters.len() + 1;
                    let values = &mut scores[i * pitch..][..pitch];
                    let mut z = 0.;
                    let (mut carry, mut shorter) = (0., 0.);
                    let (mut left, mut right) = (0., 0.);
                    let (mut insert, mut replace) = (0., 0.);
                    for (j, &x) in (lo..=hi).zip(f.row(i)) {
                        carry = x + t.extra * carry;
                        z += x * now[j];
                        shorter += x * after[j];
                        left += carry * now[j];
                        right += carry * after[j];
                        if j < n {
                            let bucket = &mut bins[r[j] as usize];
                            let a = carry * now[j + 1];
                            let b = carry * after[j + 1];
                            bucket[0] += a;
                            bucket[1] += b;
                            insert += a;
                            replace += b;
                        }
                    }
                    if z <= 1e-250 || !z.is_finite() {
                        return Ok(false);
                    }
                    if i < w.len() {
                        values[0] += weighted(shorter, z);
                    }
                    for (k, &b) in letters.iter().enumerate() {
                        let [extra, change] = std::mem::take(&mut bins[b as usize]);
                        let add = t.skip * left + t.other * insert + (t.same - t.other) * extra;
                        values[2 * k + 1] += weighted(add, z);
                        if i < w.len() {
                            let sub =
                                t.skip * right + t.other * replace + (t.same - t.other) * change;
                            values[2 * k + 2] += weighted(sub, z);
                        }
                    }
                }
            }
            let inv = 1. / now[lo..=hi].iter().copied().fold(0., f64::max);
            for x in &mut now[lo..=hi] {
                *x *= inv;
            }
            std::mem::swap(&mut now, &mut after);
        }
        Ok(true)
    }
}

pub(super) fn refine(
    old: &[u8],
    reads: &Reads,
    radius: usize,
    workers: super::super::Workers,
) -> Result<Vec<u8>> {
    let letters = alphabet(reads)?;
    let mut word = pileup::step(old, reads)?;
    limit(word.len(), MAX_LENGTH, "bytes in the aligned draft")?;
    let weights = Weights::fit(&word, reads, letters.len())?;
    let mut passes = groups::Passes::default();
    let samples = counted(reads)?;
    for _ in 0..10 {
        if word.is_empty() {
            break;
        }
        let pitch = 2 * letters.len() + 1;
        let mut scores = filled(pitch * (word.len() + 1), 0)?;
        let votes = Votes::Letters(&letters, &mut scores);
        if !passes.observe(&word, &samples, radius, weights, workers, votes)? {
            break;
        }
        let edits = changes::single(&word, &letters, &scores, 0)?;
        let Some(next) = changes::batch(&word, edits, 24, |i, n, _| (i, i + n))? else { break };
        if next == word {
            break;
        }
        word = next;
    }

    // Change one whole period at a time, stopping at a repeated estimate.
    if word.len() < 24 {
        return Ok(word);
    }
    let mut seen = buffer(8)?;
    for _ in 0..8 {
        let mut sites = repeats(&word)?;
        if sites.iter().all(Vec::is_empty) {
            break;
        }
        let t = Weights::fit(&word, reads, letters.len())?;
        if !passes.observe(&word, &samples, radius, t, workers, Votes::Copies(&mut sites))? {
            return Ok(word);
        }
        let mut best = None;
        for (i, row) in sites.iter().enumerate() {
            for choice in row {
                for (gain, remove) in [(choice.shorter, true), (choice.longer, false)] {
                    let key = (Reverse(gain), i, remove, choice.period);
                    if gain > 0 && best.is_none_or(|k| k > key) {
                        best = Some(key);
                    }
                }
            }
        }
        let Some((_, i, remove, p)) = best else { break };
        let next = if remove {
            join(&[&word[..i], &word[i + p..]])?
        } else {
            join(&[&word[..i + p], &word[i..]])?
        };
        limit(next.len(), MAX_LENGTH, "bytes in the repeat draft")?;
        if seen.contains(&next) {
            break;
        }
        seen.push(std::mem::replace(&mut word, next));
    }
    Ok(word)
}

#[cfg(test)]
mod tests;
