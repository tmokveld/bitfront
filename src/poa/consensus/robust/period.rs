//! Compare lengths across a whole repeat, including separated segments
//! of the same motif. Local single-letter edits alone can miss a copy.

use super::emission::{Rates, Scores, Workspace};
use super::fit::{Fit, threshold};
use super::{Reads, Result, alphabet, buffer, collect, copy, fit, push};
use std::cmp::Reverse;

// Borrow a length preference from other runs in this word. Require
// several well-represented modes and omit the target from its own bin.
pub(super) fn prior(w: &[u8], scores: &mut Scores) -> Result<()> {
    let mut freq = [0usize; 65];
    let mut runs = Vec::new();
    let mut i = 0;
    while i < w.len() {
        let mut j = i + 1;
        while j < w.len() && w[j] == w[i] {
            j += 1;
        }
        let n = j - i;
        if (3..freq.len()).contains(&n)
            && i >= 2
            && w[i - 1] == w[i - 2]
            && j + 1 < w.len()
            && w[j] == w[j + 1]
        {
            freq[n] += 1;
            push(&mut runs, (i, n))?;
        }
        i = j;
    }
    let isolated: usize = (4..freq.len() - 1)
        .filter(|&j| freq[j] >= 4 && freq[j] >= 2 * (freq[j - 1] + freq[j + 1]))
        .map(|j| freq[j])
        .sum();
    if runs.len() < 16
        || runs.iter().map(|q| q.1).sum::<usize>() * 3 < w.len()
        || freq.iter().filter(|&&n| n >= 3).count() < 2
        || isolated * 3 < runs.len()
    {
        return Ok(());
    }
    for (i, n) in runs {
        let adjust = |k| {
            if !(3..freq.len()).contains(&k) || k == n {
                return 0;
            }
            let ratio = (freq[k] as f64 + 0.06) / ((freq[n] - 1) as f64 + 0.06);
            threshold(ratio.ln().clamp(-5., 5.))
        };
        let at = i * scores.pitch;
        let index = scores.letters.iter().position(|&b| b == w[i]).unwrap();
        scores.changes[at] += adjust(n - 1);
        scores.changes[at + 1 + 2 * index] += adjust(n + 1);
        for e in &mut scores.copies {
            if e.pos >= i && e.pos + e.span <= i + n {
                e.gain += adjust(if e.active == e.pos { n + e.span } else { n - e.span });
            }
        }
    }
    Ok(())
}

pub(super) struct Region {
    pub left: usize,
    pub right: usize,
    pub phase: usize,
    pub covered: usize,
    pub motif: Vec<u8>,
}

// A full extra copy occurs in every tract. Its smallest rotation is
// already a borrowed slice of the draft.
pub(super) fn strongest(w: &[u8]) -> Result<Option<Region>> {
    let mut spans = Vec::new();
    for s in fit::tracts(w)? {
        let n = s.end - s.start;
        let p = s.period;
        if n < 12 || p == 1 && n < 38 {
            continue;
        }
        let key = w[s.start..s.start + 2 * p - 1].windows(p).min().unwrap();
        push(&mut spans, (key, s.start, s.end))?;
    }
    spans.sort_unstable();
    let mut it = spans.into_iter().peekable();
    let mut best = None;
    while let Some((key, left, mut right)) = it.next() {
        let mut covered = right - left;
        while let Some((_, a, b)) = it.next_if(|&(k, i, _)| k == key && i <= right + 36) {
            if b > right {
                covered += b - right.max(a);
                right = b;
            }
        }
        let p = key.len();
        let score = (covered, Reverse(left), Reverse(p));
        if right - left >= 64
            && 5 * covered >= 4 * (right - left)
            && best.is_none_or(|(rank, _)| score >= rank)
        {
            best = Some((score, right));
        }
    }
    let ((covered, Reverse(left), Reverse(p)), right) = require!(best);
    let motif = copy(&w[left..left + p])?;
    let phase = require!((0..p).find(|&k| (0..p).all(|j| w[right - p + j] == motif[(k + j) % p])));
    Ok(Some(Region { left, right, phase, covered, motif }))
}

impl Region {
    pub fn length(&self) -> usize {
        self.right - self.left
    }

    pub fn rewrite(&self, w: &[u8], length: usize) -> Result<Vec<u8>> {
        let len = w.len() - self.length() + length;
        super::limit(len, super::MAX_WORK, "bytes in a repeat hypothesis")?;
        let mut out = buffer(len)?;
        out.extend_from_slice(&w[..self.left]);
        for i in 0..length {
            out.push(self.motif[i % self.motif.len()]);
        }
        out.extend_from_slice(&w[self.right..]);
        Ok(out)
    }

    // Probe around both the observed length and the model's estimate.
    // Preserve the phase of the right flank.
    pub fn lengths(&self, expected: f64) -> Result<Vec<usize>> {
        let (n, p) = (self.length(), self.motif.len());
        let center = expected.clamp((n / 2) as f64, (3 * n / 2) as f64);
        let k = ((center - self.phase as f64) / p as f64).round() as usize;
        let range = (12 / p).clamp(2, 6);
        let closest = (n - self.phase + p / 2) / p;
        let mut lengths = buffer(16)?;
        for j in (k.saturating_sub(range)..=k + range).chain([
            closest.saturating_sub(1),
            closest,
            closest + 1,
        ]) {
            lengths.push(self.phase + j * p);
        }
        lengths.sort_unstable();
        lengths.dedup();
        Ok(lengths)
    }
}

pub(super) fn likelihood(
    w: &[u8],
    reads: &Reads,
    h: usize,
    rates: Rates,
    workers: super::Workers,
) -> Result<Option<f64>> {
    let ch = rates.kernel(alphabet(reads)?.len());
    let n = workers.count(w.len(), reads.len(), 0, h);
    if n > 1 {
        // Score read slices independently. Keep both error handling
        // and accumulation in the original order, down to each read.
        use rayon::prelude::*;
        let mut logs = super::filled(reads.len(), Ok(None))?;
        let width = reads.len().div_ceil(n);
        logs.par_chunks_mut(width).zip(reads.par_chunks(width)).for_each(|(s, chunk)| {
            let mut work = Workspace::default();
            for (output, r) in s.iter_mut().zip(chunk) {
                *output = work.likelihood(w, r, h, ch);
                if !matches!(output, Ok(Some(_))) {
                    break;
                }
            }
        });
        let mut score = 0.;
        for log in logs {
            score += require!(log?);
        }
        return Ok(Some(score));
    }
    let mut work = Workspace::default();
    let mut score = 0.;
    for r in reads {
        score += require!(work.likelihood(w, r, h, ch)?);
    }
    Ok(Some(score))
}

pub(super) fn improve(state: &mut Fit, reads: &Reads, penalty: f64) -> Result<Option<i64>> {
    let base = &state.word;
    let Some(r) = strongest(base)? else { return Ok(Some(0)) };
    let mut lengths = collect(reads.iter().map(Vec::len))?;
    lengths.sort_unstable();
    let trim = lengths.len() / 12;
    let middle = &lengths[trim..lengths.len() - trim];
    let mean = middle.iter().sum::<usize>() as f64 / middle.len() as f64;
    let expected =
        mean / (1. + state.rates.add - state.rates.drop) - (base.len() - r.length()) as f64;
    let h = state.radius + 6;
    let rates = state.rates;
    let workers = state.workers;
    compare(&mut state.word, &r, expected, penalty, |w| likelihood(w, reads, h, rates, workers))
}

pub(super) fn compare(
    base: &mut Vec<u8>,
    r: &Region,
    expected: f64,
    penalty: f64,
    mut score: impl FnMut(&[u8]) -> Result<Option<f64>>,
) -> Result<Option<i64>> {
    let current = require!(score(base)?);
    let mut best = None;
    for length in r.lengths(expected)? {
        let w = r.rewrite(base, length)?;
        if w == *base {
            continue;
        }
        let Some(score) = score(&w)? else { continue };
        let gain = threshold(score - current - penalty);
        let key = (gain, Reverse(length.abs_diff(r.length())), Reverse(length));
        if gain > 0 && best.as_ref().is_none_or(|(k, _)| key > *k) {
            best = Some((key, w));
        }
    }
    if let Some(((gain, _, _), word)) = best {
        *base = word;
        return Ok(Some(gain));
    }
    Ok(Some(0))
}
