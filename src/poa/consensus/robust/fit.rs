//! Alternate between a draft edit pass and fitting insertion, deletion
//! and substitution rates. Repetitive contexts carry little information
//! about those rates. They can still contribute evidence about length.

use super::emission::{CopyChange, Counts, Rates, Scores, UNIT};
use super::{Reads, Result, alphabet, buffer, changes, copy, distance, filled, period, push, total};
use std::cmp::Reverse;

mod observations;
pub(super) use observations::Observations;

pub(super) struct Fit {
    pub word: Vec<u8>,
    pub rates: Rates,
    pub radius: usize,
    pub density: f64,
    pub workers: super::Workers,
}

impl Fit {
    pub fn duplicate(&self) -> Result<Self> {
        Ok(Self { word: copy(&self.word)?, ..*self })
    }
}

pub(super) fn threshold(log: f64) -> i64 {
    (log * UNIT).round() as i64
}

// Distinct three-byte words in a moving 35-byte window. This model
// only runs at alphabet size ≤ 8, so 729 counters suffice.
pub(super) fn information(w: &[u8]) -> Result<Vec<f64>> {
    if w.len() < 20 {
        return filled(w.len(), 1.);
    }
    let mut ids = [0; 256];
    let mut next = 1;
    for &b in w {
        if ids[b as usize] == 0 {
            ids[b as usize] = next;
            next += 1;
        }
    }
    let at =
        |i: usize| ids[w[i] as usize] + next * (ids[w[i + 1] as usize] + next * ids[w[i + 2] as usize]);
    let mut counts = [0u8; 729];
    let mut distinct = 0;
    let mut weights = buffer(w.len())?;
    let (mut start, mut end) = (0, 0);
    for i in 0..w.len() {
        while end < (i + 18).min(w.len()) - 2 {
            let k = at(end);
            distinct += usize::from(counts[k] == 0);
            counts[k] += 1;
            end += 1;
        }
        while start < i.saturating_sub(17) {
            let k = at(start);
            counts[k] -= 1;
            distinct -= usize::from(counts[k] == 0);
            start += 1;
        }
        let diversity = distinct as f64 / (end - start) as f64;
        let x = ((diversity - 0.43) * 3.5).clamp(0., 1.);
        weights.push(0.01 + 0.99 * x * x);
    }
    Ok(weights)
}

#[derive(Clone, Copy, Eq, PartialEq)]
pub(super) enum Shrink {
    Standard,
    Free,
    Soft,
    Prior,
}

// Add six pseudo-observations. Limit total noise. Shrink net
// length drift when the two rates are hard to distinguish.
pub(super) fn update(t: Rates, data: Counts, symmetric: bool, prior: Shrink) -> Rates {
    if data.total < 1. {
        return t;
    }
    let n = data.total + 6.;
    let mut add = (data.add + 0.3) / n;
    let mut drop = (data.drop + 0.3) / n;
    let sub = (data.sub + 0.6) / n;
    let shrink = (0.55 / (add + drop + sub)).min(1.);
    add = (add * shrink).max(0.0003);
    drop = (drop * shrink).max(0.0003);
    let sub = (sub * shrink).max(0.0003);
    let copy = ((data.both + 0.6) / (data.both + data.left + data.right + 6.)).clamp(0.015, 0.80);
    let first = ((data.left + 2.) / (data.left + data.right + 4.)).clamp(0.03, 0.97);
    let h = add + drop;
    let d = add - drop;
    match prior {
        Shrink::Standard => {
            let scale = if symmetric { 9. } else { 0.7 };
            if d.abs() < (scale * h / n).sqrt() {
                add = h * 0.5;
                drop = add;
            }
        }
        Shrink::Free => {}
        Shrink::Soft | Shrink::Prior => {
            let z2 = d * d * n / h;
            let weight =
                if prior == Shrink::Soft { z2 / (z2 + 2.) } else { 1. / (1. + ((7. - z2) * 0.5).exp()) };
            let drift = if z2 < 0.7 { 0. } else { d * weight };
            add = (h + drift) * 0.5;
            drop = (h - drift) * 0.5;
        }
    }
    Rates { add, drop, sub, copy, first }
}

#[derive(Clone, Copy)]
pub(super) struct Tract {
    pub start: usize,
    pub end: usize,
    pub period: usize,
}

// Retain a shorter repeat only when more than half is new.
pub(super) fn tracts(w: &[u8]) -> Result<Vec<Tract>> {
    let mut all = Vec::new();
    for p in 1..=14.min(w.len() / 3) {
        let minimum = (3 * p).max(if p == 1 { 5 } else { 16 });
        let mut j = 0;
        while j + p < w.len() {
            let start = j;
            while j + p < w.len() && w[j] == w[j + p] {
                j += 1;
            }
            if j + p - start >= minimum {
                push(&mut all, Tract { start, end: j + p, period: p })?;
            }
            j += 1;
        }
    }
    all.sort_unstable_by_key(|r| (Reverse(r.end - r.start), r.period, r.start));
    let mut used = filled(w.len(), false)?;
    all.retain(|r| {
        let span = &mut used[r.start..r.end];
        if span.iter().filter(|&&b| b).count() * 2 >= span.len() {
            return false;
        }
        span.fill(true);
        true
    });
    Ok(all)
}

pub(super) fn proposals(regions: &[Tract], radius: usize) -> Result<Vec<CopyChange>> {
    let mut changes = Vec::new();
    for r in regions {
        let n = r.end - r.start;
        for span in (r.period..=radius.min(n / 2)).step_by(r.period) {
            if span == 1 {
                continue;
            }
            let pos = r.start + (n - span) / 2;
            for active in [pos, pos + span] {
                push(&mut changes, CopyChange { pos, span, active, gain: 0 })?;
            }
        }
    }
    changes.sort_unstable_by_key(|e| (e.active, e.span, e.pos));
    Ok(changes)
}

pub(super) fn apply(
    w: &[u8],
    scores: &Scores,
    spacing: usize,
    penalty: f64,
    regions: &[Tract],
) -> Result<Option<Vec<u8>>> {
    let edits = scores.offers(w, threshold(penalty))?;
    changes::batch(w, edits, spacing, |pos, take, give| {
        let (mut lo, mut hi) = (pos, pos + take);
        if take != give {
            for r in regions {
                if (r.start..r.end).contains(&pos) {
                    lo = lo.min(r.start);
                    hi = hi.max(r.end);
                }
            }
        }
        (lo, hi)
    })
}

// A read with above-average distance can get its own error multiplier,
// but only when the variation between reads warrants it.
pub(super) fn intensity(w: &[u8], reads: &[impl AsRef<[u8]>]) -> Result<Vec<f64>> {
    let n = reads.len() as f64;
    let mut costs = buffer(reads.len())?;
    for r in reads {
        costs.push(distance(r.as_ref(), w)? as f64);
    }
    let mean = costs.iter().sum::<f64>() / n;
    let var = costs.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.).max(1.);
    let shrink = (1. - mean.max(1.) / var.max(1.)).clamp(0., 0.9);
    for x in &mut costs {
        *x = (1. + shrink * (*x / mean.max(1.) - 1.)).clamp(0.25, 3.);
    }
    Ok(costs)
}

pub(super) fn individual(mut rates: Rates, scale: f64) -> Rates {
    let s = scale.min(0.6 / (rates.drop + rates.add + rates.sub));
    rates.add *= s;
    rates.drop *= s;
    rates.sub *= s;
    rates
}

pub(super) fn estimate(
    old: &[u8],
    reads: &Reads,
    sparse: bool,
    prior: Shrink,
    workers: super::Workers,
) -> Result<Option<Fit>> {
    if old.is_empty() {
        return Ok(None);
    }
    let mean = total(old, reads)? as f64 / reads.len() as f64;
    let mut rates = Rates::balanced((1.1 * mean / old.len() as f64).clamp(0.003, 0.4));
    rates.copy = 0.12;
    let radius = 19.min(5 + (mean * 1.25).sqrt() as usize);
    let letters = alphabet(reads)?;
    let mut work = Observations::default();
    let mut visited = buffer(10)?;
    let mut state = Fit { word: copy(old)?, rates, radius, density: 0., workers };
    for step in 0..10 {
        let w = &state.word;
        if w.is_empty() {
            return Ok(None);
        }
        let weights = if sparse { filled(w.len(), 1.)? } else { information(w)? };
        let mut regions = tracts(w)?;
        regions.retain(|t| t.period == 1 && t.end - t.start <= 42);
        let mut votes = Scores::new(w, &letters, proposals(&regions, radius)?)?;
        let scales = intensity(w, reads)?;
        if !work.observe(&mut votes, &state, reads, &scales, radius, &weights)? {
            return Ok(None);
        }
        state.density = weights.iter().sum::<f64>() / w.len() as f64;
        let mut q = update(state.rates, votes.amounts, true, prior);
        if !sparse && step >= 1 {
            if q.add == q.drop && q.copy < 0.16 {
                q.copy = 0.;
                let sigma = ((q.add + q.sub) / votes.amounts.total.max(1.)).sqrt();
                if (q.add - q.sub).abs() <= 2.5 * sigma {
                    q = Rates::balanced(q.add + q.drop + q.sub);
                }
            }
            period::prior(w, &mut votes)?;
        }
        state.rates = q;
        if let Some(next) = apply(w, &votes, if sparse { 7 } else { 14 }, 0., &regions)? {
            if visited.contains(&next) {
                break;
            }
            visited.push(std::mem::replace(&mut state.word, next));
        } else if step >= 2 {
            break;
        }
    }
    Ok(Some(state))
}
