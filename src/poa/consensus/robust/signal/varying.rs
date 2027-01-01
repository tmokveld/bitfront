//! Reads can drift in opposite directions. Share weak evidence
//! within each direction while retaining separate per-read rates.

use super::super::emission::{Counts, Rates, Scores, Workspace};
use super::super::{
    Consensus, Estimate, Graph, Reads, Result, alphabet, buffer, copy, distance, filled, fit, period,
};

fn update(rates: &mut [Rates], counts: &[Counts]) {
    let mut groups = [Counts::default(); 2];
    for &c in counts {
        groups[usize::from(c.add > c.drop)].plus(c, 1.);
    }
    for (&c, p) in counts.iter().zip(rates) {
        let group = groups[usize::from(c.add > c.drop)];
        let mut local = c;
        local.plus(group, 0.45 * c.total / group.total.max(1.));
        *p = fit::update(*p, local, false, fit::Shrink::Standard);
        let average = fit::update(*p, group, false, fit::Shrink::Standard);
        p.copy = average.copy;
        if c.add < 8. {
            p.first = average.first;
        }
    }
}

pub(super) fn estimate(g: &Graph, cap: &Consensus, reads: &Reads) -> Result<Option<Estimate>> {
    let letters = alphabet(reads)?;
    if letters.len() < 2 {
        return Ok(None);
    }
    let mut w = copy(&cap.sequence)?;
    let mut rates = buffer(reads.len())?;
    let mut sum = 0;
    for r in reads {
        let m = w.len() as f64;
        let d = distance(&w, r)?;
        sum += d;
        let drift = w.len().abs_diff(r.len());
        let mut p = Rates::balanced(((d - drift) as f64 * 1.3 / m).max(0.012));
        let bias = (drift as f64 / m).min(0.44);
        if w.len() < r.len() {
            p.add += bias;
        } else {
            p.drop += bias;
        }
        p.copy = 0.18;
        rates.push(fit::individual(p, 1.));
    }
    let mean = sum as f64 / reads.len() as f64;
    let h = (9 + (mean * 1.8).sqrt() as usize).min(39);
    let mut work = Workspace::default();
    let mut visited = buffer(10)?;
    let mut totals = filled(reads.len(), Counts::default())?;
    for step in 0..10 {
        if w.is_empty() || w.len() > 3072 {
            return Ok(None);
        }
        let mut weights = fit::information(&w)?;
        if weights.iter().sum::<f64>() / (w.len() as f64) < 0.08 {
            weights.fill(1.);
        }
        let mut spans = fit::tracts(&w)?;
        spans.retain(|t| t.period == 1 && t.end - t.start <= 42);
        let mut votes = Scores::new(&w, &letters, fit::proposals(&spans, h)?)?;
        for ((r, p), c) in reads.iter().zip(&rates).zip(&mut totals) {
            if !votes.observe(&w, r, h, p.kernel(letters.len()), &weights, &mut work)? {
                return Ok(None);
            }
            *c = std::mem::take(&mut votes.amounts);
        }
        update(&mut rates, &totals);
        if step >= 1 {
            period::prior(&w, &mut votes)?;
        }
        if let Some(next) = fit::apply(&w, &votes, 10, 0.65, &spans)? {
            if visited.contains(&next) {
                break;
            }
            visited.push(std::mem::replace(&mut w, next));
        } else if step >= 2 {
            break;
        }
    }
    if let Some(unit) = period::strongest(&w)? {
        let predicted =
            reads.iter().zip(&rates).map(|(r, p)| r.len() as f64 / (1. + p.add - p.drop)).sum::<f64>()
                / reads.len() as f64;
        let expected = predicted - (w.len() - unit.length()) as f64;
        period::compare(&mut w, &unit, expected, 0., |v| {
            let mut score = 0.;
            for (r, p) in reads.iter().zip(&rates) {
                score += require!(work.likelihood(v, r, h + 5, p.kernel(letters.len()))?);
            }
            Ok(Some(score))
        })?;
    }
    Ok(Some(Estimate::projected(g, w, cap, cap)?))
}
