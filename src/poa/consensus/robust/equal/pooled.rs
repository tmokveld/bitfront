//! Pool the periodic evidence across reads. For each resulting word,
//! refit directional drift at its own length before comparing scores.

use super::super::{
    Consensus, Estimate, Graph, Reads, Result, buffer, copy, distance,
    fit::{self, Fit},
    period, project,
    repeat::phase,
    signal::Gaps,
    splice,
};
use std::cmp::Reverse;

fn heal(w: &[u8], m: usize, motif: &[u8], bounds: &phase::Bounds) -> Result<Option<Vec<u8>>> {
    let n = bounds.right - bounds.left;
    let p = motif.len();
    if n < 64.max(5 * p) || 4 * n < w.len() || bounds.gain < 6. {
        return Ok(None);
    }
    let phase = (bounds.stop + p - bounds.start) % p;
    let size = require!(m.checked_sub(w.len() - n));
    if 2 * size < n || 2 * size > 3 * n {
        return Ok(None);
    }
    let keep = (size.saturating_sub(phase) + p / 2) / p * p + phase;
    let mut word = buffer(w.len() - n + keep)?;
    word.extend_from_slice(&w[..bounds.left]);
    for i in 0..keep {
        word.push(motif[(i + bounds.start) % p]);
    }
    word.extend_from_slice(&w[bounds.right..]);
    Ok(Some(word))
}

fn propose(set: &mut Vec<(Vec<u8>, i64)>, word: Vec<u8>, reads: &Reads, f: &Fit) -> Result<bool> {
    if set.iter().any(|v| v.0 == word) {
        return Ok(true);
    }
    let t = (reads[0].len() as f64 / word.len().max(1) as f64 - 1.).clamp(-0.47, 0.47);
    let mut p = f.rates;
    let h = (p.add + p.drop).max(t.abs() + 0.003);
    p.add = (h + t) * 0.5;
    p.drop = (h - t) * 0.5;
    let rates = fit::individual(p, 1.);
    let Some(log) = period::likelihood(&word, reads, (2 * f.radius + 4).min(44), rates, f.workers)?
    else {
        return Ok(false);
    };
    set.push((word, fit::threshold(log)));
    Ok(true)
}

pub(super) fn estimate(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    reads: &Reads,
    f: &Fit,
    gaps: Gaps,
    k: usize,
) -> Result<Option<Estimate>> {
    let w = &f.word;
    if w.is_empty() || w.len() > 3072 {
        return Ok(None);
    }
    let (n, m) = (reads.len(), reads[0].len());
    let mut set = buffer(5)?;
    if !propose(&mut set, copy(w)?, reads, f)? {
        return Ok(None);
    }
    let mut shift = None;
    let (mut copies, mut bonus, mut single) = (0, 0, false);
    if let Some((motif, score)) = phase::discover(reads, w, k, 2)?
        && score > 6. * n as f64
        && let Some(bounds) = phase::bounds(w, &motif, k, 0.10)
        && let Some(fixed) = heal(w, w.len(), &motif, &bounds)?
    {
        copies = distance(w, &fixed)?;
        single = motif.len() == 1;
        if !single {
            shift = phase::infer(&motif, reads, k)?;
        }
        if copies > 0 {
            let d = copies as f64;
            bonus = fit::threshold(d * ((w.len() as f64 / d).ln() + 1.));
        }
        if let Some(word) = heal(w, m, &motif, &bounds)? {
            propose(&mut set, word, reads, f)?;
        }
        propose(&mut set, fixed, reads, f)?;
        let expected = (m as f64 / (1. + f.rates.add - f.rates.drop)).round() as usize;
        for size in [Some(expected), shift.map(|v| v.0)].into_iter().flatten() {
            if let Some(word) = heal(w, size, &motif, &bounds)? {
                propose(&mut set, word, reads, f)?;
            }
        }
    }
    let high = 4 * gaps.edits() >= n * m;
    let remote = shift.is_some_and(|(size, ratio)| ratio > 0.33 && size.abs_diff(w.len()) * 6 > m);
    let free = n <= 7 && high && remote;
    let rank = |i: usize| {
        let (word, profile) = &set[i];
        let score = profile + if i == 0 { 0 } else { bonus };
        if let Some((len, ratio)) = shift
            && ratio > 0.20
        {
            let gap = word.len().abs_diff(len) as f64;
            if free && copies > 0 {
                return -fit::threshold(gap + f64::from(i == 0) * 4.);
            }
            if !free {
                return score - fit::threshold(gap * 0.75);
            }
        }
        score
    };
    let count = set.len();
    let best = (0..count).max_by_key(|&i| (rank(i), Reverse(i))).unwrap();
    let word = set.swap_remove(best).0;
    let far = word.len().abs_diff(m);
    let answer = project::nearest(g, &word)?;
    let v = Estimate::new(word, answer);
    let uncertain =
        n <= 6 && high && 4 * far > m && shift.is_none() && (n <= 4 || count > 1 || f.density < 0.65);
    if uncertain
        || n <= 4 && count == 1 && 3 * gaps.long >= gaps.edits() && far * 8 > m
        || count > 1
            && single
            && f.rates.add + f.rates.drop > 0.28
            && 10 * far > m
            && 20 * old.sequence.len().abs_diff(m) < m
    {
        return Ok(Some(splice::cut(g, v, old, cap, reads)?));
    }
    Ok(Some(v))
}
