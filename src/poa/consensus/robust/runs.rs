//! Regularize short runs when the observations show recurring lengths.
//! A substitution at the boundary of two runs changes both lengths.

use super::emission::{Rates, Scores, Workspace};
use super::fit::{Fit, threshold};
use super::{
    Consensus, Estimate, Graph, Reads, Result, alphabet, buffer, changes, copy, distance, duplicate,
    filled, fit, period, project, push,
};

mod law;

#[derive(Clone, Copy)]
pub(super) struct Run {
    pub first: usize,
    pub n: usize,
    pub c: u8,
}

pub(super) fn encode(w: &[u8]) -> Result<Vec<Run>> {
    let mut out = Vec::new();
    let mut first = 0;
    for part in w.chunk_by(|a, b| a == b) {
        push(&mut out, Run { first, n: part.len(), c: part[0] })?;
        first += part.len();
    }
    Ok(out)
}

pub(super) fn dispersed(w: &[u8]) -> bool {
    let mut counts = [0; 256];
    for part in w.chunk_by(|a, b| a == b) {
        if part.len() >= 6 {
            counts[part[0] as usize] += part.len();
        }
    }
    !w.is_empty() && 10 * (counts.iter().sum::<usize>() - counts.iter().max().unwrap()) >= w.len()
}

const BINS: usize = 66;
type Counts = [usize; BINS];

fn interior(runs: &[Run], i: usize) -> bool {
    i > 0
        && i + 1 < runs.len()
        && runs[i - 1].n >= 2
        && runs[i + 1].n >= 2
        && (2..BINS - 1).contains(&runs[i].n)
}

fn modes(len: usize, runs: &[Run]) -> Option<Counts> {
    let mut freq = [0; BINS];
    let (mut total, mut bytes) = (0, 0);
    for (i, r) in runs.iter().enumerate() {
        if interior(runs, i) {
            freq[r.n] += 1;
            total += 1;
            bytes += r.n;
        }
    }
    if total < 24 || bytes * 3 < len {
        return None;
    }
    let mut supported = 0;
    let mut distinct = 0;
    for k in 2..BINS - 1 {
        if freq[k] >= 4 && freq[k] > freq[k - 1] && freq[k] >= freq[k + 1] {
            supported += freq[k];
            distinct += 1;
        }
    }
    (3 * supported >= 2 * total && distinct >= 2).then_some(freq)
}

fn adjust(s: &mut Scores, runs: &[Run], freq: Counts) {
    let delta = |removed: &[usize], added: &[usize]| {
        let log = |&n: &usize| {
            let count = freq[n] - removed.iter().filter(|&&q| q == n).count();
            (0.04 + count as f64).ln()
        };
        let value = added.iter().map(log).sum::<f64>() - removed.iter().map(log).sum::<f64>();
        threshold((value * 6. / 5.).clamp(-12., 12.))
    };
    let letter = |c| s.letters.iter().position(|&k| c == k).unwrap();
    for (i, r) in runs.iter().enumerate() {
        if !interior(runs, i) {
            continue;
        }
        let at = r.first * s.pitch;
        let n = r.n;
        s.changes[at] += delta(&[n], &[n - 1]);
        s.changes[at + 1 + 2 * letter(r.c)] += delta(&[n], &[n + 1]);
        if interior(runs, i + 1) {
            let q = runs[i + 1];
            let m = q.n;
            s.changes[(q.first - 1) * s.pitch + 2 + 2 * letter(q.c)] += delta(&[n, m], &[n - 1, m + 1]);
            s.changes[q.first * s.pitch + 2 + 2 * letter(r.c)] += delta(&[n, m], &[n + 1, m - 1]);
        }
    }
}

// An unusually common local byte can explain a length difference.
// Exclude the byte being reconsidered from its own frequency.
fn local(w: &[u8], s: &mut Scores) {
    let mut counts = [0usize; 256];
    let (mut left, mut right) = (0, 0);
    for i in 0..=w.len() {
        while right < (i + 41).min(w.len()) {
            counts[w[right] as usize] += 1;
            right += 1;
        }
        while left + 40 < i {
            counts[w[left] as usize] -= 1;
            left += 1;
        }
        let old = w.get(i);
        if let Some(&b) = old {
            counts[b as usize] -= 1;
        }
        let n = right - left - usize::from(old.is_some());
        if n >= 24 && s.letters.iter().any(|&b| 100 * counts[b as usize] >= 64 * n) {
            let denom = (n + s.letters.len()) as f64;
            let mass = |b: u8| ((1 + counts[b as usize]) as f64 / denom).ln();
            let row = &mut s.changes[i * s.pitch..][..s.pitch];
            if let Some(&b) = old {
                row[0] -= threshold(mass(b));
            }
            for (k, &letter) in s.letters.iter().enumerate() {
                row[2 * k + 1] += threshold(mass(letter));
                if let Some(&b) = old {
                    row[2 * k + 2] += threshold(mass(letter) - mass(b));
                }
            }
        }
        if let Some(&b) = old {
            counts[b as usize] += 1;
        }
    }
}

fn scores(f: &Fit, reads: &Reads, extra: usize, personal: bool) -> Result<Option<Scores>> {
    let letters = alphabet(reads)?;
    let mut scores = Scores::new(&f.word, &letters, Vec::new())?;
    let weights = filled(f.word.len(), 1.)?;
    let mut tmp = Workspace::default();
    let scales = if personal { fit::intensity(&f.word, reads)? } else { filled(reads.len(), 1.)? };
    for (r, s) in reads.iter().zip(scales) {
        let ch = fit::individual(f.rates, s).kernel(letters.len());
        if !scores.observe(&f.word, r, f.radius + extra, ch, &weights, &mut tmp)? {
            return Ok(None);
        }
    }
    Ok(Some(scores))
}

pub(super) fn regularize(f: &mut Fit, reads: &Reads) -> Result<()> {
    let w = &f.word;
    if !(128..=4096).contains(&w.len())
        || f.density > 0.65
        || reads.len() < 12
        || f.rates.add + f.rates.drop < 0.04
    {
        return Ok(());
    }
    if let Some(r) = period::strongest(w)?
        && r.length() * 3 >= w.len()
        && 10 * r.covered >= 9 * r.length()
    {
        let mut errors = usize::MAX;
        for m in r.lengths(r.length() as f64)? {
            errors = errors.min(distance(w, &r.rewrite(w, m)?)?);
        }
        if (1..=5).contains(&errors) {
            let bonus = 0.70 * errors as f64 * (r.length() as f64 / errors as f64).ln();
            let mut trial = f.duplicate()?;
            if period::improve(&mut trial, reads, -bonus)?.is_some_and(|gain| gain > 0)
                && distance(w, &trial.word)? <= 7
            {
                *f = trial;
            }
        }
        return Ok(());
    }
    let runs = encode(w)?;
    let peaks = modes(w.len(), &runs);
    if peaks.is_none() && !runs.iter().any(|r| r.n >= 12) {
        return Ok(());
    }
    let Some(mut s) = scores(f, reads, 5, true)? else { return Ok(()) };
    if let Some(freq) = peaks {
        adjust(&mut s, &runs, freq);
    } else {
        let raw = copy(&s.changes)?;
        local(w, &mut s);
        for (x, y) in s.changes.iter_mut().zip(raw) {
            *x = (*x + y) / 2;
        }
    }
    let mut blocked = filled(w.len() + 1, false)?;
    let mut chosen = buffer(4)?;
    let mut offers = s.offers(w, 0)?;
    offers.sort_unstable();
    for (_, pos, take, add) in offers {
        if blocked[pos] {
            continue;
        }
        let hi = (pos + take.max(add.len()) + 14).min(w.len());
        blocked[pos.saturating_sub(14)..=hi].fill(true);
        chosen.push((pos, take, add));
        if chosen.len() == 4 {
            break;
        }
    }
    if !chosen.is_empty() {
        f.word = changes::rewrite(w, &mut chosen)?;
    }
    Ok(())
}

// Infer whether an extra byte tends to precede or follow a match.
// Try at most four further edits with this orientation held fixed.
pub(super) fn orient(f: &Fit, reads: &Reads) -> Result<Option<Fit>> {
    let score = |first| period::likelihood(&f.word, reads, f.radius.min(24), Rates { first, ..f.rates });
    let a = require!(score(0.005)?);
    let b = require!(score(0.995)?);
    let base = require!(score(f.rates.first)?);
    let mut trial = f.duplicate()?;
    if threshold(a.max(b) - base) > threshold(4.) {
        trial.rates.first = if a > b { 0.005 } else { 0.995 };
    }
    let mut visited = buffer(4)?;
    let mut work = Workspace::default();
    let letters = alphabet(reads)?;
    for _ in 0..4 {
        let w = &trial.word;
        if w.is_empty() {
            return Ok(None);
        }
        let mut tracts = fit::tracts(w)?;
        tracts.retain(|t| t.period == 1 && t.end - t.start <= 42);
        let mut s = Scores::new(w, &letters, fit::proposals(&tracts, f.radius)?)?;
        let weights = filled(w.len(), 1.)?;
        for (r, scale) in reads.iter().zip(fit::intensity(w, reads)?) {
            let ch = fit::individual(trial.rates, scale).kernel(letters.len());
            if !s.observe(w, r, f.radius, ch, &weights, &mut work)? {
                return Ok(None);
            }
        }
        period::prior(w, &mut s)?;
        let Some(next) = fit::apply(w, &s, 14, 0., &tracts)? else { break };
        if visited.contains(&next) {
            break;
        }
        visited.push(std::mem::replace(&mut trial.word, next));
    }
    Ok(Some(trial))
}

// Separated edits can still affect the same run if it is very long.
// Require a change of byte between the two affected neighborhoods.
fn distinct(w: &[u8], i: usize, n: usize, j: usize, m: usize) -> bool {
    let (left, size, right) = if i <= j { (i, n, j) } else { (j, m, i) };
    let a = (left + size).min(w.len() - 1);
    let b = right.saturating_sub(1);
    a < b && w[a..=b].iter().any(|&x| x != w[a])
}

pub(super) fn revise(
    g: &Graph,
    f: &Fit,
    base: &Estimate,
    cap: &Consensus,
    reads: &Reads,
) -> Result<Option<Estimate>> {
    let w = &f.word;
    if !(16..=64).contains(&reads.len())
        || !(130..=2048).contains(&w.len())
        || f.density >= 0.69
        || f.rates.add + f.rates.drop < 0.04
        || !w.windows(9).any(|v| v.iter().all(|&c| c == v[0]))
        || period::strongest(w)?.is_some_and(|r| 3 * r.length() >= w.len())
    {
        return Ok(None);
    }
    let mut s = require!(scores(f, reads, 8, false)?);
    let runs = encode(w)?;
    if runs.len() <= 600
        && let Some(freq) = modes(w.len(), &runs)
    {
        law::adjust(&runs, &mut s, freq);
    } else {
        local(w, &mut s);
    }
    let mut edits = s.offers(w, 0)?;
    edits.sort_unstable();
    let mut chosen = buffer(3)?;
    for (_, p, n, add) in edits {
        if chosen.iter().all(|&(q, len, _)| p.abs_diff(q) > 18 && distinct(w, p, n, q, len)) {
            chosen.push((p, n, add));
            if chosen.len() == 3 {
                break;
            }
        }
    }
    let word = changes::rewrite(w, &mut chosen)?;
    let answer = if word == *w {
        duplicate(&base.answer)?
    } else if word == cap.sequence {
        duplicate(cap)?
    } else {
        project::nearest(g, &word)?
    };
    Ok(Some(Estimate::new(word, answer)))
}
