//! Reconsider a large movement inside a low-diversity segment.
//! Compare repeat units, lengths and interrupted versions at the
//! same cuts. Judge their effects on the actual supported answers.

use super::{
    Consensus, Estimate, Graph, Origin, Reads, Result, alphabet, buffer, collect, copy, distance,
    duplicate,
    emission::{Rates, Scores, Workspace},
    filled, fit, join,
    period::Region,
    project, repeat, splice,
};
use data::{Data, Grid};
use std::cmp::Reverse;

mod data;
mod length;
pub(super) mod marks;
mod monomer;
mod range;
mod refine;

fn recurrent(w: &[u8]) -> bool {
    let width = (w.len() / 4).max(56);
    for p in 2..=16 {
        if w.len() < p + 1 + width {
            continue;
        }
        // Penalize agreement at adjacent lags to distinguish a true
        // period from a locally biased alphabet.
        let at = |i: usize| {
            2 * i32::from(w[i] == w[i - p])
                - i32::from(w[i] == w[i - p - 1])
                - i32::from(w[i] == w[i - p + 1])
        };
        let mut gain = 0;
        for i in p + 1..w.len() {
            gain += at(i);
            if i > p + width {
                gain -= at(i - width);
            }
            if i >= p + width && 25 * gain >= 7 * width as i32 {
                return true;
            }
        }
    }
    false
}

fn concentrated(w: &[u8]) -> bool {
    let width = (w.len() / 3).max(110);
    let mut counts = [0usize; 256];
    for (i, &b) in w.iter().enumerate() {
        if i >= width {
            counts[w[i - width] as usize] -= 1;
        }
        counts[b as usize] += 1;
        if i + 1 >= width && counts[b as usize] * 100 >= 89 * width
            || i + 1 == width && counts.iter().any(|&n| 100 * n >= 89 * width)
        {
            return true;
        }
    }
    false
}

fn stable(d: &Data<'_>, period: usize) -> bool {
    let p = d.expected;
    if d.cuts.len() < 18 {
        return false;
    }
    let h = p.add + p.drop;
    let skew = (p.add - p.drop).abs();
    let centered = p.copy < 0.075 && skew < 0.002 && p.sub < 0.85 * h;
    let one = !(2..=3).contains(&period) && skew >= 0.8 * h && p.sub < 0.010 && d.disruptions == 0;
    if !centered && !one || d.disruptions > 0 && period > 0 {
        return false;
    }
    let s = monomer::Stats::new(d);
    s.yy <= 1.8 * s.y.max(1.) && s.ll <= 2. * h * s.l + 6. && (period != 1 || s.xx <= 1.8 * s.x.max(1.))
}

fn middle<'a>(start: &[u8], r: &Region, cap: &'a [u8]) -> Result<Option<&'a [u8]>> {
    let (i, _) = repeat::cut(&start[..r.left], cap)?;
    let rev = |x: &[u8]| collect(x.iter().rev().copied());
    let (j, _) = repeat::cut(&rev(&start[r.right..])?, &rev(cap)?)?;
    Ok((i + j + 24 <= cap.len()).then(|| &cap[i..cap.len() - j]))
}

fn project_word(g: &Graph, word: Vec<u8>, base: &Estimate, cap: &Consensus) -> Result<Estimate> {
    let answer = if word == base.word {
        duplicate(&base.answer)?
    } else if word == cap.sequence {
        duplicate(cap)?
    } else {
        project::nearest(g, &word)?
    };
    Ok(Estimate::new(word, answer))
}

fn proposal(
    g: &Graph,
    base: &Estimate,
    cap: &Consensus,
    r: &Region,
    grid: &Grid,
) -> Result<Option<Estimate>> {
    let len = data::round(r, grid.size, 0)?;
    if !(10..=3072).contains(&len) {
        return Ok(None);
    }
    Ok(Some(project_word(g, r.rewrite(&base.word, len)?, base, cap)?))
}

// The baseline may carry a different repeat unit. Test it on the
// same collection of flanks before treating this as a length error.
fn rival(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    v: &Estimate,
    reads: &Reads,
    d: &Data<'_>,
    p: usize,
) -> Result<Option<Estimate>> {
    if p == 1 || !(140..=2560).contains(&cap.walk.len()) {
        return Ok(None);
    }
    let prior = require!(repeat::lag(&cap.sequence)?);
    let r = &d.region;
    let q = prior.motif.len();
    let key = repeat::canonical::<16>(&prior.motif);
    if p == q && key == repeat::canonical(&r.motif) {
        return Ok(None);
    }
    let previous = require!(middle(&v.word, r, &cap.sequence)?);
    let (motif, count) = require!(repeat::mode(previous, q)?);
    if motif != key[..q] || count * 3 + q < previous.len() {
        return Ok(None);
    }
    let mut alt = prior.motif;
    let offset = repeat::start(previous, &alt)?;
    alt.rotate_left(offset);
    let rev = |x: &[u8]| collect(x.iter().rev().copied());
    let phase = (q - repeat::start(&rev(previous)?, &rev(&alt)?)?) % q;
    let challenge = Data { cuts: copy(&d.cuts)?, region: Region { motif: alt, phase, ..*r }, ..*d };
    let grid = require!(challenge.estimate(17)?);
    let right = require!(challenge.continuity(&v.word, &grid)?);
    let ideal = require!(proposal(g, v, cap, &challenge.region, &grid)?);
    let own = if p >= 2 { d.estimate(17)? } else { None };
    let change = own.as_ref().map_or(right, |s| grid.preferred.log - s.preferred.log);
    if right < 0. && change < -2. * reads.len() as f64 {
        return Ok(None);
    }
    let switch = change > 3. && right > 2. * reads.len() as f64;
    let selected = if switch {
        ideal
    } else if let Some(x) = own
        && d.continuity(&v.word, &x)?.is_some_and(|s| s > 0.)
        && let Some(other) = proposal(g, v, cap, r, &x)?
    {
        other
    } else {
        v.duplicate()?
    };
    let delta = distance(&cap.sequence, &selected.answer.sequence)?;
    let applied = distance(&cap.sequence, &selected.word)?
        .saturating_sub(distance(&selected.answer.sequence, &selected.word)?);
    if reads.len() < 10 || !switch || 2 * applied < delta {
        return Ok(Some(splice::cut(g, selected, old, cap, reads)?));
    }
    Ok(Some(selected.with_origin(Origin::Regional)))
}

fn improve(
    mut word: Vec<u8>,
    reads: &[&[u8]],
    mut p: Rates,
    letters: &[u8],
) -> Result<Option<(Vec<u8>, f64)>> {
    let total = reads.iter().map(|r| r.len()).sum::<usize>();
    let shift = (total as f64 / (word.len() * reads.len()) as f64 - 1.).clamp(-0.34, 0.34);
    let gaps = (p.add + p.drop).max(shift.abs() + 0.015).min(0.45);
    p.add = (gaps + shift) * 0.5;
    p.drop = (gaps - shift) * 0.5;
    p.sub = p.sub.min(0.58 - gaps);
    let mut best = None;
    let mut tmp = Workspace::default();
    let mut visited = buffer(6)?;
    for i in 0..6 {
        if !(18..=3000).contains(&word.len()) {
            break;
        }
        let weights = filled(word.len(), 1.)?;
        let mut votes = Scores::new(&word, letters, Vec::new())?;
        for (x, scale) in reads.iter().zip(fit::intensity(&word, reads)?) {
            let ch = fit::individual(p, scale).kernel(letters.len());
            if !votes.observe(&word, x, 23, ch, &weights, &mut tmp)? {
                return Ok(None);
            }
        }
        if best.as_ref().is_none_or(|(_, log)| fit::threshold(votes.log) > fit::threshold(*log)) {
            best = Some((copy(&word)?, votes.log));
        }
        p = fit::update(p, votes.amounts, false, fit::Shrink::Standard);
        if let Some(next) = fit::apply(&word, &votes, 11, 0.10, &[])? {
            if visited.contains(&next) {
                break;
            }
            visited.push(std::mem::replace(&mut word, next));
        } else if i >= 2 {
            break;
        }
    }
    Ok(best)
}

fn profiles(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    v: &Estimate,
    reads: &Reads,
    d: &Data<'_>,
    p: usize,
) -> Result<Option<Estimate>> {
    let n = reads.len();
    let r = &d.region;
    let anchor = require!(middle(&v.word, r, &cap.sequence)?);
    let x = collect(d.cuts.iter().map(|c| c.local))?;
    let letters = alphabet(reads)?;
    let mut starts = buffer(3)?;
    starts.push(copy(&v.word[r.left..r.right])?);
    starts.push(copy(anchor)?);
    let marks = if p == 1 { monomer::quantiles(d, monomer::Stats::new(d))? } else { None };
    let target = if p > 1 { d.estimate(17)?.map(|q| q.size) } else { marks.map(|q| q[3]) };
    if let Some(size) = target
        && (size - r.length() as f64).abs() >= 0.5
        && let Some(w) = repeat::adjust(&v.word, r, size.round().clamp(24., 3000.) as usize)?
    {
        let piece = &w[r.left..w.len() - (v.word.len() - r.right)];
        if !starts.iter().any(|s| s == piece) {
            starts.push(copy(piece)?);
        }
    }
    let mut options = buffer(starts.len())?;
    for seed in starts {
        let (segment, log) = require!(improve(seed, &x, d.expected, &letters)?);
        let word = join(&[&v.word[..r.left], &segment, &v.word[r.right..]])?;
        let proposal = project_word(g, word, v, cap)?.with_origin(Origin::Regional);
        options.push((proposal, segment.len() as f64, log));
    }
    let b = options[1].1;
    let scores = collect(options.iter().map(|&(_, a, log)| {
        let mut cost = (if n < 12 { 0.80 } else { 0.4 }) * (a - b).abs();
        if let Some(q) = marks {
            let loss = |u: f64| (u - a).abs() - (u - b).abs();
            let tail = loss(q[1]).max(loss(q[5]));
            cost += (tail - 2.).max(0.) + 0.75 * (loss(q[3]) - 3.).max(0.);
        }
        fit::threshold(log - cost)
    }))?;
    let index = (0..scores.len()).max_by_key(|&i| (scores[i], i == 1, Reverse(i))).unwrap();
    let chosen = &options[index].0;
    let a = &chosen.answer.sequence;
    let b = &cap.sequence;
    let separation = distance(a, b)?;
    if separation > 4 {
        let projected = distance(a, &chosen.word)?;
        let central = distance(b, &chosen.word)?.saturating_sub(projected);
        let mut limited = 2 * central < separation || n < 12 && (central < projected || p == 1);
        for (value, (alt, _, _)) in scores.iter().zip(&options) {
            let dist = distance(a, &alt.answer.sequence)?;
            if scores[index] - *value <= fit::threshold(0.35 * dist as f64 + 2.)
                && distance(a, &alt.word)? > distance(b, &alt.word)? + 4
            {
                limited = true;
            }
        }
        if limited {
            return Ok(Some(splice::cut(g, options.swap_remove(index).0, old, cap, reads)?));
        }
    }
    Ok(Some(options.swap_remove(index).0))
}

pub(super) fn explore(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    v: &Estimate,
    reads: &Reads,
    state: &fit::Fit,
) -> Result<Option<Estimate>> {
    let n = reads.len();
    if state.density > 0.67
        || !(4..=64).contains(&n)
        || !(140..=2048).contains(&state.word.len())
        || distance(&v.answer.sequence, &cap.sequence)? <= 4
    {
        return Ok(None);
    }
    let periodic = || recurrent(&v.word) || recurrent(&cap.sequence);
    let repeated = || periodic() || concentrated(&v.word) || concentrated(&cap.sequence);
    let data = if reads.iter().all(|r| r.len() <= 3072)
        && let Some(region) = repeat::detect(&v.word)?
    {
        Data::new(&v.word, reads, state.rates, region)?
    } else {
        None
    };
    let trial = if let Some(d) = data {
        let p = if d.region.covered == 0 { 0 } else { d.region.motif.len() };
        if let Some(other) = rival(g, old, cap, v, reads, &d, p)? {
            Some(other)
        } else if p == 0 && !repeated() || stable(&d, p) {
            return Ok(None);
        } else if n < 8 || p == 0 && n < 12 && !periodic() {
            None
        } else if p > 0 && d.disruptions == 0 {
            range::choose(g, old, cap, v, reads, &d)?
        } else {
            profiles(g, old, cap, v, reads, &d, p)?
        }
    } else if repeated() {
        None
    } else {
        return Ok(None);
    };
    let chosen = match trial {
        Some(x) => x,
        None => splice::cut(g, v.duplicate()?, old, cap, reads)?,
    };
    refine::assess(g, old, cap, chosen, reads, state).map(Some)
}
