//! Check a substantial change to a tandem repeat against several
//! possible error rates. Compare projected answers to the same length
//! hypotheses, including ones which preserve interruptions.

use super::super::{
    Consensus, Estimate, Graph, Origin, Reads, Result, alphabet, buffer, copy, distance, duplicate,
    emission::Rates, fit, period::Region, project, repeat, splice,
};
use super::data::{Data, Solution};
use std::cmp::Reverse;

mod cycle;
mod severity;

fn pooled(reads: &Reads, w: &[u8]) -> Result<Option<Region>> {
    let k = alphabet(reads)?.len();
    if k < 2 {
        return Ok(None);
    }
    let (mut motif, score) = require!(repeat::phase::discover(reads, w, k, 1)?);
    let p = motif.len();
    if p < 2 || score < 12. * reads.len() as f64 {
        return Ok(None);
    }
    let b = require!(repeat::phase::bounds(w, &motif, k, 0.11));
    let len = b.right - b.left;
    if b.gain < 10. || len < 100 || 4 * len < w.len() || w.len() - len < 32 {
        return Ok(None);
    }
    motif.rotate_left(b.start);
    Ok(Some(Region {
        left: b.left,
        right: b.right,
        covered: len,
        phase: (b.stop + p - b.start) % p,
        motif,
    }))
}

struct Trial<'a> {
    data: Data<'a>,
    fits: [Solution; 3],
    best: usize,
    center: f64,
    sd: f64,
    pooled: bool,
}

fn rounded(r: &Region, x: f64) -> usize {
    let p = r.motif.len();
    let copies = ((x - r.phase as f64) / p as f64).round().clamp(1., 3072.) as usize;
    (copies * p + r.phase).min(3072)
}

struct Lengths {
    median: usize,
    inner: usize,
    low: usize,
    high: usize,
    mean: usize,
    shared: bool,
}

impl<'a> Trial<'a> {
    fn fit(w: &[u8], reads: &'a Reads, region: Region, pooled: bool) -> Result<Option<Self>> {
        let p = region.motif.len();
        let n = region.length();
        if p < 2 || n < 100 || 4 * n < w.len() || 10 * region.covered < 7 * n {
            return Ok(None);
        }
        let start = |add, drop, sub, copy| Rates { add, drop, sub, copy, first: 0.5 };
        let balanced = start(0.075, 0.075, 0.06, 0.16);
        let data = require!(Data::new(w, reads, balanced, region)?);
        if (if pooled { 4 } else { 9 }) * data.disruptions > n {
            return Ok(None);
        }
        let fits = [
            require!(cycle::fit(&data, balanced, 8, 35.)?),
            require!(cycle::fit(&data, start(0.18, 0.025, 0.05, 0.55), 8, 35.)?),
            require!(cycle::fit(&data, start(0.025, 0.18, 0.05, 0.3), 8, 35.)?),
        ];
        let best = (0..fits.len()).min_by_key(|&i| Reverse(fit::threshold(fits[i].log))).unwrap();
        let weights = fits.each_ref().map(|x| ((x.log - fits[best].log) / 4.).exp());
        let norm = weights.iter().sum::<f64>();
        let mean = |field: &dyn Fn(&Solution) -> f64| {
            fits.iter().zip(weights).map(|(x, v)| field(x) * v).sum::<f64>() / norm
        };
        let center = mean(&|x| x.size);
        let sd = mean(&|x| (x.size - center).powi(2) + (p as f64 * x.slip).powi(2)).sqrt();
        Ok(Some(Self { data, fits, best, center, sd, pooled }))
    }

    fn locate(w: &[u8], reads: &'a Reads) -> Result<Option<Self>> {
        let region = match repeat::span(w)? {
            Some(x) => Some(x),
            None => repeat::lag(w)?,
        };
        if let Some(r) = region {
            if r.motif.len() == 1 {
                return Ok(None);
            }
            if let Some(trial) = Self::fit(w, reads, r, false)? {
                return Ok(Some(trial));
            }
        }
        Self::fit(w, reads, require!(pooled(reads, w)?), true)
    }

    fn lengths(&self, state: &fit::Fit) -> Result<Option<Lengths>> {
        let r = &self.data.region;
        let p = r.motif.len();
        if p <= 3 {
            return severity::lengths(self, state.rates);
        }
        let offset = 1.6 * self.sd.max(0.8 * p as f64);
        let inner = rounded(r, self.center);
        Ok(Some(Lengths {
            median: rounded(r, self.fits[self.best].size),
            inner,
            low: rounded(r, self.center - offset),
            high: rounded(r, self.center + offset),
            mean: inner,
            shared: false,
        }))
    }
}

// Compare the best match at the *same* lag per byte of the full word.
fn weaker(w: &[u8], base: &[u8], p: usize) -> bool {
    let score = |x| repeat::interval(x, p).map_or(0, |v| v.0 as u64);
    let (m, n) = (w.len() as u64, base.len() as u64);
    25 * score(base) * m > 25 * score(w) * n + m * n
}

struct Target {
    word: Vec<u8>,
    weight: i32,
    central: bool,
    required: bool,
    before: i32,
}

struct Panel {
    targets: Vec<Target>,
    offers: Vec<usize>,
    weight: i32,
    strict: bool,
}

impl Panel {
    fn new(t: &Trial<'_>, lengths: Lengths, state: &fit::Fit, w: &[u8], cap: &[u8]) -> Result<Self> {
        let r = &t.data.region;
        let p = r.motif.len();
        let marks = t.data.disruptions > 0;
        let mut targets: Vec<Target> = buffer(12)?;
        let mut offers: Vec<usize> = buffer(8)?;
        let mut weight = 0;
        let mut add = |word: Vec<u8>, votes, central, required, try_it: bool| -> Result<()> {
            if try_it && !offers.iter().any(|&i| targets[i].word == word) {
                offers.push(targets.len());
            }
            let before = distance(cap, &word)? as i32;
            targets.push(Target { word, weight: votes, central, required, before });
            weight += votes;
            Ok(())
        };
        let pure = |len| r.rewrite(w, len);
        let Lengths { median, inner, low, high, mean, shared } = lengths;
        add(copy(w)?, if p > 3 { 8 } else { 4 }, false, false, true)?;
        add(pure(median)?, 8, true, true, true)?;
        add(pure(inner)?, 4, true, true, true)?;
        add(pure(mean)?, 2, false, false, true)?;
        add(pure(rounded(r, t.center))?, 2, false, false, false)?;
        for len in [low, high] {
            add(pure(len)?, 1, false, true, false)?;
        }
        if marks && !t.pooled {
            for (len, votes) in [(median, 5), (inner, 3)] {
                let word = match repeat::adjust(w, r, len)? {
                    Some(x) => x,
                    None => copy(w)?,
                };
                add(word, votes, false, votes == 5, true)?;
            }
            add(copy(w)?, 3, false, false, false)?;
        }
        let outside = w.len() - r.length();
        if shared
            && !marks
            && state.word.len() >= outside + low.saturating_sub(p)
            && state.word.len() <= outside + high + p
            && !weaker(&state.word, w, p)
        {
            add(copy(&state.word)?, 6, false, false, true)?;
        }
        let near = cap.len().saturating_sub(outside).clamp(low, high);
        add(pure(rounded(r, (near + median) as f64 / 2.))?, 1, false, false, true)?;
        Ok(Self { targets, offers, weight, strict: p == 2 && marks && !t.pooled })
    }

    fn evaluate(&self, v: Estimate, cap: &[u8]) -> Result<Choice> {
        let answer = &v.answer.sequence;
        let change = distance(answer, cap)?;
        let (mut central, mut floor) = (i32::MAX, i32::MAX);
        let (mut gain, mut excess) = (0, 0);
        for t in &self.targets {
            let delta = t.before - distance(answer, &t.word)? as i32;
            if t.central {
                central = central.min(delta);
            }
            if t.required {
                floor = floor.min(delta);
            }
            gain += t.weight * delta;
            excess += t.weight * (-delta - 4).max(0);
        }
        let penalty = self.weight * (-floor - 4).max(0);
        let (score, pass) = if self.strict {
            (gain - 2 * excess - penalty, floor >= -4 && central >= 0)
        } else {
            (
                gain - excess - penalty / 2,
                central >= -3 && (floor >= -6 || gain >= self.weight * change as i32 / 3),
            )
        };
        Ok(Choice { value: v, valid: change <= 4 || pass, central, score, change })
    }

    fn decide(
        &self,
        g: &Graph,
        v: Estimate,
        old: &Consensus,
        cap: &Consensus,
        reads: &Reads,
        p: usize,
    ) -> Result<Estimate> {
        let mut options = buffer(self.offers.len())?;
        options.push(self.evaluate(v, &cap.sequence)?);
        for &i in &self.offers[1..] {
            let word = &self.targets[i].word;
            let answer =
                if *word == cap.sequence { duplicate(cap)? } else { project::nearest(g, word)? };
            let value = Estimate::new(copy(word)?, answer).with_origin(Origin::Revised);
            options.push(self.evaluate(value, &cap.sequence)?);
        }
        let best = options
            .iter()
            .enumerate()
            .filter(|(_, x)| x.valid)
            .max_by_key(|(i, x)| (x.score, Reverse(x.change), Reverse(*i)))
            .map(|(i, _)| i);
        // Offer 0 is the initial draft. The first distinct median,
        // if any, is offer 1. Keep both votes even on equal spellings.
        let i = best.unwrap_or_else(|| usize::from(self.offers.get(1) == Some(&1)));
        let winner = &options[i];
        if winner.score <= 0 && winner.change <= 4 {
            return Estimate::held(cap);
        }
        if best.is_none() || winner.score <= 0 {
            return splice::cut(g, options.swap_remove(i).value, old, cap, reads);
        }
        let first = &options[0];
        let margin = self.weight * if p == 2 { 4 } else { 2 };
        let keep =
            first.valid && first.central >= 0 && first.score > 0 && first.score + margin >= winner.score;
        Ok(options.swap_remove(if keep { 0 } else { i }).value)
    }
}

struct Choice {
    value: Estimate,
    valid: bool,
    central: i32,
    score: i32,
    change: usize,
}

pub(super) fn assess(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    v: Estimate,
    reads: &Reads,
    state: &fit::Fit,
) -> Result<Estimate> {
    if v.origin != Origin::Regional
        || v.stop
        || !(140..=2048).contains(&v.word.len())
        || !(6..=64).contains(&reads.len())
        || reads.iter().any(|x| x.is_empty() || x.len() > 3072)
        || distance(&v.answer.sequence, &cap.sequence)? <= 4
    {
        return Ok(v);
    }
    let Some(t) = Trial::locate(&v.word, reads)? else { return Ok(v) };
    let r = &t.data.region;
    let p = r.motif.len();
    let Some(lengths) = t.lengths(state)? else { return Ok(v) };
    if 2 * lengths.median < r.length() || lengths.median > 3072 {
        return Ok(v);
    }
    if t.pooled && p > 3 {
        return splice::cut(g, v, old, cap, reads);
    }
    let panel = Panel::new(&t, lengths, state, &v.word, &cap.sequence)?;
    let choice = panel.decide(g, v, old, cap, reads, p)?;
    if p >= 4 && !choice.stop && weaker(&choice.word, &cap.sequence, p) {
        return splice::cut(g, choice, old, cap, reads);
    }
    Ok(choice)
}
