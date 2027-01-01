//! Test long interruptions separately from short noise. Compare
//! both starting walks with the locally repaired versions, then
//! consider a repeat count change under the same fitted model.

use super::super::{
    Consensus, Estimate, Graph, Reads, Result, alphabet, buffer, collect, distance,
    emission::{Rates, UNIT},
    filled, fit, period, project, repeat, segments,
};

mod model;
use model::{Model, Work};

fn models(a: &[u8], b: &[u8], reads: &Reads) -> Result<Vec<Model>> {
    let mut worker = segments::pair()?;
    let left = segments::masks(a, reads, &mut worker, 10)?;
    let right = segments::masks(b, reads, &mut worker, 10)?;
    let letters = alphabet(reads)?.len();
    let mut counts = buffer(reads.len())?;
    let mut jumps = 0.;
    for (x, y) in left.iter().zip(&right) {
        let size = (a.len() - x.dropped + b.len() - y.dropped).max(1);
        counts.push((size as f64, (x.edits + y.edits) as f64));
        jumps += (x.added + x.dropped + y.added + y.dropped) as f64 * 0.5;
    }
    let mean = (jumps / reads.len() as f64).max(12.);
    let common = counts.iter().map(|v| v.1).sum::<f64>() / counts.iter().map(|v| v.0).sum::<f64>();
    collect(counts.into_iter().map(|(size, err)| {
        let intensity = (1.15 * (err + 200. * common) / (size + 200.)).clamp(0.005, 0.32);
        let rates = Rates { copy: 0.15, ..Rates::balanced(intensity) };
        Model { rates, letters, mean }
    }))
}

// Across all reads compare four prior mixtures of unchanged,
// shortened and extended observations.
#[derive(Default, Clone, Copy)]
struct Mixture([f64; 4]);

impl Mixture {
    fn add(&mut self, terms: [f64; 3]) {
        let high = terms.into_iter().fold(f64::NEG_INFINITY, f64::max);
        let weights =
            [[0.12, 0.44, 0.44], [0.12, 0.875, 0.005], [0.12, 0.005, 0.875], [0.92, 0.04, 0.04]];
        for (v, prior) in self.0.iter_mut().zip(weights) {
            *v += if !high.is_finite() {
                high
            } else {
                high + terms.into_iter().zip(prior).map(|(x, p)| p * (x - high).exp()).sum::<f64>().ln()
            };
        }
    }

    fn score(self) -> Option<i64> {
        if self.0.iter().any(|q| !q.is_finite()) {
            return None;
        }
        self.0.into_iter().map(fit::threshold).max()
    }
}

fn likelihood(work: &mut Work, w: &[u8], reads: &Reads, params: &[Model]) -> Result<Option<i64>> {
    let mut mix = Mixture::default();
    for (r, &p) in reads.iter().zip(params) {
        mix.add(require!(work.score(w, r, p)?));
    }
    Ok(mix.score())
}

fn revise(
    g: &Graph,
    word: &[u8],
    reads: &Reads,
    params: &[Model],
    original: i64,
) -> Result<Option<Estimate>> {
    let r = require!(period::strongest(word)?);
    let p = r.motif.len();
    if 3 * r.covered < word.len() || 10 * r.covered < 9 * r.length() {
        return Ok(None);
    }
    let radius = r.length().min(640).min((4. * params[0].mean) as usize + 32) / 2;
    let bound = r.length() + radius;
    let middle = collect(r.motif.iter().copied().cycle().take(bound))?;
    let mut out = filled(bound + 1, Mixture::default())?;
    let mut scratch = Work::default();
    let lengths = (r.phase..=bound).step_by(p).filter(|&i| i + radius >= r.length());
    for (x, &m) in reads.iter().zip(params) {
        let scores = require!(scratch.lengths(&word[..r.left], &middle, &word[r.right..], x, m)?);
        for i in lengths.clone() {
            out[i].add(scores[i]);
        }
    }
    let choices = collect(lengths.filter_map(|i| out[i].score().map(|v| (i, v))))?;
    let high = require!(choices.iter().map(|v| v.1).max());
    let weight = |v: i64| ((v - high) as f64 / UNIT).exp();
    let mut half = choices.iter().map(|v| weight(v.1)).sum::<f64>() * 0.5;
    for (len, score) in choices {
        half -= weight(score);
        if half <= 0. {
            if score <= original || p == 1 && score - original <= fit::threshold(2. * reads.len() as f64)
            {
                return Ok(None);
            }
            let w = r.rewrite(word, len)?;
            let answer = project::nearest(g, &w)?;
            return Ok(Some(Estimate::new(w, answer)));
        }
    }
    Ok(None)
}

pub(super) fn estimate(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    reads: &Reads,
) -> Result<Option<(Estimate, i64)>> {
    let options = [
        segments::choose(g, old, reads, 10)?,
        segments::choose(g, cap, reads, 10)?,
        Estimate::held(cap)?,
        Estimate::held(old)?,
    ];
    let params = models(&old.sequence, &cap.sequence, reads)?;
    let mut work = Work::default();
    let mut scores = [0; 4];
    let mut best = 0;
    for (i, v) in options.iter().enumerate() {
        let w = &v.answer.sequence;
        scores[i] = if let Some(j) = options[..i].iter().position(|q| q.answer.sequence == *w) {
            scores[j]
        } else {
            require!(likelihood(&mut work, w, reads, &params)?)
        };
        if scores[i] > scores[best] {
            best = i;
        }
    }
    if reads.len() <= 6 && best == 0 {
        let cost = distance(&options[0].answer.sequence, &cap.sequence)?;
        if scores[0] - scores[1] < fit::threshold(cost as f64) {
            best = 1;
        }
    }
    let mut selected = options.into_iter().nth(best).unwrap();
    let mut rank = scores[best];
    if let Some(v) = revise(g, &selected.answer.sequence, reads, &params, rank)? {
        rank = require!(likelihood(&mut work, &v.answer.sequence, reads, &params)?);
        selected = v;
    }
    Ok(Some((selected, rank - scores[2])))
}

fn novel(x: &[u8], unit: &[u8]) -> Result<bool> {
    if x.len() < 10 {
        return Ok(false);
    }
    let best = (0..unit.len())
        .map(|j| x.iter().enumerate().filter(|&(i, b)| *b == unit[(i + j) % unit.len()]).count())
        .max()
        .unwrap();
    let mut symbols = collect(x.windows(3))?;
    symbols.sort_unstable();
    symbols.dedup();
    Ok(5 * best < 3 * x.len() && 2 * symbols.len() >= x.len().min(40))
}

// A large alignment gap can simply sum many small repeat errors.
// Check both anchors for independent evidence away from the repeat.
fn evidence(w: &[u8], reads: &Reads) -> Result<(usize, bool)> {
    let core = repeat::detect(w)?;
    let period = core.as_ref().map_or(0, |r| r.motif.len());
    let density =
        (fit::information(w)?.iter().sum::<f64>() * 1000. / w.len().max(1) as f64).round() as usize;
    let masks = segments::masks(w, reads, &mut segments::pair()?, 10)?;
    let (mut jump, mut seen, mut short, mut outside, mut unique) = (0, 0, 0, 0, 0);
    for (r, mask) in reads.iter().zip(masks) {
        jump += mask.added + mask.dropped;
        seen += w.len() - mask.dropped;
        short += mask.edits;
        let (mut external, mut new) = (false, false);
        for pair in mask.pieces.windows(2) {
            let (a, b) = (pair[0].hi, pair[1].lo);
            let (i, j) = (pair[0].end, pair[1].start);
            if let Some(q) = &core
                && b + 6 >= q.left
                && a <= q.right + 6
                && (a + 8 >= q.left || b <= q.right + 8)
            {
                if i < j && q.covered > 0 && novel(&r[i..j], &q.motif)? {
                    new = true;
                } else if a + 10 < q.left || b > q.right + 10 {
                    external = true;
                }
            } else {
                external = true;
            }
        }
        outside += usize::from(external);
        unique += usize::from(new);
    }
    let n = reads.len();
    let trusted = (jump >= short || 6 * short <= seen)
        && (8 * outside >= 16.max(n) || 20 * jump >= seen && (2 * unique >= n || period != 1 && n >= 7));
    Ok((density, trusted))
}

pub(super) fn strong(old: &[u8], cap: &[u8], reads: &Reads) -> Result<bool> {
    let x = evidence(old, reads)?;
    let y = if old == cap { x } else { evidence(cap, reads)? };
    Ok(x.0.min(y.0) >= 600 || x.1 && y.1)
}
