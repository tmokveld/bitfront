//! Seek one periodic interval within otherwise uniform observations.
//! Silent deletions can advance by any number of positions, wrapping
//! around the motif. Scores are relative to the uniform background.

use super::super::{Reads, Result, buffer, collect, copy, emission::UNIT, fit::threshold, period};
use super::{canonical, lag, primitive};
use std::cmp::Reverse;

const LIMIT: usize = 16;
type Row = [f64; LIMIT];

#[derive(Clone, Copy)]
struct Rates {
    add: f64,
    drop: f64,
    sub: f64,
    symbols: usize,
}

impl Rates {
    fn new(symbols: usize, noise: f64) -> Self {
        Self { add: noise, drop: noise, sub: 0.05, symbols }
    }
    fn ratio(self, seen: u8, letter: u8) -> f64 {
        let v = if seen == letter { 1. - self.sub } else { self.sub / (self.symbols - 1) as f64 };
        (1. - self.add) * (1. - self.drop) * v * self.symbols as f64
    }
}

#[derive(Default)]
struct Counts {
    regular: f64,
    extra: f64,
    lost: f64,
    changed: f64,
}

struct Chain<'a> {
    motif: &'a [u8],
    rates: Rates,
    factor: f64,
}

impl<'a> Chain<'a> {
    fn new(motif: &'a [u8], rates: Rates) -> Self {
        let factor = 1. / (1. - rates.drop.powi(motif.len() as i32));
        Self { motif, rates, factor }
    }

    // Solve y[j] = x[j] + drop*y[j-1] cyclically. One pass gives the
    // first cycle. Multiply by the geometric sum for all previous cycles.
    fn shift(&self, row: &mut Row, reverse: bool) {
        super::close(&mut row[..self.motif.len()], self.rates.drop, self.factor, reverse);
    }

    // Inputs before and after the interval are both possible, as
    // is no entry at all. The final row needs no separate exit.
    fn forward(
        &self,
        obs: &[u8],
        mut save: impl FnMut(f64, Row),
        mut stop: impl FnMut(usize, usize, f64),
    ) -> f64 {
        let n = self.motif.len();
        let u = (1. + obs.len() as f64).recip();
        let (mut before, mut after, mut scale) = (1., 0., 0.);
        let mut row = [0.; LIMIT];
        let mut next = row;
        for (i, &b) in obs.iter().enumerate() {
            after += u * row[..n].iter().sum::<f64>();
            for x in &mut row[..n] {
                *x = (1. - u) * *x + u * before / n as f64;
            }
            save(scale, row);
            let mut shifted = row;
            self.shift(&mut shifted, false);
            for (j, &mass) in shifted[..n].iter().enumerate() {
                let k = (j + 1) % n;
                next[k] = self.rates.add * row[k] + mass * self.rates.ratio(b, self.motif[j]);
            }
            before *= 1. - u;
            let norm = before + after + next[..n].iter().sum::<f64>();
            before /= norm;
            after /= norm;
            scale += norm.ln();
            let exit = if i + 1 == obs.len() { 1. } else { u };
            for j in 0..n {
                row[j] = next[j] / norm;
                stop(i + 1, j, scale + (exit * row[j]).ln());
            }
        }
        scale
    }

    // With saved forward rows, also count individual events. Mark a
    // deletion between two independent sums of silent moves.
    fn backward(
        &self,
        obs: &[u8],
        history: &[(f64, Row)],
        total: f64,
        mut start: impl FnMut(usize, usize, f64),
    ) -> Option<Counts> {
        let mut counts = Counts::default();
        let n = self.motif.len();
        let u = (1. + obs.len() as f64).recip();
        let (mut blank, mut scale) = (1., 0.);
        let mut row = [1.; LIMIT];
        let mut next = [0.; LIMIT];
        for (i, &b) in obs.iter().enumerate().rev() {
            for x in &mut row[..n] {
                *x = (1. - u) * *x + u * blank;
            }
            for j in 0..n {
                next[j] = row[(j + 1) % n] * self.rates.ratio(b, self.motif[j]);
            }
            if let Some(&(prefix, x)) = history.get(i) {
                let weight = (prefix + scale - total).exp();
                if !weight.is_finite() {
                    return None;
                }
                let mut shifted = x;
                self.shift(&mut shifted, false);
                for j in 0..n {
                    let paired = weight * shifted[j] * next[j];
                    counts.regular += paired;
                    if b != self.motif[j] {
                        counts.changed += paired;
                    }
                    counts.extra += weight * x[j] * self.rates.add * row[j];
                }
                self.shift(&mut next, true);
                for j in 0..n {
                    counts.lost += weight * shifted[j] * self.rates.drop * next[(j + 1) % n];
                }
            } else {
                self.shift(&mut next, true);
            }
            for j in 0..n {
                next[j] += self.rates.add * row[j];
            }
            let norm = next[..n].iter().copied().fold(blank, f64::max);
            blank /= norm;
            scale += norm.ln();
            let lead = scale + i as f64 * (1. - u).ln() + (u / n as f64).ln();
            for j in 0..n {
                row[j] = next[j] / norm;
                start(i, j, lead + row[j].ln());
            }
        }
        Some(counts)
    }
}

pub(in super::super) struct Bounds {
    pub left: usize,
    pub right: usize,
    pub start: usize,
    pub stop: usize,
    pub gain: f64,
}

pub(in super::super) fn bounds(w: &[u8], motif: &[u8], k: usize, noise: f64) -> Option<Bounds> {
    let chain = Chain::new(motif, Rates::new(k, noise));
    let (mut first, mut last) = (None, None);
    let gain = chain.forward(
        w,
        |_, _| {},
        |i, j, log| {
            let key = (threshold(log), i, Reverse(j));
            if last.is_none_or(|best| key > best) {
                last = Some(key);
            }
        },
    );
    chain.backward(w, &[], 0., |i, j, log| {
        let key = (threshold(log), Reverse(i), Reverse(j));
        if first.is_none_or(|best| key > best) {
            first = Some(key);
        }
    })?;
    let (_, Reverse(left), Reverse(start)) = first?;
    let (_, right, Reverse(stop)) = last?;
    (right > left).then_some(Bounds { left, right, start, stop, gain })
}

pub(in super::super) fn discover(
    reads: &Reads,
    guess: &[u8],
    symbols: usize,
    take: usize,
) -> Result<Option<(Vec<u8>, f64)>> {
    let mut options = buffer(2 + LIMIT * take)?;
    for v in [lag(guess)?, period::strongest(guess)?].into_iter().flatten() {
        if primitive(&v.motif) {
            options.push((v.motif.len(), canonical::<LIMIT>(&v.motif)));
        }
    }
    for p in 1..=LIMIT {
        let mut all = collect(reads.iter().flat_map(|r| r.windows(p)).map(canonical::<LIMIT>))?;
        all.sort_unstable();
        let mut frequent = collect(
            all.chunk_by(|a, b| a == b)
                .filter(|g| g.len() >= 3 && primitive(&g[0][..p]))
                .map(|g| (Reverse(g.len()), g[0])),
        )?;
        frequent.sort_unstable();
        for (_, bytes) in frequent.into_iter().take(take) {
            options.push((p, bytes));
        }
    }
    options.sort_unstable();
    options.dedup();
    let law = Rates::new(symbols, 0.16);
    let (Reverse(score), n, motif) = require!(
        options
            .into_iter()
            .map(|(n, bytes)| {
                let chain = Chain::new(&bytes[..n], law);
                let gain = reads.iter().map(|r| chain.forward(r, |_, _| {}, |_, _, _| {})).sum::<f64>();
                let net = gain - n as f64 * (symbols as f64).ln();
                (Reverse(threshold(net)), n, bytes)
            })
            .min()
    );
    Ok(Some((copy(&motif[..n])?, score as f64 / UNIT)))
}

pub(in super::super) fn infer(motif: &[u8], reads: &Reads, k: usize) -> Result<Option<(usize, f64)>> {
    let prior = Rates::new(k, 0.15);
    let mut rates = prior;
    let mut history = buffer(reads.iter().map(Vec::len).max().unwrap_or(0))?;
    for step in 0..=8 {
        let chain = Chain::new(motif, rates);
        let mut sum = Counts::default();
        for r in reads {
            history.clear();
            let total = chain.forward(r, |z, x| history.push((z, x)), |_, _, _| {});
            let data = require!(chain.backward(r, &history, total, |_, _, _| {}));
            sum.regular += data.regular;
            sum.extra += data.extra;
            sum.lost += data.lost;
            sum.changed += data.changed;
        }
        if step == 8 {
            let m = reads[0].len();
            let len = m as f64 * (1. - rates.add) / (1. - rates.drop);
            return Ok(Some((len.round() as usize, sum.regular / (m * reads.len()) as f64)));
        }
        let shrink = |x: f64, n: f64, v: f64| ((x + 60. * v) / (n + 60.)).clamp(0.001, 0.44);
        rates.add = shrink(sum.extra, sum.extra + sum.regular, prior.add);
        rates.drop = shrink(sum.lost, sum.lost + sum.regular, prior.drop);
        rates.sub = shrink(sum.changed, sum.regular, prior.sub);
    }
    Ok(None)
}
