//! Each run can independently gain or lose up to three copies before
//! ordinary byte-level errors. Integrate over all read boundaries in
//! the band. Fit the run-length distribution from the observations.

use super::super::{
    InputTooLong, Reads, Result, alphabet, buffer, collect, copy,
    emission::{Channel, Rates, gain},
    filled, fit, reset,
    runs::{self, Run},
    segments,
};
use crate::{Op, affine::Mode};
use std::cmp::Reverse;

mod cyclic;

const H: usize = 3;
const WIDTH: usize = 2 * H + 1;
const MAX: usize = 128;
type Weights = [f64; WIDTH];
const START: Weights = [0.05, 0.06, 0.08, 0.62, 0.08, 0.06, 0.05];
const SINGLE: Weights = [0., 0., 0.008, 0.984, 0.008, 0., 0.];

#[derive(Clone, Copy)]
struct Distribution(Weights);

impl Distribution {
    fn weights(&self, len: usize) -> Weights {
        if len == 1 { SINGLE } else { self.0 }
    }

    fn mass(&self, len: usize, values: &[f64]) -> f64 {
        if len == 0 {
            return values[0];
        }
        self.weights(len)
            .into_iter()
            .enumerate()
            .map(|(j, p)| p * values[(len + j).saturating_sub(H)])
            .sum()
    }

    fn update(&mut self, mut counts: Weights) {
        for (v, p) in counts.iter_mut().zip(START) {
            *v += 12. * p;
        }
        let total = counts.iter().sum::<f64>();
        let keep = (counts[H] / total).clamp(0.46, 0.992);
        let changed = total - counts[H];
        for (j, q) in self.0.iter_mut().enumerate() {
            *q = if j == H { keep } else { (1. - keep) * counts[j] / changed };
        }
    }
}

struct Table {
    gains: Vec<[i64; WIDTH]>,
    counts: Weights,
    log: f64,
}

fn scale(row: &mut [f64]) -> Option<f64> {
    let high = row.iter().copied().fold(0., f64::max);
    if high < 1e-225 || !high.is_finite() {
        return None;
    }
    let inv = high.recip();
    for x in row {
        *x *= inv;
    }
    Some(high.ln())
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

#[derive(Default)]
struct Series {
    current: Vec<f64>,
    tmp: Vec<f64>,
}

impl Series {
    fn prepare(&mut self, len: usize) -> Result<()> {
        reset(&mut self.current, len, 0.)?;
        reset(&mut self.tmp, len, 0.)
    }

    // Apply the one-byte emission matrix, or its transpose when
    // propagating from right to left.
    fn advance(&mut self, obs: &[u8], b: u8, c: Channel, reverse: bool) {
        let n = obs.len();
        let x = &self.current;
        for j in 0..=n {
            let mut v = c.drop * x[j];
            if reverse {
                if j < n {
                    v += c.single(b, obs[j]) * x[j + 1];
                }
                if j + 1 < n {
                    v += c.pair(b, obs[j], obs[j + 1]) * x[j + 2];
                }
            } else {
                if j > 0 {
                    v += c.single(b, obs[j - 1]) * x[j - 1];
                }
                if j > 1 {
                    v += c.pair(b, obs[j - 2], obs[j - 1]) * x[j - 2];
                }
            }
            self.tmp[j] = v;
        }
        std::mem::swap(&mut self.tmp, &mut self.current);
    }

    // Visit the seam for each possible count in increasing order.
    // Include negative offsets clipped to zero separately.
    fn accumulate(
        &mut self,
        obs: &[u8],
        u: Run,
        c: Channel,
        weights: Weights,
        reverse: bool,
        out: &mut [f64],
    ) {
        let offset = if reverse { 0 } else { obs.len() + 1 - out.len() };
        let mut seen = 0;
        out.fill(0.);
        for (j, p) in weights.into_iter().enumerate() {
            let count = (u.n + j).saturating_sub(H);
            while seen < count {
                self.advance(obs, u.c, c, reverse);
                seen += 1;
            }
            if p > 0. {
                for (y, x) in out.iter_mut().zip(&self.current[offset..]) {
                    *y += p * x;
                }
            }
        }
    }
}

#[derive(Default)]
struct Work {
    rows: Vec<f64>,
    offsets: Vec<usize>,
    series: Series,
    back: Vec<f64>,
    next: Vec<f64>,
}

impl Work {
    fn score(
        &mut self,
        units: &[Run],
        r: &[u8],
        h: usize,
        c: Channel,
        dist: Distribution,
        out: &mut Table,
    ) -> Result<bool> {
        let m = units.iter().map(|u| u.n).sum::<usize>();
        if m == 0 || units.iter().any(|u| u.n > MAX) {
            return Ok(false);
        }
        let n = r.len();
        let width = (2 * h + 1).min(n + 1);
        reset(&mut self.offsets, units.len() + 1, n + 1 - width)?;
        for (offset, u) in self.offsets.iter_mut().zip(units) {
            *offset = (u.first * n / m).saturating_sub(h).min(n + 1 - width);
        }
        reset(&mut self.rows, (units.len() + 1) * width, 0.)?;
        self.rows[0] = 1.;
        self.series.prepare(n + 1)?;
        let mut log = 0.;
        for (i, &u) in units.iter().enumerate() {
            let lo = self.offsets[i];
            let len = width + (self.offsets[i + 1] - lo);
            let (prev, next) = self.rows[i * width..].split_at_mut(width);
            let row = &mut next[..width];
            self.series.current[..width].copy_from_slice(prev);
            self.series.current[width..len].fill(0.);
            self.series.accumulate(&r[lo..lo + len - 1], u, c, dist.weights(u.n), false, row);
            let Some(norm) = scale(row) else { return Ok(false) };
            log += norm;
        }
        let last = *self.rows.last().unwrap();
        if last < 1e-225 {
            return Ok(false);
        }
        out.log += log + last.ln();
        reset(&mut self.back, width, 0.)?;
        self.back[width - 1] = 1.;
        reset(&mut self.next, width, 0.)?;
        for (i, &u) in units.iter().enumerate().rev() {
            let lo = self.offsets[i];
            let offset = self.offsets[i + 1] - lo;
            let len = width + offset;
            let obs = &r[lo..lo + len - 1];
            let before = &self.rows[i * width..][..width];
            self.series.current[..offset].fill(0.);
            self.series.current[offset..len].copy_from_slice(&self.back);
            let weights = dist.weights(u.n);
            let mut values = [0.; MAX + 2 * H + 1];
            let mut index = 0;
            self.next.fill(0.);
            // An edited run can vary again when it is observed.
            // Evaluate through len + 2H, retaining len + H for the suffix.
            for (n, v) in values.iter_mut().enumerate().take(u.n + 2 * H + 1) {
                if n != 0 {
                    self.series.advance(obs, u.c, c, true);
                }
                *v = dot(before, &self.series.current);
                while index < WIDTH && (u.n + index).saturating_sub(H) == n {
                    let p = weights[index];
                    if p > 0. {
                        for (y, x) in self.next.iter_mut().zip(&self.series.current) {
                            *y += p * x;
                        }
                    }
                    index += 1;
                }
            }
            let z = dist.mass(u.n, &values);
            if z < 1e-225 || !z.is_finite() {
                return Ok(false);
            }
            for (j, p) in weights.into_iter().enumerate() {
                let target = (u.n + j).saturating_sub(H);
                if u.n > 1 {
                    out.counts[j] += p * values[target] / z;
                }
                out.gains[i][j] += gain(dist.mass(target, &values), z);
            }
            if scale(&mut self.next).is_none() {
                return Ok(false);
            }
            std::mem::swap(&mut self.back, &mut self.next);
        }
        Ok(true)
    }
}

fn edit(units: &[Run], table: &Table) -> Result<Option<Vec<u8>>> {
    let mut offers = buffer(units.len())?;
    for (i, (run, gains)) in units.iter().zip(&table.gains).enumerate() {
        let (gain, _, Reverse(len)) = gains
            .iter()
            .enumerate()
            .map(|(j, &value)| (value, Reverse(j.abs_diff(H)), Reverse((run.n + j).saturating_sub(H))))
            .max()
            .unwrap();
        if gain > fit::threshold(0.7) {
            offers.push((Reverse(gain), i, len));
        }
    }
    if offers.is_empty() {
        return Ok(None);
    }
    offers.sort_unstable();
    let mut chosen = filled(units.len(), None)?;
    for (_, i, n) in offers {
        if !chosen[i.saturating_sub(1)..(i + 2).min(units.len())].iter().any(Option::is_some) {
            chosen[i] = Some(n);
        }
    }
    let mut word = buffer(units.iter().map(|u| u.n + H).sum())?;
    for (u, len) in units.iter().zip(chosen) {
        word.resize(word.len() + len.unwrap_or(u.n), u.c);
    }
    Ok(Some(word))
}

struct Setup<'a> {
    reads: &'a Reads,
    channels: Vec<Channel>,
    radius: usize,
}

impl Setup<'_> {
    fn evaluate(&self, work: &mut Work, units: &[Run], dist: Distribution) -> Result<Option<Table>> {
        let mut out = Table { gains: filled(units.len(), [0; WIDTH])?, counts: [0.; WIDTH], log: 0. };
        for (r, &c) in self.reads.iter().zip(&self.channels) {
            if !work.score(units, r, self.radius, c, dist, &mut out)? {
                return Ok(None);
            }
        }
        Ok(Some(out))
    }

    fn trial(&self, start: &[u8], init: usize) -> Result<Option<(i64, Vec<u8>, Weights)>> {
        let mut dist = Distribution(START);
        if init != 0 {
            dist.0 = [0.008, 0.008, 0.014, 0.61, 0.12, 0.12, 0.12];
            if init == 2 {
                dist.0.reverse();
            }
        }
        let mut word = copy(start)?;
        let mut work = Work::default();
        let mut visited = buffer(7)?;
        for step in 0..7 {
            let units = runs::encode(&word)?;
            let table = require!(self.evaluate(&mut work, &units, dist)?);
            if init == 0 || step >= 2 {
                dist.update(table.counts);
            }
            if step == 0
                && init != 0
                && let Some(next) = cyclic::refine(&units, self, dist)?
            {
                visited.push(std::mem::replace(&mut word, next));
                continue;
            }
            let Some(draft) = edit(&units, &table)? else {
                if step >= 2 {
                    break;
                }
                continue;
            };
            if draft.len() > 3072 || draft.is_empty() || visited.contains(&draft) {
                break;
            }
            visited.push(std::mem::replace(&mut word, draft));
        }
        if let Some(next) = cyclic::refine(&runs::encode(&word)?, self, dist)? {
            word = next;
        }
        let final_score = require!(self.evaluate(&mut work, &runs::encode(&word)?, dist)?);
        Ok(Some((fit::threshold(final_score.log), word, dist.0)))
    }
}

pub(super) fn estimate(start: &[u8], reads: &Reads) -> Result<Option<(Vec<u8>, Weights)>> {
    let k = alphabet(reads)?.len();
    if k < 2 {
        return Ok(None);
    }
    let mut aligner = segments::pair()?;
    let mut errors = buffer(reads.len())?;
    let mut edits = 0;
    for r in reads {
        let path = aligner.align(r, start, Mode::Global).map_err(|_| InputTooLong)?;
        let mut changes = 0;
        for run in path.runs {
            if run.op == Op::Mismatch {
                changes += run.len;
            }
            if run.op != Op::Match {
                edits += run.len;
            }
        }
        errors.push(changes);
    }
    let common = errors.iter().sum::<usize>() as f64 / (start.len() * reads.len()) as f64;
    let channels = collect(errors.into_iter().map(|count| {
        let y = (count as f64 + 60. * common + 0.3) / (start.len() as f64 + 60.);
        let mut p = Rates::balanced((2.5 * y).clamp(0.012, 0.17));
        p.copy = 0.40;
        p.kernel(k)
    }))?;
    let radius = (18 + (edits as f64 / reads.len() as f64 * 2.).sqrt() as usize).min(48);
    let setup = Setup { reads, channels, radius };
    let mut best: Option<(i64, Vec<u8>, Weights)> = None;
    for init in 0..3 {
        if let Some(trial) = setup.trial(start, init)?
            && best.as_ref().is_none_or(|(score, ..)| trial.0 > *score)
        {
            best = Some(trial);
        }
    }
    Ok(best.map(|(_, word, weights)| (word, weights)))
}

#[test]
fn all_durations_match_expanding_each_run() {
    use super::super::emission::Workspace;

    fn mass(units: &[Run], r: &[u8], ch: Channel) -> f64 {
        let mut result = 0.;
        let mut work = Workspace::default();
        for mut code in 0..WIDTH.pow(units.len() as u32) {
            let mut draft = Vec::new();
            let mut weight = 1.;
            for u in units {
                let i = code % WIDTH;
                code /= WIDTH;
                let (n, q) = match u.n {
                    0 => (0, f64::from(i == H)),
                    1 => ((1 + i).saturating_sub(H), SINGLE[i]),
                    n => ((n + i).saturating_sub(H), START[i]),
                };
                weight *= q;
                draft.extend(std::iter::repeat_n(u.c, n));
            }
            if let Some(log) = work.likelihood(&draft, r, 20, ch).unwrap() {
                result += weight * log.exp();
            }
        }
        result
    }

    let ch = Rates::balanced(0.3).kernel(2);
    for w in [b"AAB".as_slice(), b"BAAA", b"ABBBA"] {
        let units = runs::encode(w).unwrap();
        let mut work = Work::default();
        for r in [b"".as_slice(), b"A", b"AAA", b"ABB", b"BABA", b"AABAAB"] {
            let mut table = Table { gains: vec![[0; WIDTH]; units.len()], counts: [0.; WIDTH], log: 0. };
            assert!(work.score(&units, r, 10, ch, Distribution(START), &mut table).unwrap());
            let z = mass(&units, r, ch);
            assert!((z.ln() - table.log).abs() < 1e-11);
            for (i, row) in table.gains.iter().enumerate() {
                for (j, &value) in row.iter().enumerate() {
                    let mut edited = units.clone();
                    edited[i].n = (edited[i].n + j).saturating_sub(H);
                    assert_eq!(value, gain(mass(&edited, r, ch), z), "{w:?} on {r:?} edit {i}, {j}");
                }
            }
        }
    }
}
