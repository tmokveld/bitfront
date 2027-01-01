//! Repeat detection on the run symbols. Use the modal duration
//! separately for each phase and integrate across both junctions.

use super::super::super::period;
use super::{
    Channel, Distribution, MAX, Result, Reverse, Run, Series, Setup, buffer, collect, dot, filled, fit,
    scale,
};

struct Pattern {
    left: usize,
    right: usize,
    phase: usize,
    motif: Vec<Run>,
}

impl Pattern {
    fn find(units: &[Run]) -> Result<Option<Self>> {
        let letters = collect(units.iter().map(|r| r.c))?;
        let region = require!(period::strongest(&letters)?);
        let p = region.motif.len();
        if p < 2 || region.covered < 12 * p || region.covered * 4 < units.len() {
            return Ok(None);
        }
        let mut counts = filled(p, [0usize; MAX + 1])?;
        for i in region.left..=region.right - p {
            let phase = (0..p).find(|&b| (0..p).all(|k| letters[i + k] == region.motif[(b + k) % p]));
            if let Some(j) = phase
                && units[i].n <= MAX
            {
                counts[j][units[i].n] += 1;
            }
        }
        let mut motif = buffer(p)?;
        let (mut signal, mut total) = (0, 0);
        for (&c, hist) in region.motif.iter().zip(counts) {
            let (n, &best) = hist.iter().enumerate().max_by_key(|&(j, &k)| (k, Reverse(j))).unwrap();
            let all = hist.iter().sum::<usize>();
            if best < 4 || 3 * best < all || n == 0 {
                return Ok(None);
            }
            signal += best;
            total += all;
            motif.push(Run { first: 0, c, n });
        }
        if signal * 5 < total * 3 || motif.iter().all(|r| r.n == 1) {
            return Ok(None);
        }
        Ok(Some(Self { left: region.left, right: region.right, phase: region.phase, motif }))
    }

    fn score(
        &self,
        units: &[Run],
        read: &[u8],
        c: Channel,
        dist: Distribution,
        totals: &mut [f64],
    ) -> Result<Option<f64>> {
        let mut after = Column::new(read.len(), true)?;
        for &unit in units[self.right..].iter().rev() {
            require!(after.step(read, unit, c, dist));
        }
        let mut original = Column::new(read.len(), false)?;
        for &unit in &units[..self.left] {
            require!(original.step(read, unit, c, dist));
        }
        let mut front = Column::new(read.len(), false)?;
        front.series.current.copy_from_slice(&original.series.current);
        front.log = original.log;
        for &unit in &units[self.left..self.right] {
            require!(original.step(read, unit, c, dist));
        }
        let base = original.join(&after);
        if !base.is_finite() {
            return Ok(None);
        }
        for (i, value) in totals.iter_mut().enumerate() {
            let (start, count) = if i == 0 { (0, self.phase) } else { (self.phase, self.motif.len()) };
            for &unit in self.motif.iter().cycle().skip(start).take(count) {
                require!(front.step(read, unit, c, dist));
            }
            *value += front.join(&after);
        }
        Ok(Some(base))
    }
}

struct Column {
    series: Series,
    sum: Vec<f64>,
    log: f64,
    reverse: bool,
}

impl Column {
    fn new(n: usize, reverse: bool) -> Result<Self> {
        let mut series = Series::default();
        series.prepare(n + 1)?;
        series.current[if reverse { n } else { 0 }] = 1.;
        Ok(Self { series, sum: filled(n + 1, 0.)?, log: 0., reverse })
    }

    fn step(&mut self, obs: &[u8], u: Run, c: Channel, dist: Distribution) -> Option<()> {
        if u.n > MAX {
            return None;
        }
        self.series.accumulate(obs, u, c, dist.weights(u.n), self.reverse, &mut self.sum);
        std::mem::swap(&mut self.series.current, &mut self.sum);
        self.log += scale(&mut self.series.current)?;
        Some(())
    }

    fn join(&self, other: &Self) -> f64 {
        dot(&self.series.current, &other.series.current).ln() + self.log + other.log
    }
}

pub(super) fn refine(units: &[Run], setup: &Setup<'_>, dist: Distribution) -> Result<Option<Vec<u8>>> {
    let q = require!(Pattern::find(units)?);
    let p = q.motif.len();
    let n = q.right - q.left;
    let max = (n * 3 / 2).div_ceil(p);
    let min = (n / 2) / p;
    let mut scores = filled(max + 1, 0.)?;
    let mut base = 0.;
    for (r, &c) in setup.reads.iter().zip(&setup.channels) {
        base += require!(q.score(units, r, c, dist, &mut scores)?);
    }
    let (gain, _, Reverse(k)) = require!(
        (min..=max)
            .filter(|&i| scores[i].is_finite())
            .map(|i| {
                (fit::threshold(scores[i] - base), Reverse((i * p + q.phase).abs_diff(n)), Reverse(i))
            })
            .max()
    );
    if gain <= 0 {
        return Ok(None);
    }
    let mut word = buffer(3072)?;
    for unit in units[..q.left]
        .iter()
        .chain(q.motif.iter().cycle().take(k * p + q.phase))
        .chain(&units[q.right..])
    {
        if word.len() + unit.n > 3072 {
            return Ok(None);
        }
        word.resize(word.len() + unit.n, unit.c);
    }
    Ok(Some(word))
}
