//! Mix possible error rates and uncertainty in the repeat boundaries.
//! For a fixed rate and read, approximate the conditional length law
//! by a normal with the same first two moments.

use super::super::super::{Result, buffer, collect, emission::Rates, fit, push};
use super::super::{
    data::{Data, Solution},
    length::{self, Point},
};
use super::{Lengths, Trial, cycle, rounded};

const LEVELS: [f64; 7] = [0.46, 0.64, 0.82, 1., 1.18, 1.36, 1.54];

fn log_sum(terms: [f64; 7]) -> f64 {
    let high = terms.into_iter().fold(f64::NEG_INFINITY, f64::max);
    if !high.is_finite() {
        return high;
    }
    high + terms.into_iter().map(|x| (x - high).exp()).sum::<f64>().ln()
}

fn distribution(d: &Data<'_>, rates: Rates) -> Result<Option<Vec<[Point; 7]>>> {
    let mean = d.cuts.iter().map(|x| x.outside as f64).sum::<f64>() / d.cuts.len() as f64;
    let r = &d.region;
    let mut tables = buffer(d.cuts.len())?;
    for cut in &d.cuts {
        let mut row = [Point::default(); 7];
        for (pt, level) in row.iter_mut().zip(LEVELS) {
            let law = fit::individual(rates, level);
            *pt = require!(length::integrate(&r.motif, r.phase, cut.local, law, d.letters, false));
            pt.log_mass += cut.outside as f64 * level.ln() - mean * (level - 1.);
        }
        tables.push(row);
    }
    Ok(Some(tables))
}

#[derive(Clone, Copy)]
struct Normal {
    length: f64,
    log: f64,
    precision: f64,
}

impl Normal {
    fn at(self, len: f64) -> f64 {
        self.log - self.precision * (len - self.length).powi(2)
    }
}

struct Entry {
    log: f64,
    size: usize,
    order: usize,
    shared: bool,
    narrow: bool,
}

struct Summary {
    mean: f64,
    low: usize,
    median: usize,
    high: usize,
    shared: bool,
    narrow: bool,
}

#[derive(Default)]
struct Grid(Vec<Entry>);

impl Grid {
    // Up to 7 starts, 8 dispersion settings and 191 lengths per setting.
    fn add(&mut self, d: &Data<'_>, law: &Solution, bonus: Option<f64>) -> Result<Option<()>> {
        let p = d.region.motif.len();
        let tables = require!(distribution(d, law.rates)?);
        let center = (law.size / p as f64).round() as usize;
        let width = (30 + center / 10).min(95);
        let left = center.saturating_sub(width).max(1);
        let right = center.saturating_add(width).min(3072 / p);
        if left > right {
            return Ok(None);
        }
        for spread in [0.07, 0.23] {
            let mut prior = LEVELS.map(|x| -0.5 * ((x - 1.) / spread).powi(2));
            let norm = log_sum(prior);
            for cost in &mut prior {
                *cost -= norm;
            }
            for slip in [0., 1.5, 4., 8.] {
                let extra = 1. + (slip * p as f64).powi(2);
                let normals = collect(tables.iter().map(|row| {
                    std::array::from_fn(|j| {
                        let pt = row[j];
                        let variance = pt.variance + extra;
                        Normal {
                            length: pt.length,
                            precision: 0.5 / variance,
                            log: pt.log_mass + prior[j] - 0.5 * variance.ln(),
                        }
                    })
                }))?;
                for k in left..=right {
                    let size = k * p + d.region.phase;
                    let log =
                        normals.iter().map(|row| log_sum(row.map(|x| x.at(size as f64)))).sum::<f64>();
                    let order = self.0.len();
                    push(
                        &mut self.0,
                        Entry {
                            log: log + bonus.unwrap_or(0.),
                            size,
                            order,
                            shared: bonus.is_some(),
                            narrow: slip <= 1.5,
                        },
                    )?;
                }
            }
        }
        Ok(Some(()))
    }

    fn summarize(&mut self, temperature: f64) -> Option<Summary> {
        self.0.sort_unstable_by_key(|v| (v.size, v.order));
        let best = self.0.iter().max_by_key(|v| fit::threshold(v.log))?;
        let mass = |v: &Entry| ((v.log - best.log) / temperature).exp();
        let norm = self.0.iter().map(mass).sum::<f64>();
        if !norm.is_finite() || norm <= 0. {
            return None;
        }
        let (mut cumulative, mut mean) = (0., 0.);
        let mut quantiles = [0; 3];
        let probs = [0.10, 0.5, 0.90];
        let mut j = 0;
        for v in &self.0 {
            let weight = mass(v) / norm;
            cumulative += weight;
            mean += weight * v.size as f64;
            while j < probs.len() && cumulative >= probs[j] {
                quantiles[j] = v.size;
                j += 1;
            }
        }
        let [low, median, high] = quantiles;
        (cumulative >= 0.975).then_some(Summary {
            mean,
            low,
            median,
            high,
            shared: best.shared,
            narrow: best.narrow,
        })
    }
}

pub(super) fn lengths(t: &Trial<'_>, base: Rates) -> Result<Option<Lengths>> {
    let d = &t.data;
    let mut grid = Grid::default();
    for x in &t.fits {
        require!(grid.add(d, x, None)?);
    }
    for start in [
        Rates { add: 0.10, drop: 0.045, sub: 0.11, copy: 0.25, first: 0.5 },
        Rates { add: 0.035, drop: 0.06, sub: 0.035, copy: 0.65, first: 0.5 },
    ] {
        let law = require!(cycle::fit(d, start, 8, 25.)?);
        require!(grid.add(d, &law, None)?);
    }
    // When the winning model needs little extra spread, also consider
    // the whole-read rates and a partial local fit starting there.
    if require!(grid.summarize(1.)).narrow {
        let n = (d.region.length() * d.cuts.len()) as f64;
        for (steps, credit) in [(0, 1.), (4, 0.5)] {
            if let Some(law) = cycle::fit(d, base, steps, n * 0.15)? {
                grid.add(d, &law, Some(credit * 0.75 * n.ln()))?;
            }
        }
    }
    let direct = require!(grid.summarize(1.));
    let soft = require!(grid.summarize(4.));
    Ok(Some(Lengths {
        median: direct.median,
        inner: soft.median,
        low: soft.low,
        high: soft.high,
        mean: rounded(&d.region, soft.mean),
        shared: direct.shared,
    }))
}
