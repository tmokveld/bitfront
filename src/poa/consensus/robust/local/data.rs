//! Locate the repeat independently in each read using the flanks.
//! Estimate length agreement across a grid of directional gap rates.

use super::super::{
    Reads, Result, alphabet, buffer, collect, distance,
    emission::{Rates, Workspace},
    fit,
    period::Region,
    repeat,
};
use super::length::{Point, agreement, integrate};

#[derive(Clone, Copy)]
pub(super) struct Cut<'a> {
    pub local: &'a [u8],
    pub outside: usize,
    pub scale: f64,
}

pub(super) struct Data<'a> {
    pub cuts: Vec<Cut<'a>>,
    pub region: Region,
    pub letters: usize,
    pub expected: Rates,
    pub disruptions: usize,
}

// A length estimate is floating point. Check it before converting a
// copy count back to bytes, including on 32-bit targets.
pub(super) fn round(region: &Region, x: f64, minimum: usize) -> Result<usize> {
    let p = region.motif.len();
    let copies = ((x - region.phase as f64) / p as f64).round().max(minimum as f64) as usize;
    let size = copies.saturating_mul(p).saturating_add(region.phase);
    super::super::limit(size, super::super::MAX_WORK, "bytes in a repeat estimate")?;
    Ok(size)
}

pub(super) struct Solution {
    pub rates: Rates,
    pub log: f64,
    pub size: f64,
    precision: f64,
    pub slip: f64,
}

pub(super) struct Grid {
    pub uniform: Solution,
    pub preferred: Solution,
    pub size: f64,
    pub sd: f64,
    pub gain: f64,
}

impl<'a> Data<'a> {
    pub fn new(w: &[u8], reads: &'a Reads, expected: Rates, region: Region) -> Result<Option<Self>> {
        let letters = alphabet(reads)?.len();
        if letters < 2 {
            return Ok(None);
        }
        let right = collect(w[region.right..].iter().rev().copied())?;
        let mut cuts = buffer(reads.len())?;
        let mut total = 0;
        for r in reads {
            let (i, a) = repeat::cut(&w[..region.left], r)?;
            let (j, b) = repeat::cut(&right, &collect(r.iter().rev().copied())?)?;
            if i + j + 24 > r.len() {
                return Ok(None);
            }
            cuts.push(Cut { local: &r[i..r.len() - j], outside: a + b, scale: 1. });
            total += a + b;
        }
        let mean = total as f64 / reads.len() as f64;
        let var = cuts.iter().map(|c| (c.outside as f64 - mean).powi(2)).sum::<f64>()
            / (reads.len() - 1) as f64;
        let shrink = (1. - mean.max(1.) / var.max(1.)).clamp(0., 0.9);
        for cut in &mut cuts {
            cut.scale = (1. + shrink * (cut.outside as f64 / mean.max(1.) - 1.)).clamp(0.3, 2.);
        }
        let nearest = round(&region, region.length() as f64, 0)?;
        let disruptions = distance(w, &region.rewrite(w, nearest)?)?;
        Ok(Some(Self { cuts, region, letters, expected, disruptions }))
    }

    pub fn support(&self, rates: Rates) -> Option<Solution> {
        let mut points = [Point::default(); 64];
        let points = points.get_mut(..self.cuts.len())?;
        let r = &self.region;
        for (x, c) in points.iter_mut().zip(&self.cuts) {
            let p = fit::individual(rates, c.scale);
            *x = integrate(&r.motif, r.phase, c.local, p, self.letters, false)?;
            x.log_mass -= integrate(&r.motif, r.phase, c.local, p, self.letters, true)?.log_mass;
        }
        let score = points.iter().map(|x| x.log_mass).sum::<f64>();
        let p = r.motif.len() as f64;
        let mut best = None;
        for slip in [0., 0.5, 1., 2., 4.] {
            let (gain, size, precision) = agreement(points, 0.8 + (slip * p).powi(2));
            let log = score + gain;
            if best.as_ref().is_none_or(|v: &Solution| v.log < log) {
                best = Some(Solution { log, rates, size, precision, slip });
            }
        }
        best
    }

    pub fn estimate(&self, divisions: usize) -> Result<Option<Grid>> {
        let mut grid = buffer(divisions)?;
        let p = self.expected;
        let gaps = p.add + p.drop;
        let uniform = require!(self.support(p));
        let mut high = f64::NEG_INFINITY;
        for i in 0..divisions {
            let add = gaps * (i as f64 + 0.5) / divisions as f64;
            let v = require!(self.support(Rates { add, drop: gaps - add, ..p }));
            high = high.max(v.log);
            grid.push(v);
        }
        let weights = collect(grid.iter().map(|v| (v.log - high).exp()))?;
        let norm = weights.iter().sum::<f64>();
        let weighted = |field: fn(&Solution) -> f64| {
            grid.iter().zip(&weights).map(|(x, p)| p * field(x)).sum::<f64>() / norm
        };
        let size = weighted(|x| x.size);
        let variance = grid
            .iter()
            .zip(&weights)
            .map(|(x, p)| p * ((x.size - size).powi(2) + 1. / x.precision))
            .sum::<f64>()
            / norm;
        let add = weighted(|x| x.rates.add);
        let gain = high - uniform.log + (norm / divisions as f64).ln();
        let preferred = require!(self.support(Rates { add, drop: gaps - add, ..p }));
        Ok(Some(Grid { uniform, preferred, size, sd: variance.sqrt(), gain }))
    }

    pub fn continuity(&self, w: &[u8], grid: &Grid) -> Result<Option<f64>> {
        let r = &self.region;
        let middle = &w[r.left..r.right];
        let len = round(r, grid.size, 0)?;
        let alt = collect(r.motif.iter().copied().cycle().take(len))?;
        let mut tmp = Workspace::default();
        let mut delta = 0.;
        for c in &self.cuts {
            let mut score = |word: &[u8], rates| {
                tmp.likelihood(word, c.local, 48, fit::individual(rates, c.scale).kernel(self.letters))
            };
            delta +=
                require!(score(&alt, grid.preferred.rates)?) - require!(score(middle, self.expected)?);
        }
        Ok(Some(delta))
    }
}

#[test]
fn copy_counts_keep_the_phase_and_refuse_excess_size() {
    use super::super::{MAX_WORK, RobustLimit};

    let mut region = Region { motif: b"ABC".to_vec(), left: 0, right: 0, phase: 2, covered: 0 };
    assert_eq!(round(&region, 1., 0).unwrap(), 2);
    assert_eq!(round(&region, 6.4, 0).unwrap(), 5);
    assert_eq!(round(&region, -1., 4).unwrap(), 14);
    assert_eq!(round(&region, MAX_WORK as f64, 0).unwrap(), MAX_WORK);
    for x in [(MAX_WORK + 3) as f64, f64::MAX, f64::INFINITY] {
        assert!(matches!(round(&region, x, 0), Err(RobustLimit { limit: MAX_WORK, .. })));
    }
    region.phase = 0;
    assert!(round(&region, 0., usize::MAX).is_err());
}
