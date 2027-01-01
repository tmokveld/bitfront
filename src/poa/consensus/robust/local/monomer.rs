//! Infer the length of a nearly constant segment from covariation
//! between span length, non-dominant bytes and outside errors. The
//! quantiles describe the fitted alternatives, with no coverage claim.

use super::super::{Result, buffer, emission::Rates};
use super::data::Data;

#[derive(Default, Clone, Copy)]
pub(super) struct Stats {
    pub l: f64,
    pub x: f64,
    pub y: f64,
    pub ll: f64,
    pub xx: f64,
    pub yy: f64,
    pub lx: f64,
    pub ly: f64,
    xy: f64,
    n: f64,
}

impl Stats {
    pub fn new(d: &Data<'_>) -> Self {
        let n = d.cuts.len() as f64;
        let letter = d.region.motif[0];
        let mut s = Self { n, ..Self::default() };
        for cut in &d.cuts {
            let l = cut.local.len() as f64;
            let x = cut.local.iter().filter(|&&c| c != letter).count() as f64;
            let y = cut.outside as f64;
            s.l += l;
            s.x += x;
            s.y += y;
            s.ll += l * l;
            s.xx += x * x;
            s.yy += y * y;
            s.lx += l * x;
            s.ly += l * y;
            s.xy += x * y;
        }
        s.l /= n;
        s.x /= n;
        s.y /= n;
        let covariance = |sum: f64, a: f64, b: f64| (sum - n * a * b) / (n - 1.);
        s.ll = covariance(s.ll, s.l, s.l).max(0.);
        s.xx = covariance(s.xx, s.x, s.x).max(0.);
        s.yy = covariance(s.yy, s.y, s.y).max(0.);
        s.lx = covariance(s.lx, s.l, s.x);
        s.ly = covariance(s.ly, s.l, s.y);
        s.xy = covariance(s.xy, s.x, s.y);
        s
    }

    // The common intensity has mean one and variance v. Project the
    // implied length and mismatch moments onto standardized flank noise.
    fn profile(&self, n: f64, marks: f64, p: Rates, k: f64, v: f64, rho: f64) -> (f64, f64) {
        let delta = p.add - p.drop;
        let novel = p.add * (1. - p.copy) * (1. - 1. / k);
        let repeat = p.add * (1. - (1. - p.copy) / k);
        let lost = p.drop + p.sub / (k - 1.);
        let pos = p.sub + novel;
        let alt = repeat - lost;
        let plain = n - marks;
        let dx = n * delta;
        let dy = plain * pos + marks * alt;
        let u2 = 1. + v;
        let noise = marks + dy;
        let vl = n * (p.add + p.drop - u2 * delta * delta) + v * dx * dx;
        let cov = plain * novel + marks * (repeat + p.drop) - u2 * delta * dy + v * dx * dy;
        let vx = plain * (pos - u2 * pos * pos) + marks * (repeat + lost - u2 * alt * alt) + v * dy * dy;
        let predicted = (v * rho).sqrt();
        let hl = (n + dx - n) * predicted;
        let hx = (noise - marks) * predicted;
        let ol = self.ly / self.yy.max(1.).sqrt();
        let ox = self.xy / self.yy.max(1.).sqrt();
        let ll = self.ll + hl * (hl - 2. * ol);
        let lx = self.lx + hl * hx - hl * ox - hx * ol;
        let xx = self.xx + hx * (hx - 2. * ox);
        let a = vl + 2. - hl * hl;
        let b = cov - hl * hx;
        let c = vx + 1. - hx * hx;
        let det = a * c - b * b;
        let score = (self.n - 1.) * ((ll * c + xx * a - 2. * lx * b) / det + det.ln());
        let scale = 1.5 + vx / self.n + 0.3 * marks + (0.07 * noise).powi(2);
        let cost = (noise - self.x).powi(2) / scale + scale.ln();
        (-0.5 * (score + cost), (a / self.n).sqrt())
    }
}

pub(super) fn quantiles(d: &Data<'_>, obs: Stats) -> Result<Option<[f64; 7]>> {
    let mut high = f64::NEG_INFINITY;
    let common = (1. - obs.y.max(1.) / obs.yy.max(1.)).clamp(0., 0.94);
    // One nominal model and 25 splits, each with one fixed and 100
    // varying total rates. Explore six variances and two correlations.
    let mut modes = buffer((1 + 25 * 101) * 12)?;
    let mut consider = |category: usize, prior: f64, rates: Rates| {
        let n = obs.l / (1. + rates.add - rates.drop);
        if !(18.0..=3200.).contains(&n) || n < d.disruptions as f64 {
            return;
        }
        for variance in [0., 0.0075, 0.025, 0.055, 0.10, 0.17] {
            for (rho, shift) in [(0., -1.2), (common, 0.)] {
                let (e, sd) =
                    obs.profile(n, d.disruptions as f64, rates, d.letters as f64, variance, rho);
                let log = e + prior.ln() + shift;
                if log.is_finite() && sd.is_finite() {
                    high = high.max(log);
                    modes.push((category, n, log, sd));
                }
            }
        }
    };
    let p = d.expected;
    let gaps = p.add + p.drop;
    consider(0, 0.20, p);
    for i in 0..25 {
        let fraction = (0.5 + i as f64) / 25.;
        let split =
            |h: f64, sub, copy| Rates { add: h * fraction, drop: h * (1. - fraction), sub, copy, ..p };
        consider(1, 0.40 / 25., split(gaps, p.sub, p.copy));
        for scale in [0.52, 0.78, 1., 1.24, 1.55] {
            let x = ((gaps + p.sub) * scale).min(0.42);
            for part in [0.28, 0.50, 0.70, 0.85, 0.96] {
                for copy in [p.copy, 0.12, 0.55, 0.88] {
                    consider(2, 0.40 / 2500., split(x * part, x * (1. - part), copy));
                }
            }
        }
    }
    if modes.is_empty() {
        return Ok(None);
    }
    let mut sums = [0.; 3];
    let mut points = buffer(modes.len() * 3)?;
    for (group, n, log, sd) in modes {
        let weight = (log - high).exp();
        sums[group] += weight;
        let e = (sd * sd + 1. + (0.007 * n).powi(2)).sqrt() * std::f64::consts::SQRT_2;
        for (size, mass) in [(n, 0.5 * weight), (n - e, 0.25 * weight), (n + e, 0.25 * weight)] {
            points.push((size, points.len(), mass));
        }
    }
    points.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let total = sums.iter().sum::<f64>();
    let levels = [0.025, 0.10, 0.25, 0.5, 0.75, 0.90, 0.975];
    let mut q = [0.; 7];
    let (mut cumulative, mut i) = (0., 0);
    for (size, _, mass) in points {
        cumulative += mass;
        while i < q.len() && cumulative >= levels[i] * total {
            q[i] = size;
            i += 1;
        }
        if i == q.len() {
            return Ok(Some(q));
        }
    }
    Ok(None)
}
