//! Integrate over lengths of an uninterrupted periodic segment. Track
//! the first two raw moments as well as the mass of each phase.

use super::super::emission::Rates;

#[derive(Default, Clone, Copy)]
struct Raw {
    mass: f64,
    first: f64,
    second: f64,
}

impl Raw {
    fn extend(&mut self, from: Self, weight: f64) {
        self.mass += weight * from.mass;
        self.first += weight * (from.first + from.mass);
        self.second += weight * (from.second + 2. * from.first + from.mass);
    }
}

// Count any number of zero-emission moves, with phase indexing the
// next source symbol. One more full silent cycle increases length by
// the period. Its moments follow from the geometric series.
fn close(row: &mut [Raw], drop: f64) {
    let n = row.len() as f64;
    let mut base = Raw::default();
    for &x in row[1..].iter().chain(&row[..1]) {
        let last = base;
        base = x;
        base.extend(last, drop);
    }
    let cycle = drop.powi(row.len() as i32);
    let norm = 1. / (1. - cycle);
    let offset = n * cycle * norm;
    let square = n * n * cycle * (1. + cycle) * norm * norm;
    row[0] = Raw {
        mass: base.mass * norm,
        first: (base.first + base.mass * offset) * norm,
        second: (base.second + 2. * base.first * offset + base.mass * square) * norm,
    };
    for i in 1..row.len() {
        let prev = row[i - 1];
        row[i].extend(prev, drop);
    }
}

#[derive(Clone, Copy, Default)]
pub(super) struct Point {
    pub log_mass: f64,
    pub length: f64,
    pub variance: f64,
}

pub(super) fn integrate(
    motif: &[u8],
    phase: usize,
    obs: &[u8],
    rates: Rates,
    k: usize,
    ignore_letters: bool,
) -> Option<Point> {
    let p = motif.len();
    if p > 16 || phase >= p || rates.drop >= 1. {
        return None;
    }
    let ch = rates.kernel(k);
    let mut row = [Raw::default(); 16];
    let mut prev = row;
    let mut lag = row;
    let mut log = 0.;
    for j in 0..=obs.len() {
        if j == 0 {
            row[0].mass = 1.;
        } else {
            row[..p].fill(Raw::default());
            for i in 0..p {
                let slot = &mut row[(i + 1) % p];
                let a = if ignore_letters {
                    1. - rates.drop - rates.add
                } else {
                    ch.single(motif[i], obs[j - 1])
                };
                slot.extend(prev[i], a);
                if j >= 2 {
                    let b = if ignore_letters {
                        rates.add
                    } else {
                        ch.pair(motif[i], obs[j - 2], obs[j - 1])
                    };
                    slot.extend(lag[i], b);
                }
            }
        }
        close(&mut row[..p], rates.drop);
        let high = row[..p].iter().map(|v| v.mass).fold(0., f64::max);
        if !high.is_finite() || high < 1e-220 {
            return None;
        }
        if !(1e-30..=1e30).contains(&high) {
            let inv = high.recip();
            for x in row[..p].iter_mut().chain(&mut prev[..p]) {
                x.mass *= inv;
                x.first *= inv;
                x.second *= inv;
            }
            log += high.ln();
        }
        std::mem::swap(&mut prev, &mut lag);
        std::mem::swap(&mut row, &mut prev);
    }
    let z = prev[phase];
    if z.mass <= 1e-220 {
        return None;
    }
    let length = z.first / z.mass;
    let variance = (z.second / z.mass - length * length).max(0.);
    Some(Point { log_mass: log + z.mass.ln(), length, variance })
}

pub(super) fn agreement(points: &[Point], scatter: f64) -> (f64, f64, f64) {
    let (mut precision, mut weighted) = (0., 0.);
    for x in points {
        let weight = 1. / (x.variance + scatter);
        weighted += weight * x.length;
        precision += weight;
    }
    let size = weighted / precision;
    let penalty = points
        .iter()
        .map(|x| {
            let v = x.variance + scatter;
            (x.length - size).powi(2) / v + v.ln()
        })
        .sum::<f64>()
        + precision.ln();
    (-0.5 * penalty, size, precision)
}

#[test]
fn silent_closure_agrees_with_enumerating_steps() {
    for p in 1..=16 {
        let drop = 0.38f64;
        let mut row = vec![Raw::default(); p];
        let mut direct = row.clone();
        for (i, x) in row.iter_mut().enumerate() {
            let mass = (i + 1) as f64;
            x.mass = mass;
            for n in 0..128 {
                let y = &mut direct[(i + n) % p];
                let weight = mass * drop.powi(n as i32);
                y.mass += weight;
                y.first += weight * n as f64;
                y.second += weight * (n * n) as f64;
            }
        }
        close(&mut row, drop);
        for (x, y) in row.into_iter().zip(direct) {
            assert!((x.mass - y.mass).abs() < 1e-10);
            assert!((x.first - y.first).abs() < 1e-10);
            assert!((x.second - y.second).abs() < 1e-10);
        }
    }
}
