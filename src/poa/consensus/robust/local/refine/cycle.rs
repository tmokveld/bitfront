//! Estimate gap and substitution frequencies within the repeat.
//! A row ends at an observed prefix. Its columns identify the next
//! motif position, so its size is independent of the repeat count.

use super::super::super::{Result, emission::Rates, filled, fit, repeat};
use super::super::data::{Data, Solution};

#[derive(Default)]
struct Events {
    single: f64,
    sub: f64,
    add: f64,
    drop: f64,
    copy: f64,
}

impl Events {
    fn size(&self) -> f64 {
        self.single + self.add + self.drop
    }

    fn rates(&self, prior: Rates, weight: f64) -> Rates {
        let mean = |sum: f64, n: f64, base: f64| (sum + weight * base) / (n + weight);
        let n = self.size();
        let add = mean(self.add, n, prior.add);
        let drop = mean(self.drop, n, prior.drop);
        let sub = mean(self.sub, n, prior.sub);
        let scale = (0.56 / (add + drop + sub)).min(1.);
        Rates {
            add: (add * scale).clamp(0.001, 0.45),
            drop: (drop * scale).clamp(0.001, 0.45),
            sub: (sub * scale).max(0.001),
            copy: mean(self.copy, self.add, prior.copy * 0.5 + 0.10),
            first: prior.first,
        }
    }
}

#[derive(Default)]
struct Scratch {
    prefix: Vec<f64>,
    scales: Vec<f64>,
}

impl Scratch {
    fn count(&mut self, d: &Data<'_>, read: &[u8], rates: Rates) -> Result<Option<Events>> {
        let motif = &d.region.motif;
        let p = motif.len();
        let end = d.region.phase;
        if p > 16 || end >= p || rates.drop >= 1. {
            return Ok(None);
        }
        let ch = rates.kernel(d.letters);
        let wrap = 1. / (1. - rates.drop.powi(p as i32));
        let n = read.len();
        // At most 3,073 rows of up to 16 phases. A pair skips one
        // normalization, which must be restored before adding masses.
        let f = &mut self.prefix[..(n + 1) * p];
        let s = &mut self.scales;
        f[..p].fill(0.);
        f[0] = 1.;
        for i in 0..=n {
            let (earlier, later) = f.split_at_mut(i * p);
            let row = &mut later[..p];
            if i > 0 {
                for (j, &b) in motif.iter().enumerate() {
                    let mut mass = earlier[(i - 1) * p + j] * ch.single(b, read[i - 1]);
                    if i > 1 {
                        mass +=
                            earlier[(i - 2) * p + j] * ch.pair(b, read[i - 2], read[i - 1]) / s[i - 1];
                    }
                    row[(j + 1) % p] = mass;
                }
            }
            repeat::close(row, rates.drop, wrap, false);
            let total = row.iter().sum::<f64>();
            if !total.is_finite() || total < 1e-128 {
                return Ok(None);
            }
            for x in row {
                *x /= total;
            }
            s[i] = total;
        }
        let tail = f[n * p + end];
        if tail < 1e-125 {
            return Ok(None);
        }

        // Split at one marked event. For a deletion, the suffix can
        // itself start with further deletions at this same observed cut.
        let mut count = Events::default();
        let (mut one, mut two) = ([0.; 16], [0.; 16]);
        for i in (0..=n).rev() {
            let row = &f[i * p..][..p];
            let mut back = [0.; 16];
            if i == n {
                back[end] = 1. / tail;
            } else {
                for (j, &b) in motif.iter().enumerate() {
                    let next = (j + 1) % p;
                    let single = one[next] * ch.single(b, read[i]) / s[i + 1];
                    back[j] = single;
                    count.single += row[j] * single;
                    if b != read[i] {
                        count.sub += row[j] * single;
                    }
                    if i + 1 < n {
                        let rest = two[next] / (s[i + 1] * s[i + 2]);
                        let pair = rest * ch.pair(b, read[i], read[i + 1]);
                        back[j] += pair;
                        count.add += row[j] * pair;
                        if b == read[i] && b == read[i + 1] {
                            count.copy += row[j] * rest * 0.99 * rates.add * rates.copy;
                        }
                    }
                }
            }
            repeat::close(&mut back[..p], rates.drop, wrap, true);
            for j in 0..p {
                count.drop += row[j] * rates.drop * back[(j + 1) % p];
            }
            two = one;
            one = back;
        }
        let emitted = count.single + 2. * count.add;
        Ok((count.size().is_finite() && (emitted - n as f64).abs() <= 1e-6).then_some(count))
    }
}

pub(super) fn fit(d: &Data<'_>, start: Rates, steps: usize, weight: f64) -> Result<Option<Solution>> {
    let n = require!(d.cuts.iter().map(|c| c.local.len()).max()) + 1;
    let mut scratch = Scratch { prefix: filled(n * d.region.motif.len(), 0.)?, scales: filled(n, 1.)? };
    let mut rates = start;
    for i in 0..=steps {
        let mut sum = Events::default();
        for c in &d.cuts {
            let x = require!(scratch.count(d, c.local, fit::individual(rates, c.scale))?);
            sum.single += x.single;
            sum.add += x.add;
            sum.drop += x.drop;
            sum.sub += x.sub;
            sum.copy += x.copy;
        }
        if i < steps {
            rates = sum.rates(start, weight);
        }
    }
    Ok(d.support(rates))
}

#[test]
fn counting_marked_events_agrees_with_the_forward_length_moment() {
    use super::super::{Region, length::integrate};

    let rates = Rates { add: 0.16, drop: 0.24, sub: 0.08, copy: 0.4, first: 0.6 };
    let mut scratch = Scratch { prefix: vec![0.; 64], scales: vec![1.; 16] };
    for motif in [b"A".as_slice(), b"AB", b"BAA", b"ABBA"] {
        for phase in 0..motif.len() {
            let d = Data {
                cuts: Vec::new(),
                region: Region { left: 0, right: 0, motif: motif.to_vec(), phase, covered: 0 },
                letters: 2,
                expected: rates,
                disruptions: 0,
            };
            for read in [b"".as_slice(), b"A", b"BAAB", b"AABBABA"] {
                let mean = integrate(motif, phase, read, rates, 2, false).unwrap().length;
                let events = scratch.count(&d, read, rates).unwrap().unwrap();
                assert!((mean - events.size()).abs() < 1e-10);
                assert!((events.single + 2. * events.add - read.len() as f64).abs() < 1e-10);
            }
        }
    }
}
