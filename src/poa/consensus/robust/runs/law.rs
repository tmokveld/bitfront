//! Score a local length change using the surrounding run lengths.
//! Four states represent ordinary sequence, entry, recurring lengths
//! and exit. Entry and exit allow partial runs.

use super::{BINS, Counts, Run, Scores, interior, threshold};

const LAST: usize = BINS - 1;
type Row = [f64; 4];
const TRANSITIONS: [Row; 4] =
    [[0.98, 0.02, 0., 0.], [0., 0., 1., 0.], [0., 0., 0.98, 0.02], [1., 0., 0., 0.]];

fn normalized(mut values: Row) -> Row {
    let total = values.iter().sum::<f64>();
    for x in &mut values {
        *x /= total;
    }
    values
}

fn dot(a: Row, b: Row) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

struct Model([Row; BINS]);

impl Model {
    fn fit(counts: Counts) -> Self {
        let mut full = [0.; BINS];
        for i in 1..BINS {
            let n = counts[i] as f64;
            full[i] = 0.015 + if n >= 3. { n } else { n * 0.1 };
        }
        let z = full.iter().sum::<f64>();
        let mut part = [0.; BINS];
        let mut extra = [0.; BINS];
        for (i, x) in full.iter_mut().enumerate().skip(1) {
            *x /= z;
            for p in &mut part[1..=i] {
                *p += *x / i as f64;
            }
            let mut tail = *x;
            for p in &mut extra[i + 1..] {
                *p += 0.72 * tail;
                tail *= 0.28;
            }
            extra[LAST] += tail;
        }
        let mut masses = [[0.; 4]; BINS];
        for i in 1..BINS {
            let boundary = (1. - 0.64) * full[i] + 0.64 * 0.5 * (part[i] + extra[i]);
            let ordinary = 0.995 * 0.74 * 0.26f64.powi(i as i32 - 1) + 0.005 / LAST as f64;
            masses[i] = [ordinary, boundary, full[i], boundary];
        }
        Self(masses)
    }

    fn step(&self, prior: Row, len: usize) -> Row {
        let mut next = [0.; 4];
        for (i, &p) in self.0[len.min(LAST)].iter().enumerate() {
            for (value, weight) in next.iter_mut().zip(TRANSITIONS[i]) {
                *value += p * prior[i] * weight;
            }
        }
        next
    }

    fn conditional(&self, runs: &[Run], i: usize, k: usize) -> impl Fn(&[usize]) -> f64 + '_ {
        let mut left = [0.75, 0.20, 0.05, 0.];
        for r in &runs[..i] {
            left = normalized(self.step(left, r.n));
        }
        let mut right = [1.; 4];
        for r in runs[i + k..].iter().rev() {
            let row = self.0[r.n.min(LAST)];
            right = normalized(std::array::from_fn(|j| dot(TRANSITIONS[j], right) * row[j]));
        }
        move |lengths| dot(lengths.iter().fold(left, |v, &n| self.step(v, n)), right)
    }
}

pub(super) fn adjust(runs: &[Run], s: &mut Scores, counts: Counts) {
    let index = |b| s.letters.iter().position(|&v| b == v).unwrap();
    let gain = |ratio: f64| threshold(ratio.ln().clamp(-12., 12.));
    for (i, r) in runs.iter().enumerate() {
        let n = r.n;
        if !(2..LAST).contains(&n) {
            continue;
        }
        let mut others = counts;
        if interior(runs, i) {
            others[n] -= 1;
        }
        let model = Model::fit(others);
        let prob = model.conditional(runs, i, 1);
        let reference = prob(&[n]);
        let start = r.first * s.pitch;
        s.changes[start] += gain(prob(&[n - 1]) / reference);
        s.changes[start + 1 + 2 * index(r.c)] += gain(prob(&[n + 1]) / reference);
        if let Some(next) = runs.get(i + 1)
            && (2..LAST).contains(&next.n)
        {
            let m = next.n;
            if interior(runs, i + 1) {
                others[m] -= 1;
            }
            let model = Model::fit(others);
            let prob = model.conditional(runs, i, 2);
            let reference = prob(&[n, m]);
            s.changes[(next.first - 1) * s.pitch + 2 + 2 * index(next.c)] +=
                gain(prob(&[n - 1, m + 1]) / reference);
            s.changes[next.first * s.pitch + 2 + 2 * index(r.c)] +=
                gain(prob(&[n + 1, m - 1]) / reference);
        }
    }
}
