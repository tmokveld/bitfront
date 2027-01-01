//! Persistent deletions and runs of extra observed bytes, with a
//! geometric tail on each side of a surviving draft byte.

use super::super::{
    Consensus, Estimate, Graph, InputTooLong, Reads, Result, alphabet, buffer, copy,
    emission::{Scores, gain},
    fit, reset, segments,
};
use crate::{Op, Run, affine::Mode};

#[derive(Default, Clone, Copy)]
struct Counts {
    bytes: f64,
    deleted: f64,
    after: f64,
    extended: f64,
    extra: f64,
    starts: f64,
    changes: f64,
    first: f64,
}

impl Counts {
    fn add(&mut self, x: Self, weight: f64) {
        self.bytes += x.bytes * weight;
        self.deleted += x.deleted * weight;
        self.after += x.after * weight;
        self.extended += x.extended * weight;
        self.extra += x.extra * weight;
        self.starts += x.starts * weight;
        self.changes += x.changes * weight;
        self.first += x.first * weight;
    }

    fn observe(&mut self, runs: &[Run]) {
        for run in runs {
            let n = run.len as f64;
            if run.op != Op::Insert {
                self.bytes += n;
            }
            match run.op {
                Op::Match => {}
                Op::Mismatch => self.changes += n,
                Op::Delete => {
                    self.deleted += n;
                    self.extended += n - 1.;
                    self.after += n;
                }
                Op::Insert => {
                    self.starts += 1.;
                    self.extra += n;
                    self.first += 0.5;
                }
            }
        }
        if runs.iter().rev().find(|r| r.op != Op::Insert).is_some_and(|r| r.op == Op::Delete) {
            self.after -= 1.;
        }
    }

    fn kernel(self, size: usize) -> Kernel {
        let aligned = (self.bytes - self.deleted).max(0.);
        let open = ((self.deleted - self.extended + 0.8) / ((self.bytes - self.after).max(0.) + 18.))
            .clamp(0.0001, 0.38);
        let extend = ((self.extended + 0.5) / (self.after + 2.)).clamp(0.01, 0.97);
        let insert = ((self.starts + 0.8) / (aligned + 18.)).clamp(0.0001, 0.38);
        let more = ((self.extra - self.starts + 0.5) / (self.extra + 2.)).clamp(0.01, 0.97);
        let sub = ((self.changes + 0.9) / (aligned + 14.)).clamp(0.0003, 0.36);
        let first = ((self.first + 1.) / (self.starts + 2.)).clamp(0.02, 0.98);
        let k = size as f64;
        let packet = insert * (1. - more) / k;
        Kernel {
            open,
            extend,
            tail: more / k,
            same: 1. - sub,
            other: sub / (k - 1.),
            single: 1. - insert,
            left: packet * first,
            right: packet * (1. - first),
        }
    }
}

#[derive(Clone, Copy)]
struct Kernel {
    open: f64,
    extend: f64,
    tail: f64,
    same: f64,
    other: f64,
    single: f64,
    left: f64,
    right: f64,
}

impl Kernel {
    fn emit(self, x: u8, y: u8) -> f64 {
        if x == y { self.same } else { self.other }
    }
}

#[derive(Clone, Copy, Default)]
struct State {
    kept: f64,
    lost: f64,
}

impl State {
    fn deletion(self, c: Kernel) -> f64 {
        self.kept * c.open + self.lost * c.extend
    }
    fn survives(self, c: Kernel) -> f64 {
        self.kept * (1. - c.open) + self.lost * (1. - c.extend)
    }
}

#[derive(Clone, Copy)]
struct Row<'a> {
    lo: usize,
    data: &'a [State],
}

impl Row<'_> {
    fn at(self, j: usize) -> State {
        self.data.get(j.wrapping_sub(self.lo)).copied().unwrap_or_default()
    }
}

fn normalize(row: &mut [State]) -> Option<f64> {
    let scale = row.iter().map(|s| s.kept.max(s.lost)).fold(0., f64::max);
    if scale < 1e-235 || !scale.is_finite() {
        return None;
    }
    let inv = 1. / scale;
    for s in row {
        s.kept *= inv;
        s.lost *= inv;
    }
    Some(scale)
}

#[derive(Default)]
struct Work {
    rows: Vec<State>,
    offsets: Vec<usize>,
    later: Vec<State>,
    here: Vec<State>,
}

const K: usize = 8;

struct Observation<'a> {
    read: &'a [u8],
    index: [usize; 256],
    size: usize,
    kernel: Kernel,
}

impl Observation<'_> {
    // Sum all transitions over one symbol. Each suffix sum represents
    // a geometric series of packets. With a current symbol, also
    // produce the backward row and unnormalized substitution counts.
    fn block(
        &self,
        f: Row<'_>,
        suffix: Row<'_>,
        current: usize,
        out: &mut [State],
    ) -> ([f64; K], f64, Counts) {
        let c = self.kernel;
        let width = f.data.len();
        let mut total = 0.;
        let mut matches = [0.; K];
        let mut values = [0.; K];
        let mut counts = Counts::default();
        let mut omit = 0.;
        for j in (f.lo..suffix.lo + width).rev() {
            if j + 1 < self.read.len() {
                let point = suffix.at(j + 2).kept;
                total = total * c.tail + point;
                for value in &mut matches[..self.size] {
                    *value *= c.tail;
                }
                matches[self.index[self.read[j + 1] as usize]] += point;
            }
            if j >= f.lo + width {
                continue;
            }
            let x = f.data[j - f.lo];
            let y = suffix.at(j);
            let kept = x.survives(c);
            let gap = x.deletion(c) * y.lost;
            let single = c.single * suffix.at(j + 1).kept;
            let front = c.left * total;
            let observed = self.read.get(j).map_or(K, |&b| self.index[b as usize]);
            let mut continuation = 0.;
            for k in 0..self.size {
                let last = c.right * (c.other * total + (c.same - c.other) * matches[k]);
                let e = if observed == k { c.same } else { c.other };
                let mass = (single + front) * e + last;
                values[k] += gap + kept * mass;
                if k == current {
                    continuation = mass;
                    counts.first += kept * front * e;
                    counts.starts += kept * (front * e + last);
                    let mismatch = if observed == k { 0. } else { single + front };
                    counts.changes +=
                        kept * c.other * (mismatch + c.right * (total - matches[k]).max(0.));
                }
            }
            if current < self.size {
                let state = State {
                    kept: c.open * y.lost + (1. - c.open) * continuation,
                    lost: c.extend * y.lost + (1. - c.extend) * continuation,
                };
                out[j - f.lo] = state;
                counts.deleted += gap;
                counts.extended += x.lost * c.extend * y.lost;
                counts.after += x.lost * state.lost;
                omit += x.kept * y.kept + x.lost * y.lost;
            }
        }
        (values, omit, counts)
    }
}

impl Work {
    fn forward(&mut self, w: &[u8], r: &[u8], h: usize, c: Kernel) -> Result<Option<f64>> {
        let (m, n) = (w.len(), r.len());
        let width = (2 * h + 1).min(n + 1);
        reset(&mut self.rows, width * (m + 1), State::default())?;
        reset(&mut self.offsets, m + 1, 0)?;
        for (i, lo) in self.offsets.iter_mut().enumerate() {
            *lo = (i * n / m).saturating_sub(h).min(n + 1 - width);
        }
        self.rows[0].kept = 1.;
        let mut scale = 0.;
        for (i, &a) in w.iter().enumerate() {
            let lo = self.offsets[i + 1];
            let (before, next) = self.rows[i * width..].split_at_mut(width);
            let prev = Row { lo: self.offsets[i], data: before };
            let row = &mut next[..width];
            let (mut left, mut right) = (0., 0.);
            for j in prev.lo..lo + width {
                if j >= 2 {
                    let p = prev.at(j - 2).survives(c);
                    left = c.tail * left + p * c.emit(a, r[j - 2]);
                    right = c.tail * right + p;
                }
                if j < lo {
                    continue;
                }
                row[j - lo].lost = prev.at(j).deletion(c);
                if j > 0 {
                    row[j - lo].kept = c.left * left
                        + c.emit(a, r[j - 1])
                            * (c.single * prev.at(j - 1).survives(c) + c.right * right);
                }
            }
            scale += require!(normalize(row)).ln();
        }
        let last = self.rows.last().unwrap();
        let z = last.kept + last.lost;
        if z < 1e-235 || !z.is_finite() {
            return Ok(None);
        }
        Ok(Some(scale + z.ln()))
    }

    fn score(
        &mut self,
        w: &[u8],
        r: &[u8],
        h: usize,
        c: Kernel,
        scores: &mut Scores,
    ) -> Result<Option<Counts>> {
        let size = scores.letters.len();
        let mut index = [K; 256];
        for (j, &b) in scores.letters.iter().enumerate() {
            index[b as usize] = j;
        }
        let obs = Observation { read: r, size, index, kernel: c };
        require!(self.forward(w, r, h, c)?);
        let width = (2 * h + 1).min(r.len() + 1);
        reset(&mut self.later, width, State::default())?;
        reset(&mut self.here, width, State::default())?;
        self.later[width - 1] = State { kept: 1., lost: 1. };
        let mut counts = Counts::default();
        for i in (0..=w.len()).rev() {
            let f = Row { lo: self.offsets[i], data: &self.rows[i * width..][..width] };
            let row = &mut scores.changes[i * scores.pitch..][..scores.pitch];
            let z = if i < w.len() {
                let current = index[w[i] as usize];
                let next = Row { lo: self.offsets[i + 1], data: &self.later };
                let (values, remove, info) = obs.block(f, next, current, &mut self.here);
                let z = values[current];
                if z < 1e-235 || !z.is_finite() {
                    return Ok(None);
                }
                counts.add(info, 1. / z);
                row[0] += gain(remove, z);
                for j in 0..size {
                    row[2 + 2 * j] += gain(values[j], z);
                }
                std::mem::swap(&mut self.later, &mut self.here);
                z
            } else {
                let last = f.at(r.len());
                last.kept + last.lost
            };
            let same = Row { lo: f.lo, data: &self.later };
            let (values, _, _) = obs.block(f, same, K, &mut []);
            for j in 0..size {
                row[1 + 2 * j] += gain(values[j], z);
            }
            require!(normalize(&mut self.later));
        }
        counts.bytes = w.len() as f64;
        counts.extra = (r.len() as f64 + counts.deleted - counts.bytes).max(0.);
        Ok(Some(counts))
    }
}

pub(super) fn estimate(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    reads: &Reads,
) -> Result<Option<Estimate>> {
    let letters = alphabet(reads)?;
    if letters.len() < 2 {
        return Ok(None);
    }
    let bytes = reads.iter().map(Vec::len).sum::<usize>();
    let drift = |v: &Consensus| bytes.abs_diff(reads.len() * v.sequence.len());
    let start = if drift(old) > drift(cap) { old } else { cap };
    let mut w = copy(&start.sequence)?;
    let mut counts = Counts::default();
    let mut aligner = segments::pair()?;
    for r in reads {
        let path = aligner.align(r, &w, Mode::Global).map_err(|_| InputTooLong)?;
        counts.observe(&path.runs);
    }
    let e = (counts.deleted + counts.extra + counts.changes) / reads.len() as f64;
    let gap =
        (counts.deleted + counts.extra + 1.) / (counts.deleted - counts.extended + counts.starts + 1.);
    let h = 12 + ((e * gap).sqrt() as usize).min(50);
    let mut work = Work::default();
    let mut visited = buffer(8)?;
    for step in 0..8 {
        if w.is_empty() || w.len() > 3072 {
            return Ok(None);
        }
        let mut votes = Scores::new(&w, &letters, Vec::new())?;
        let kernel = counts.kernel(letters.len());
        counts = Counts::default();
        for r in reads {
            counts.add(require!(work.score(&w, r, h, kernel, &mut votes)?), 1.);
        }
        if let Some(next) = fit::apply(&w, &votes, 11, 0.9, &[])? {
            if visited.contains(&next) {
                break;
            }
            visited.push(std::mem::replace(&mut w, next));
        } else if step >= 2 {
            break;
        }
    }
    Ok(Some(Estimate::projected(g, w, old, cap)?))
}

#[test]
fn packet_probabilities_and_edits_match_all_partitions() {
    // Give each template byte a whole contiguous piece of the read.
    // A surviving byte may appear at either end of a long piece.
    fn mass(w: &[u8], r: &[u8], gap: bool, k: Kernel) -> f64 {
        let Some((&b, rest)) = w.split_first() else { return f64::from(r.is_empty()) };
        let delete = if gap { k.extend } else { k.open };
        let mut z = delete * mass(rest, r, true, k);
        for i in 1..=r.len() {
            let first = k.emit(b, r[0]);
            let p = if i == 1 {
                k.single * first
            } else {
                (k.left * first + k.right * k.emit(b, r[i - 1])) * k.tail.powi(i as i32 - 2)
            };
            z += (1. - delete) * p * mass(rest, &r[i..], false, k);
        }
        z
    }
    let k = Kernel {
        open: 0.125,
        extend: 0.63,
        tail: 0.3,
        single: 0.75,
        same: 0.91,
        other: 0.09,
        left: 0.03,
        right: 0.02,
    };
    let mut work = Work::default();
    for mut code in 2..32usize {
        let mut word = Vec::new();
        while code > 1 {
            word.push((code % 2) as u8);
            code /= 2;
        }
        for r in [&[][..], &[1], &[0, 0], &[0, 1, 1], &[1, 0, 0, 1], &[1, 1, 0, 0, 0, 1]] {
            let z = mass(&word, r, false, k);
            let got = work.forward(&word, r, 10, k).unwrap().unwrap();
            assert!((got - z.ln()).abs() < 1e-11);
            let mut scores = Scores::new(&word, &[0, 1], Vec::new()).unwrap();
            let counts = work.score(&word, r, 10, k, &mut scores).unwrap().unwrap();
            assert!((counts.bytes - counts.deleted + counts.extra - r.len() as f64).abs() < 1e-11);
            for (std::cmp::Reverse(value), pos, n, add) in scores.offers(&word, i64::MIN).unwrap() {
                let mut edited = word.clone();
                edited.splice(pos..pos + n, add.iter().copied());
                let expected = mass(&edited, r, false, k);
                assert_eq!(value, gain(expected, z), "{word:?} -> {edited:?} on {r:?}");
            }
        }
    }
}
