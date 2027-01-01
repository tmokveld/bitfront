//! Integrate one arbitrary insertion or deletion as well as ordinary
//! byte errors. A stretch of length n has mass n p² (1-p)^(n-1).
//! Two successive geometric sums supply the factor n. Multiplying
//! every read step by the same tilt reduces loss of precision.

use super::super::super::{
    Result, buffer, collect,
    emission::{Channel, Rates},
    reset,
};

#[derive(Default, Clone, Copy)]
struct Cell {
    plain: f64,
    start: f64,
    continued: f64,
    lost: f64,
    gained: f64,
}

impl Cell {
    fn accumulate(&mut self, other: Self, weight: f64) {
        self.plain += weight * other.plain;
        self.lost += weight * other.lost;
        self.gained += weight * other.gained;
    }

    fn scale(&mut self, factor: f64) {
        self.plain *= factor;
        self.lost *= factor;
        self.gained *= factor;
        self.start *= factor;
        self.continued *= factor;
    }
}

#[derive(Clone, Copy)]
pub(super) struct Model {
    pub mean: f64,
    pub rates: Rates,
    pub letters: usize,
}

struct Kernel {
    channel: Channel,
    tilt: f64,
    phi: f64,
    extend: f64,
    weight: f64,
}

impl Model {
    fn kernel(self, reverse: bool) -> Kernel {
        let mut r = self.rates;
        if reverse {
            r.first = 1. - r.first;
        }
        let p = 2. / (1. + self.mean);
        let tilt = (1.15 + (r.add + r.drop + r.sub) * 4.2).min(self.letters as f64 * 0.98);
        Kernel {
            channel: r.kernel(self.letters),
            tilt,
            phi: tilt / self.letters as f64,
            extend: 1. - p,
            weight: p * p,
        }
    }
}

impl Kernel {
    fn logs(&self, values: [f64; 3], len: usize, log: f64) -> [f64; 3] {
        let mut total = 0.;
        let mut mass = self.weight;
        for n in 1..=len {
            total += mass * (len + 1 - n) as f64 * n as f64;
            mass *= self.extend;
        }
        [log + values[0].ln(), log + (values[1] / total).ln(), log + (values[2] / (len + 1) as f64).ln()]
    }
}

#[derive(Default)]
pub(super) struct Work {
    last: Vec<Cell>,
    next: Vec<Cell>,
}

impl Work {
    fn begin(&mut self, n: usize, k: &Kernel, insert: bool) -> Result<()> {
        reset(&mut self.last, n + 1, Cell::default())?;
        reset(&mut self.next, n + 1, Cell::default())?;
        self.last[0].plain = 1.;
        if insert {
            let (mut start, mut twice) = (0., 0.);
            for j in 1..=n {
                start = k.phi * (self.last[j - 1].plain + k.extend * start);
                twice = start + k.extend * k.phi * twice;
                self.last[j].gained = k.weight * twice;
            }
        }
        Ok(())
    }

    fn step(&mut self, b: u8, r: &[u8], k: &Kernel, log: &mut f64, insert: bool) -> Option<()> {
        let (mut extra, mut twice) = (0., 0.);
        let mut high = 0f64;
        for j in 0..=r.len() {
            let old = self.last[j];
            let mut cell = Cell::default();
            cell.accumulate(old, k.channel.drop);
            if j > 0 {
                cell.accumulate(self.last[j - 1], k.tilt * k.channel.single(b, r[j - 1]));
                extra = k.phi * (self.next[j - 1].plain + k.extend * extra);
                twice = extra + k.extend * k.phi * twice;
                if insert {
                    cell.gained += k.weight * twice;
                }
            }
            if j > 1 {
                cell.accumulate(
                    self.last[j - 2],
                    k.tilt * k.tilt * k.channel.pair(b, r[j - 2], r[j - 1]),
                );
            }
            cell.start = old.plain + k.extend * old.start;
            cell.continued = cell.start + k.extend * old.continued;
            cell.lost += k.weight * cell.continued;
            high =
                high.max(cell.plain).max(cell.lost).max(cell.gained).max(cell.start).max(cell.continued);
            self.next[j] = cell;
        }
        if !high.is_finite() || high < 1e-220 {
            return None;
        }
        if !(1e-18..=1e18).contains(&high) {
            for cell in &mut self.next {
                cell.scale(high.recip());
            }
            *log += high.ln();
        }
        std::mem::swap(&mut self.last, &mut self.next);
        Some(())
    }

    pub(super) fn score(&mut self, w: &[u8], r: &[u8], model: Model) -> Result<Option<[f64; 3]>> {
        if w.is_empty() || model.letters < 2 {
            return Ok(None);
        }
        let k = model.kernel(false);
        self.begin(r.len(), &k, true)?;
        let mut log = -(r.len() as f64) * k.tilt.ln();
        for &b in w {
            require!(self.step(b, r, &k, &mut log, true));
        }
        let x = self.last[r.len()];
        Ok(Some(k.logs([x.plain, x.lost, x.gained], w.len(), log)))
    }

    // The forward half owns the shared insertion cut. A deletion
    // crossing it has at least one byte on each side of the join.
    pub(super) fn lengths(
        &mut self,
        prefix: &[u8],
        middle: &[u8],
        suffix: &[u8],
        r: &[u8],
        model: Model,
    ) -> Result<Option<Vec<[f64; 3]>>> {
        if model.letters < 2 {
            return Ok(None);
        }
        let mut tail = Self::default();
        let rev = model.kernel(true);
        let k = model.kernel(false);
        let back = collect(r.iter().rev().copied())?;
        tail.begin(r.len(), &rev, !suffix.is_empty())?;
        self.begin(r.len(), &k, true)?;
        let mut log = -(r.len() as f64) * k.tilt.ln();
        for (i, &b) in suffix.iter().enumerate().rev() {
            require!(tail.step(b, &back, &rev, &mut log, i > 0));
        }
        for &b in prefix {
            require!(self.step(b, r, &k, &mut log, true));
        }
        let mut out = buffer(middle.len() + 1)?;
        let head = prefix.len() + suffix.len();
        for n in 0..=middle.len() {
            if n > 0 {
                require!(self.step(middle[n - 1], r, &k, &mut log, true));
            }
            if n + head == 0 {
                out.push([f64::NEG_INFINITY; 3]);
                continue;
            }
            let mut sum = [0.; 3];
            for (a, b) in self.last.iter().zip(tail.last.iter().rev()) {
                sum[0] += a.plain * b.plain;
                sum[1] += a.lost * b.plain + a.plain * b.lost;
                sum[1] += k.extend * k.weight * (a.start * b.continued + a.continued * b.start);
                sum[2] += a.gained * b.plain + a.plain * b.gained;
            }
            out.push(k.logs(sum, n + head, log));
        }
        Ok(Some(out))
    }
}

#[test]
fn joined_rows_match_every_full_length() {
    let mut work = Work::default();
    let model = Model { rates: Rates { first: 0.3, ..Rates::balanced(0.15) }, letters: 2, mean: 14. };
    for r in [b"".as_slice(), b"BA", b"AAAB", b"BAAABABABA"] {
        for a in [b"".as_slice(), b"BAA"] {
            for b in [b"".as_slice(), b"ABB"] {
                let m = b"ABABA";
                let scores = work.lengths(a, m, b, r, model).unwrap().unwrap();
                for (n, row) in scores.into_iter().enumerate() {
                    let w = [a, &m[..n], b].concat();
                    if w.is_empty() {
                        continue;
                    }
                    let expected = work.score(&w, r, model).unwrap().unwrap();
                    for (x, y) in row.into_iter().zip(expected) {
                        assert!(x == y || (x - y).abs() < 1e-10, "{w:?} {r:?} {x} {y}");
                    }
                }
            }
        }
    }
}
