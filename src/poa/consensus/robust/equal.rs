//! Equal-length reads can still disagree by long displacements or
//! scattered indels. Check the aligned-column explanation first.

use super::{
    Consensus, Estimate, Graph, Reads, Result, alphabet,
    baseline::{Base, Kind},
    collect, copy, distance, duplicate, filled, fit, period, project, repeat,
    signal::Gaps,
};

mod burst;
mod pooled;

struct Dispersion {
    total: usize,
    unit: usize,
    adjacent: usize,
    expected: f64,
}

impl Dispersion {
    fn measure(w: &[u8], reads: &Reads) -> Result<Self> {
        let mut d = Self { total: 0, unit: 0, adjacent: 0, expected: 0. };
        for r in reads {
            let mut prev = false;
            let mut k = 0usize;
            for (a, b) in w.iter().zip(r) {
                let diff = a != b;
                k += usize::from(diff);
                d.adjacent += usize::from(diff && prev);
                prev = diff;
            }
            d.total += k;
            d.expected += (k * k.saturating_sub(1)) as f64 / r.len() as f64;
            d.unit += distance(w, r)?;
        }
        Ok(d)
    }

    fn likely(&self) -> bool {
        10 * self.unit >= 9 * self.total
            && self.adjacent as f64 <= self.expected + 3. * (self.expected + 1.).sqrt()
    }

    fn synchronous(&self, w: &[u8], reads: &Reads, k: usize) -> Result<bool> {
        let bytes = w.len() * reads.len();
        if (self.adjacent as f64 - self.expected).abs() > 3. * (self.expected + 1.).sqrt() {
            return Ok(false);
        }
        let simple = self.likely() && 3 * self.total <= bytes;
        let spread = reads.len() >= 6
            && 5 * self.total <= 2 * bytes
            && 25 * self.unit >= 23 * self.total
            && dispersed(w, reads)?;
        Ok((simple || spread) && compatible(w, reads, k))
    }
}

// Compare within-read and pooled dispersion of errors in eight-byte
// windows to sampling without replacement at each observed error count.
fn dispersed(w: &[u8], reads: &Reads) -> Result<bool> {
    let m = w.len();
    let mut joint = filled(m - 7, 0.)?;
    let (mut residual, mut variance) = (0., 0.);
    for r in reads {
        let p = w.iter().zip(r).filter(|(a, b)| a != b).count() as f64 / m as f64;
        variance += p * (1. - p) * 8. * (m as f64 - 8.) / (m as f64 - 1.);
        let diff = |i: usize| usize::from(r[i] != w[i]);
        let mut total = 0;
        for i in 0..m {
            total += diff(i);
            if i >= 8 {
                total -= diff(i - 8);
            }
            if i >= 7 {
                let delta = total as f64 - 8. * p;
                residual += delta * delta;
                joint[i - 7] += delta;
            }
        }
    }
    let n = joint.len() as f64;
    residual /= n;
    let pooled = joint.iter().map(|x| x * x).sum::<f64>() / n;
    Ok(residual <= 1.40 * variance && pooled <= 2. * variance)
}

fn compatible(w: &[u8], reads: &Reads, alphabet: usize) -> bool {
    if alphabet <= 2 {
        return true;
    }
    let (mut hits, mut pairs) = (0, 0);
    for (i, &base) in w.iter().enumerate() {
        let mut counts = [0usize; 256];
        let mut other = 0;
        for r in reads {
            if r[i] != base {
                let n = &mut counts[r[i] as usize];
                hits += *n;
                *n += 1;
                pairs += other;
                other += 1;
            }
        }
    }
    let p = 1. / (alphabet - 1) as f64;
    let mean = pairs as f64 * p;
    hits as f64 <= mean + 4. * (mean * (1. - p) + 1.).sqrt()
}

fn region(w: &[u8]) -> Result<Option<period::Region>> {
    if let Some(r) = repeat::lag(w)? {
        return Ok(Some(r));
    }
    period::strongest(w)
}

fn restore(w: &[u8], reads: &Reads, k: usize) -> Result<Option<Vec<u8>>> {
    let q = require!(region(w)?);
    let p = q.motif.len();
    let guard = 8.max(p);
    if q.length() < 3 * guard || 3 * q.length() < w.len() {
        return Ok(None);
    }
    let expected = |i: usize| q.motif[(i - q.left) % p];
    let inside = q.left + guard..q.right - guard;
    let n = inside.len();
    let count = inside.clone().filter(|&i| w[i] != expected(i)).count();
    if count == 0 || 9 * count > n {
        return Ok(None);
    }
    let alternatives = k.max(2) - 1;
    let bonus = (((n - count + 1) * alternatives) as f64 / count as f64).ln().min(8.);
    let weights = collect(reads.iter().map(|r| {
        let e = w.iter().zip(r).filter(|(a, b)| a != b).count();
        (((w.len() - e + 1) * alternatives) as f64 / (e + 1) as f64).max(1.).ln()
    }))?;
    let mut out = copy(w)?;
    for i in inside {
        let target = expected(i);
        if w[i] == target {
            continue;
        }
        let mut cost = 0.;
        for (r, &weight) in reads.iter().zip(&weights) {
            let delta = i32::from(w[i] == r[i]) - i32::from(r[i] == target);
            cost += delta as f64 * weight;
        }
        if fit::threshold(cost) < fit::threshold(bonus) {
            out[i] = target;
        }
    }
    Ok((out != w).then_some(out))
}

fn close(w: &[u8], m: usize) -> Result<Option<Vec<u8>>> {
    let r = require!(region(w)?);
    if r.covered * 2 < r.length() || r.length() * 3 < w.len() {
        return Ok(None);
    }
    let p = r.motif.len();
    let size = require!(m.checked_sub(w.len() - r.length()));
    if size < r.length() / 2 || size > r.length() * 3 / 2 {
        return Ok(None);
    }
    let length = ((size.saturating_sub(r.phase) + p / 2) / p) * p + r.phase;
    Ok(Some(r.rewrite(w, length)?))
}

pub(super) fn resolve(
    g: &Graph,
    old: &Consensus,
    base: &Base,
    reads: &Reads,
    initial: &Estimate,
    workers: super::Workers,
) -> Result<Option<Estimate>> {
    let (n, m) = (reads.len(), reads[0].len());
    if !(4..=64).contains(&n)
        || !(40..=2048).contains(&m)
        || reads.iter().any(|r| r.len() != m)
        || reads.iter().all(|r| r == &reads[0])
    {
        return Ok(None);
    }
    let cap = &base.nearest;
    let k = alphabet(reads)?.len();
    let mut scatter = false;
    if base.kind == Kind::Columns {
        let d = Dispersion::measure(&base.word, reads)?;
        if d.synchronous(&base.word, reads, k)? {
            if let Some(word) = restore(&base.word, reads, k)? {
                let answer = project::nearest(g, &word)?;
                return Ok(Some(Estimate::new(word, answer)));
            }
            return Ok(Some(Estimate::new(copy(&base.word)?, duplicate(cap)?)));
        }
        scatter = base.word != cap.sequence && d.likely();
    }
    if m < 100 {
        return Ok(None);
    }
    if !old.sequence.is_empty() {
        let s = Gaps::describe(&old.sequence, reads, true)?;
        let e = s.edits();
        let short = s.gaps() - s.thick;
        let both = s.up.min(s.down);
        let drift = m.abs_diff(old.sequence.len()) * n;
        let likely = 16 * e >= m * n
            && 4 * short >= e
            && 6 * s.long < e
            && 4 * both >= short
            && 3 * drift < 2 * e;
        let eligible =
            7 * e >= m * n && 7 * short >= e && 2 * s.long < e && 10 * both >= short && 2 * drift < e;
        if (likely || eligible && k >= 2)
            && let Some(mut f) =
                fit::estimate(&old.sequence, reads, false, fit::Shrink::Standard, workers)?
        {
            period::improve(&mut f, reads, 0.)?;
            if k >= 2
                && let Some(v) = pooled::estimate(g, old, cap, reads, &f, s, k)?
            {
                return Ok(Some(v));
            }
            if likely {
                let p = f.rates;
                let movement = p.add + p.drop;
                if 7. * (p.add - p.drop).abs() <= 3. * movement && p.sub < 0.55 * movement {
                    let word = close(&f.word, m)?.unwrap_or(f.word);
                    let answer = project::nearest(g, &word)?;
                    return Ok(Some(Estimate::new(word, answer)));
                }
                return Ok(None);
            }
        }
    }
    if scatter || m > 1536 {
        return Ok(None);
    }
    burst::estimate(g, old, cap, reads, &initial.answer.sequence)
}
