//! Test whether length differences persist both inside and outside a
//! near-homogeneous region. Compare full flanks with shorter ones.

use super::super::{Consensus, Estimate, Graph, Reads, Result, buffer, collect, period::Region, repeat};

struct Scale {
    concordance: f64,
    relative: f64,
    whole: f64,
    center: f64,
    trimmed: f64,
    sd: f64,
}

fn sample(w: &[u8], reads: &Reads, region: &Region, tenths: usize) -> Result<Option<Scale>> {
    let a = region.left * tenths / 10;
    let b = (w.len() - region.right) * tenths / 10;
    let rev = collect(w.iter().rev().copied().take(b))?;
    let mut data = buffer(reads.len())?;
    for r in reads {
        let front = repeat::cut(&w[..a], r)?.0;
        let back = repeat::cut(&rev, &collect(r.iter().rev().copied())?)?.0;
        if front + back == 0 || front + back > r.len() {
            return Ok(None);
        }
        data.push((front + back, r.len()));
    }
    let n = reads.len() as f64;
    let span = (a + b) as f64;
    let total = data.iter().map(|v| v.1).sum::<usize>() as f64;
    let outside = data.iter().map(|v| v.0).sum::<usize>() as f64;
    let inside = total - outside;
    if span == 0. || inside <= 0. {
        return Ok(None);
    }
    let mut lengths = buffer(reads.len())?;
    let (mut xx, mut xy, mut yy) = (0., 0., 0.);
    for (flank, length) in data {
        let x = n * flank as f64 / outside - 1.;
        let y = n * (length - flank) as f64 / inside - 1.;
        xx += x * x;
        xy += x * y;
        yy += y * y;
        lengths.push(span * length as f64 / flank as f64);
    }
    let concordance = 2. * xy / (xx + yy).max(1e-12);
    let spread = (yy / (n - 1.)).sqrt();
    let relative = spread * spread * inside / n;
    let whole = span * total / outside;
    lengths.sort_unstable_by(f64::total_cmp);
    let m = lengths.len();
    let center = (lengths[m / 2] + lengths[(m - 1) / 2]) * 0.5;
    let middle = &lengths[m / 8..m - m / 8];
    let trimmed = middle.iter().sum::<f64>() / middle.len() as f64;
    let sd = whole * (inside / total) * ((xx + yy - 2. * xy).max(0.) / (n * (n - 1.))).sqrt();
    Ok(Some(Scale { concordance, relative, whole, center, trimmed, sd }))
}

pub(super) fn estimate(g: &Graph, cap: &Consensus, reads: &Reads) -> Result<Option<Estimate>> {
    let w = &cap.sequence;
    let n = reads.len();
    if !(8..=64).contains(&n)
        || !(150..=2048).contains(&w.len())
        || reads.iter().any(|r| r.len() > 3072 || r.is_empty())
    {
        return Ok(None);
    }
    let avg = reads.iter().map(Vec::len).sum::<usize>() as f64 / n as f64;
    let spread = reads.iter().map(|r| (r.len() as f64 - avg).powi(2)).sum::<f64>();
    if spread < 0.65 * avg * (n - 1) as f64 {
        return Ok(None);
    }
    let r = require!(repeat::dominant(w)?);
    if r.length() * 3 < w.len() || w.len() - r.length() < 55 || 12 * r.covered < 11 * r.length() {
        return Ok(None);
    }
    let x = require!(sample(w, reads, &r, 10)?);
    let y = require!(sample(w, reads, &r, 8)?);
    if x.concordance < 0.70
        || y.concordance <= 0.46
        || x.relative <= 1.
        || (x.whole - y.whole).abs() >= 2.8 * (x.sd + y.sd).max(3.)
    {
        return Ok(None);
    }
    let target = (x.whole + x.trimmed + 0.5 * x.center + 0.5 * y.whole) / 3.;
    let len = require!((target.round() as usize).checked_sub(w.len() - r.length()));
    if 2 * len < r.length() || 2 * len > 3 * r.length() {
        return Ok(None);
    }
    let word = require!(repeat::stretch(w, &r, len)?);
    Ok(Some(Estimate::projected(g, word, cap, cap)?))
}
