//! Score a few supported lengths against nearby plausible alternatives.
//! Large movements require agreement across a wider set of scenarios.

use super::super::{
    Consensus, Estimate, Graph, Origin, Reads, Result, buffer, copy, distance, duplicate, repeat, splice,
};
use super::{data::Data, monomer};
use std::cmp::Reverse;

struct Range {
    targets: Vec<Vec<u8>>,
    offers: Vec<Vec<u8>>,
    outer: bool,
    single: bool,
}

// Called only on uninterrupted one-symbol regions.
fn homogeneous(base: &Estimate, cap: &Consensus, d: &Data<'_>) -> Result<Option<Range>> {
    let obs = monomer::Stats::new(d);
    let q = require!(monomer::quantiles(d, obs)?);
    let c = d.region.length() as f64;
    let b = cap.walk.len() as f64 + c - base.word.len() as f64;
    let word =
        |size: f64| repeat::stretch(&base.word, &d.region, size.round().clamp(24., 3072.) as usize);
    let r = obs.lx / (obs.ll * obs.xx).max(1.).sqrt();
    let t = obs.ly / (obs.ll * obs.yy).max(1.).sqrt();
    let strong = r * (q[3] - obs.l) < 0. && (r.abs() >= 0.65 || r * t > 0.2 && r.abs() >= 0.4);
    let matched = (c - q[3]).abs() <= 4f64.max(0.20 * (obs.l - q[3]).abs());
    let center = if matched { c } else { q[3] };
    let retreat = q[3].clamp(b.min(2. * q[5] - b - 3.), b.max(2. * q[1] - b + 3.));
    let mid = if q[3] > b { q[2].max(b) } else { q[4].min(b) };
    let mut targets = buffer(10)?;
    for size in [center, q[2], q[4], q[1], q[5], obs.l, q[0], q[6], (obs.l + q[3]) * 0.5] {
        targets.push(require!(word(size)?));
    }
    if !matched && d.cuts.len() <= 12 {
        targets.push(copy(&base.word)?);
    }
    let mut offers = buffer(4)?;
    offers.push(copy(&base.word)?);
    for size in [q[3], retreat, mid] {
        offers.push(require!(word(size)?));
    }
    Ok(Some(Range { targets, offers, single: true, outer: !strong }))
}

fn periodic(base: &Estimate, d: &Data<'_>) -> Result<Option<Range>> {
    let grid = require!(d.estimate(21)?);
    require!(d.continuity(&base.word, &grid)?);
    let slip = grid.preferred.slip;
    let p = d.region.motif.len();
    let unit = p as f64;
    let center = if grid.gain < 3. && slip <= 0.5 { d.region.length() as f64 } else { grid.size };
    let word = |size: f64| {
        let len = super::data::round(&d.region, size, 1)?;
        d.region.rewrite(&base.word, len)
    };
    let extent = (if slip >= 1. { unit } else { 0. }).max(grid.sd);
    let wide = extent.max(1.7 * grid.sd).max((slip.min(2.) - 0.5) * unit);
    let mut targets = buffer(13)?;
    for size in
        [center, center - extent, center + extent, center - wide, center + wide, grid.uniform.size]
    {
        targets.push(word(size)?);
    }
    if p == 2 || slip >= 1.5 {
        targets.push(copy(&base.word)?);
    }
    if grid.uniform.slip >= 0.5 || slip >= 0.5 {
        let spread = if p == 2 {
            2.5 * grid.sd + 2.
        } else if slip >= 1. {
            1.7 * unit
        } else {
            unit
        };
        let last = if p == 2 { 3.5 * grid.sd + 6. } else { unit * 2. };
        for size in [center - spread, center + spread, center - last, center + last] {
            targets.push(word(size)?);
        }
        if p >= 5 && slip >= 0.5 {
            let start = d.region.length() as f64;
            targets.push(word(start - unit)?);
            targets.push(word(start + unit)?);
        }
    }
    let mut offers = buffer(4)?;
    offers.push(copy(&base.word)?);
    offers.push(word(center)?);
    if slip >= 0.5 {
        offers.push(word(center - unit)?);
        offers.push(word(center + unit)?);
    }
    Ok(Some(Range { targets, offers, single: false, outer: p == 2 && slip >= 1. }))
}

pub(super) fn choose(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    base: &Estimate,
    reads: &Reads,
    data: &Data<'_>,
) -> Result<Option<Estimate>> {
    let range = require!(if data.region.motif.len() == 1 {
        homogeneous(base, cap, data)?
    } else {
        periodic(base, data)?
    });
    let mut pay = buffer(range.targets.len())?;
    for t in &range.targets {
        pay.push(distance(t, &cap.sequence)? as i32);
    }
    let budget = (cap.walk.len() / 60).clamp(1, 4) as i32;
    let n = reads.len();
    let mut options = buffer(4)?;
    let (mut best, mut partial) = (None, None);
    for word in range.offers {
        if options.iter().any(|v: &Estimate| v.word == word) {
            continue;
        }
        let i = options.len();
        let v = if i == 0 {
            Estimate::new(word, duplicate(&base.answer)?)
        } else {
            Estimate::projected(g, word, cap, cap)?
        };
        let origin = if i == 0 || !range.single { Origin::Regional } else { Origin::Ordinary };
        let d = distance(&cap.sequence, &v.answer.sequence)? as i32;
        let mut diff = buffer(pay.len())?;
        for (t, &before) in range.targets.iter().zip(&pay) {
            diff.push(before - distance(t, &v.answer.sequence)? as i32);
        }
        options.push(v.with_origin(origin));
        let m = diff[0];
        let lo = *diff[..3].iter().min().unwrap();
        let score = 4 * m + diff[1] + diff[2];
        if m <= 0 || score <= 0 {
            continue;
        }
        partial = partial.max(Some((m, Reverse(d), i)));
        if d == 0 {
            continue;
        }
        if d > budget
            && (n < 7
                || lo < -budget
                || 3 * m < d
                || diff[3..5].iter().any(|&x| x < -budget)
                || range.outer && diff[5] < -budget
                || diff[6..].iter().any(|&x| x < -budget)
                || range.single && (n < 10 && d >= 12 || d > 9 && 2 * m < d))
        {
            continue;
        }
        best = best.max(Some((score, lo, Reverse(d), Reverse(i))));
    }
    if let Some((_, _, _, Reverse(i))) = best {
        return Ok(Some(options.swap_remove(i)));
    }
    if let Some((_, _, i)) = partial {
        return Ok(Some(splice::cut(g, options.swap_remove(i), old, cap, reads)?));
    }
    let mut held = Estimate::held(cap)?;
    held.word = options.swap_remove(0).word;
    Ok(Some(held))
}
