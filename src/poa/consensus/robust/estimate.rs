//! Dispatch on observed discrepancies. In particular an equal read
//! length alone does not imply a substitution-only channel.

use super::{
    Consensus, Estimate, Graph, Origin, Reads, Result, baseline, copy, distance, equal, evidence, fit,
    local, period, pieces, runs, segments, signal, splice, terminal,
};
use baseline::{Base, Kind};
use fit::{Fit, Shrink};

pub(super) fn estimate(
    g: &Graph,
    old: &Consensus,
    reads: &Reads,
    base: &Base,
    workers: super::Workers,
) -> Result<Estimate> {
    let mut v = initial(g, old, reads, base, workers)?;
    if !matches!(v.origin, Origin::Contained | Origin::Bridge)
        && let Some(next) = equal::resolve(g, old, base, reads, &v, workers)?
    {
        v = next;
    }
    if !v.stop
        && matches!(v.origin, Origin::Regional | Origin::Revised)
        && let Some(next) = local::marks::revise(g, &v, reads)?
    {
        return Ok(next);
    }
    Ok(v)
}

fn initial(
    g: &Graph,
    old: &Consensus,
    reads: &Reads,
    base: &Base,
    workers: super::Workers,
) -> Result<Estimate> {
    let cap = &base.nearest;
    let c = &cap.sequence;
    let n = reads.len();
    let same = reads.iter().all(|r| r.len() == reads[0].len());
    let overlap = base.kind == Kind::Overlap;
    if same
        && !overlap
        && let Some(v) = pieces::consistent(g, old, cap, reads)?
        && !(v.origin == Origin::Balanced
            && period::strongest(&v.word)?.is_some_and(|p| 3 * p.length() >= v.word.len()))
    {
        return Ok(v);
    }
    if base.kind == Kind::Columns && base.word != *c {
        return pieces::select(g, old, reads, base);
    }
    let split = evidence::split(c, reads)?;
    if split.is_some_and(|distinct| 2 * distinct <= n || same || overlap) {
        return Estimate::held(cap);
    }
    if same || overlap {
        return pieces::select(g, old, reads, base);
    }
    if c.is_empty() || reads.iter().any(Vec::is_empty) {
        return Estimate::held(cap);
    }
    let stats = evidence::Stats::scan(c, reads)?;
    let freq = stats.edits;
    if freq == 0 {
        return Estimate::held(cap);
    }
    if let Some(v) = signal::special(g, old, cap, reads, stats)? {
        return Ok(v);
    }
    if base.kind == Kind::Refined
        && let Some(v) = segments::rescore(g, old, cap, reads, stats)?
    {
        return Ok(v);
    }
    if split.is_some() {
        return Estimate::held(cap);
    }
    if stats.clustered(n) && stats.longest >= 5 && (stats.variance < 2.5 || stats.far * 3 >= n) {
        return pieces::select(g, old, reads, base);
    }
    let mass = c.len() * n;
    if n <= 16
        && c.len() <= 512
        && freq * 8 <= mass
        && let Some(end) = terminal::ambiguous(&old.sequence, c, reads)?
    {
        return terminal::choose(g, old, cap, reads, end);
    }
    let observed = reads.iter().map(Vec::len).sum::<usize>();
    if observed.abs_diff(mass) * 5 < freq * 2 && freq * 35 < mass {
        return Estimate::held(cap);
    }
    let Some((mut state, mut proposal)) = model(g, old, reads, base, Shrink::Standard, workers)?
    else {
        return Estimate::held(cap);
    };
    let p = state.rates;
    if n <= 10 && p.sub >= 0.08 && (stats.longest >= 8 || stats.variance >= 1.85) {
        let d = distance(&proposal.answer.sequence, c)?;
        if d >= 5 && 2 * distance(&proposal.answer.sequence, &proposal.word)? > d {
            return splice::cut(g, proposal, old, cap, reads);
        }
    }
    if p.sub + p.add + p.drop >= 0.32 && c == &old.sequence {
        return splice::cut(g, proposal, old, cap, reads);
    }
    if n >= 16
        && proposal.origin != Origin::Global
        && let Some(mut revised) = runs::revise(g, &state, &proposal, cap, reads)?
    {
        if runs::dispersed(c) && distance(&revised.answer.sequence, c)? >= 5 {
            let shrink =
                if p.add == p.drop && p.add == p.sub { Shrink::Prior } else { Shrink::Soft };
            if let Some((refit, q)) = model(g, old, reads, base, shrink, workers)?
                && q.origin != Origin::Global
                && let Some(v) = runs::revise(g, &refit, &q, cap, reads)?
            {
                revised = v;
                state = refit;
            }
        }
        state.word = copy(&revised.word)?;
        proposal = revised;
    }
    let p = state.rates;
    if n >= 12
        && p.sub < 0.01
        && (p.add - p.drop).abs() > 0.8 * (p.add + p.drop)
        && baseline::one_way(&proposal.word, reads)
    {
        return Ok(proposal);
    }
    if let Some(v) = local::explore(g, old, cap, &proposal, reads, &state)? {
        return Ok(v);
    }
    assess(g, old, cap, reads, proposal, state.density)
}

fn model(
    g: &Graph,
    old: &Consensus,
    reads: &Reads,
    base: &Base,
    prior: Shrink,
    workers: super::Workers,
) -> Result<Option<(Fit, Estimate)>> {
    let start = if base.kind == Kind::Refined { &base.word } else { &old.sequence };
    let sparse = fit::information(start)?.iter().sum::<f64>() < 0.08 * start.len() as f64;
    let mut state = require!(fit::estimate(start, reads, sparse, prior, workers)?);
    if state.density < 0.8
        && state.rates.add + state.rates.drop >= 0.075
        && state.rates.copy < 0.2
        && reads.len() >= 12
        && state.word.len() <= 4096
        && let Some(v) = runs::orient(&state, reads)?
    {
        state = v;
    }
    period::improve(&mut state, reads, if sparse { 1. } else { 0. })?;
    if !sparse {
        runs::regularize(&mut state, reads)?;
    }
    let mut proposal = Estimate::projected(g, copy(&state.word)?, &base.nearest, old)?;
    if sparse {
        proposal.origin = Origin::Global;
    }
    Ok(Some((state, proposal)))
}

fn trend(reads: &Reads) -> f64 {
    let n = reads.len() as f64;
    let (mut x, mut y, mut xx, mut yy, mut xy) = (0., 0., 0., 0., 0.);
    for r in reads {
        let a = r.windows(2).filter(|w| w[0] != w[1]).count() as f64;
        let b = r.len() as f64;
        x += a;
        y += b;
        xx += a * a;
        yy += b * b;
        xy += a * b;
    }
    let u = n * xx - x * x;
    let v = n * yy - y * y;
    if u <= 1e-12 || v <= 1e-12 { 0. } else { (n * xy - x * y) / (u * v).sqrt() }
}

// Compare a full change with a few well-supported sections. A scarce
// low-complexity observation can make absolute length hard to infer.
fn assess(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    reads: &Reads,
    v: Estimate,
    density: f64,
) -> Result<Estimate> {
    let n = reads.len();
    let a = &v.answer.sequence;
    let b = &cap.sequence;
    let sparse = v.origin == Origin::Global;
    if !sparse && n >= 12 && density * b.len() as f64 * n as f64 >= 720. {
        return Ok(v);
    }
    let separation = distance(a, b)?;
    if separation <= (b.len() / 72).clamp(1, 3) {
        return Ok(v);
    }
    let cost = distance(&v.word, a)?;
    let change = distance(&v.word, b)?.saturating_sub(cost);
    let allow = if sparse {
        let slope = if a.len() > b.len() { trend(reads) } else { -trend(reads) };
        n >= 7 && change * 2 >= separation && change * 3 >= cost && a.len() != b.len() && slope < -0.20
    } else {
        2 * change >= separation
            && change >= 3
            && 2 * change >= cost
            && n >= 8
            && density * b.len() as f64 >= 36.
    };
    if allow {
        return Ok(v);
    }
    splice::restrain(g, v, old, cap, reads, (b.len() / 60).clamp(1, 4))
}
