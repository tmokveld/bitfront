//! Cut global alignments at long gaps. Score shorter errors only
//! inside the resulting pieces, away from uncertain boundaries.

use super::emission::{Rates, Scores, Workspace};
use super::{
    Consensus, Estimate, Graph, InputTooLong, Reads, Result, alphabet, buffer, copy, duplicate,
    evidence::Stats, filled, fit, project, push,
};
use crate::{
    Op,
    affine::{Aligner, Gap, Mode},
};

#[derive(Default, Clone, Copy)]
pub(super) struct Piece {
    pub lo: usize,
    pub hi: usize,
    pub start: usize,
    pub end: usize,
}

#[derive(Default)]
pub(super) struct Mask {
    pub pieces: Vec<Piece>,
    pub added: usize,
    pub dropped: usize,
    pub edits: usize,
}

pub(super) fn pair() -> Result<Aligner> {
    Aligner::two_piece(4, Gap { open: 2, extend: 3 }, Gap { open: 19, extend: 1 })
        .map_err(|_| InputTooLong)
}

pub(super) fn masks(w: &[u8], reads: &Reads, tmp: &mut Aligner, threshold: usize) -> Result<Vec<Mask>> {
    let mut out = buffer(reads.len())?;
    for r in reads {
        let result = tmp.align(r, w, Mode::Global).map_err(|_| InputTooLong)?;
        let mut mask = Mask::default();
        let mut span = Piece::default();
        for run in result.runs {
            let cut = run.len >= threshold && matches!(run.op, Op::Insert | Op::Delete);
            if cut {
                push(&mut mask.pieces, span)?;
                if run.op == Op::Insert {
                    mask.added += run.len;
                } else {
                    mask.dropped += run.len;
                }
            } else if run.op != Op::Match {
                mask.edits += run.len;
            }
            if run.op != Op::Delete {
                span.end += run.len;
            }
            if run.op != Op::Insert {
                span.hi += run.len;
            }
            if cut {
                span.start = span.end;
                span.lo = span.hi;
            }
        }
        push(&mut mask.pieces, span)?;
        out.push(mask);
    }
    Ok(out)
}

fn pool(
    w: &[u8],
    reads: &Reads,
    all: &[Mask],
    rate: Rates,
    work: &mut Workspace,
) -> Result<Option<Scores>> {
    let letters = alphabet(reads)?;
    let mut votes = Scores::new(w, &letters, Vec::new())?;
    let mut count = filled(w.len() + 1, 0)?;
    let weights = filled(w.len(), 1.)?;
    let ch = rate.kernel(letters.len());
    for (mask, read) in all.iter().zip(reads) {
        for &Piece { lo, hi, start, end } in &mask.pieces {
            let (m, n) = (hi - lo, end - start);
            if m < 12 || n < 6 || n > 2 * m {
                continue;
            }
            let seq = &w[lo..hi];
            let mut part = Scores::new(seq, &letters, Vec::new())?;
            if !part.observe(seq, &read[start..end], 16, ch, &weights[..m], work)? {
                return Ok(None);
            }
            votes.amounts.plus(part.amounts, 1.);
            let left = if lo == 0 && start == 0 { 0 } else { 3 };
            let right = if hi == w.len() && end == read.len() { m } else { m - 3 };
            for i in left..=right {
                count[lo + i] += 1;
                for k in 0..part.pitch {
                    votes.changes[(lo + i) * part.pitch + k] += part.changes[i * part.pitch + k];
                }
            }
        }
    }
    for (row, k) in votes.changes.chunks_exact_mut(votes.pitch).zip(count) {
        if 3 * k < reads.len() || k < 3 {
            row.fill(0);
        }
    }
    Ok(Some(votes))
}

fn estimate(old: &[u8], reads: &Reads, threshold: usize) -> Result<Option<Vec<u8>>> {
    let mut aligner = pair()?;
    let mut w = copy(old)?;
    let mut visited = buffer(6)?;
    let mut work = Workspace::default();
    let mut rate = Rates::balanced(0.08);
    for step in 0..6 {
        if w.is_empty() || w.len() > 4096 {
            return Ok(None);
        }
        let all = masks(&w, reads, &mut aligner, threshold)?;
        if step == 0 {
            let errors = all.iter().map(|v| v.edits).sum::<usize>();
            let bytes = w.len() * reads.len() - all.iter().map(|v| v.dropped).sum::<usize>();
            rate = Rates::balanced(1.1 * errors as f64 / bytes.max(1) as f64);
            let mut covered = filled(w.len(), 0)?;
            for part in all.iter().flat_map(|m| &m.pieces) {
                for v in &mut covered[part.lo..part.hi] {
                    *v += 1;
                }
            }
            let before = w.len();
            let mut it = covered.into_iter();
            w.retain(|_| 4 * it.next().unwrap() >= reads.len());
            if before != w.len() {
                continue;
            }
        }
        let votes = require!(pool(&w, reads, &all, rate, &mut work)?);
        rate = fit::update(rate, votes.amounts, true, fit::Shrink::Standard);
        if let Some(next) = fit::apply(&w, &votes, 9, 1., &[])? {
            if visited.contains(&next) {
                break;
            }
            visited.push(std::mem::replace(&mut w, next));
        } else if step > 0 {
            break;
        }
    }
    Ok(Some(w))
}

pub(super) fn choose(g: &Graph, old: &Consensus, reads: &Reads, threshold: usize) -> Result<Estimate> {
    let Some(w) = estimate(&old.sequence, reads, threshold)? else { return Estimate::held(old) };
    let answer = if w == old.sequence { duplicate(old)? } else { project::nearest(g, &w)? };
    Ok(Estimate::new(w, answer))
}

fn cost(w: &[u8], reads: &Reads) -> Result<usize> {
    let mut worker = pair()?;
    reads.iter().try_fold(0usize, |sum, r| {
        let x = worker.score(r, w, Mode::Global).map_err(|_| InputTooLong)?;
        sum.checked_add(x).ok_or(InputTooLong)
    })
}

pub(super) fn rescore(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    reads: &Reads,
    stats: Stats,
) -> Result<Option<Estimate>> {
    let n = reads.len();
    let w = &old.sequence;
    let variation = stats.variance;
    if !(variation >= 1.85 && stats.longest >= 6 || stats.clustered(n) && variation < 0.2)
        || !(64..=2048).contains(&w.len())
        || n < 5
        || reads.iter().any(|r| r.len() > 3072)
    {
        return Ok(None);
    }
    let all = masks(w, reads, &mut pair()?, 10)?;
    let jumps = all.iter().map(|v| v.added + v.dropped).sum::<usize>();
    let size = w.len() * n;
    let sites = all.iter().filter(|v| v.added + v.dropped > 0).count();
    if 40 * jumps < size || sites * 3 < n {
        return Ok(None);
    }
    let short = all.iter().map(|v| v.edits).sum::<usize>();
    let dropped = all.iter().map(|v| v.dropped).sum::<usize>();
    let seen = size - dropped;
    let pure = 20 * dropped.min(jumps - dropped) <= jumps;
    let continuous = 35 * short <= seen && 2 * sites >= n;
    let density = fit::information(w)?.iter().sum::<f64>() / w.len() as f64;
    if !(density >= 0.58 || continuous && pure)
        || !(variation >= 2.5 || short * 9 <= seen || jumps * 10 >= size)
    {
        return Ok(None);
    }
    let cut = if short * 6 > seen { 7 } else { 10 };
    let offer = choose(g, old, reads, cut)?;
    if n > 12 || 7 * short <= seen {
        return Ok(Some(offer));
    }
    let alt = choose(g, cap, reads, cut)?;
    let a = cost(&cap.sequence, reads)?;
    let b = cost(&offer.answer.sequence, reads)?;
    let c = cost(&alt.answer.sequence, reads)?;
    Ok(Some(if a <= b && a <= c {
        Estimate::held(cap)?
    } else if b <= c || b < a && 4 * (b - c) < a - c {
        offer
    } else {
        alt
    }))
}
