//! Unit edit projection onto the existing graph. On positive distance
//! and within the secondary budget, optimize a second criterion among
//! nearest walks. Projection scores never enter the returned evidence.

use super::{Consensus, Graph, InputTooLong, Result, buffer, filled, product};
use crate::graph::{Aligner, SINK, SOURCE};
use std::cmp::Reverse;

pub(super) fn native(g: &Graph, word: &[u8]) -> Result<(Consensus, usize)> {
    product(g.dag().nodes().len(), word.len() + 1)?;
    let hit = Aligner::new(1, 0, 1)
        .map_err(|_| InputTooLong)?
        .align(word, g.dag())
        .map_err(|_| InputTooLong)?;
    Ok((g.consensus_from_walk(&hit.walk)?, hit.score))
}

pub(super) fn nearest(g: &Graph, word: &[u8]) -> Result<Consensus> {
    Ok(native(g, word)?.0)
}

pub(super) fn resolve(
    g: &Graph,
    word: &[u8],
    prior: &Consensus,
    low_noise: bool,
) -> Result<(Consensus, usize)> {
    if prior.sequence == word {
        return Ok((super::duplicate(prior)?, 0));
    }
    let (best, edits) = native(g, word)?;
    let width = g.dag().nodes().len() + 1;
    if edits == 0 || width.saturating_mul(word.len() + 1) > 24_000_000 {
        return Ok((best, edits));
    }
    let (walk, cost) = tied(g, word, low_noise)?;
    debug_assert_eq!(edits, cost);
    Ok((walk, cost))
}

// Each row consumes one more draft byte. The only predecessors on the
// current row are earlier in DAG order. Equal prices prefer more signed
// support, then a pair, a graph-only step, a draft-only step and lower ID.
fn tied(g: &Graph, word: &[u8], low_noise: bool) -> Result<(Consensus, usize)> {
    let width = g.dag().nodes().len() + 1;
    let cells = width.checked_mul(word.len() + 1).ok_or(InputTooLong)?;
    let (head, next) = super::super::incoming(g).map_err(|_| InputTooLong)?;
    let end = g.edges().len();
    let depth = g.paths().len() as i32;
    let mut back = filled(cells, 0u32)?;
    let mut last = filled(width, (0u32, 0i32))?;
    let mut here = filled(width, (0u32, 0i32))?;
    // Each visited edge contributes at most 2 × depth in magnitude
    // and no edge repeats. The limits give at most 134,218,752 in i32.
    for row in 0..=word.len() {
        here[SOURCE] = (row as u32, 0);
        for (v, byte) in g.dag().nodes() {
            let penalty = if low_noise { g.node(v).unwrap().support as i32 } else { depth };
            let mut best = (u32::MAX, Reverse(0), 3u32, usize::MAX);
            if row != 0 {
                best = (last[v].0 + 1, Reverse(last[v].1), 2, v);
            }
            let mut arc = head[v];
            while arc != end {
                let edge = g.edges()[arc];
                let u = edge.from;
                let gain = 2 * edge.support as i32 - penalty;
                let (gap, sum) = here[u];
                best = best.min((gap + 1, Reverse(sum + gain), 1, u));
                if row != 0 {
                    let (pair, sum) = last[u];
                    let cost = pair + u32::from(byte != word[row - 1]);
                    best = best.min((cost, Reverse(sum + gain), 0, u));
                }
                arc = next[arc];
            }
            let (cost, Reverse(score), step, u) = best;
            here[v] = (cost, score);
            back[row * width + v] = 3 * u as u32 + step;
        }
        std::mem::swap(&mut last, &mut here);
    }
    let penalty = if low_noise { 0 } else { depth };
    let (cost, _, mut v) = g
        .edges()
        .iter()
        .filter(|e| e.to == SINK)
        .map(|e| {
            let (cost, sum) = last[e.from];
            (cost, Reverse(sum + 2 * e.support as i32 - penalty), e.from)
        })
        .min()
        .unwrap();
    let mut row = word.len();
    let mut ids = buffer(width - 1)?;
    while v != SOURCE {
        let code = back[row * width + v];
        let step = code % 3;
        if step != 2 {
            ids.push(v);
        }
        if step != 1 {
            row -= 1;
        }
        v = (code / 3) as usize;
    }
    ids.reverse();
    Ok((g.consensus_from_walk(&ids)?, cost as usize))
}

#[cfg(test)]
mod tests;
