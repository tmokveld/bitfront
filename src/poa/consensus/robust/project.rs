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
    let (walk, cost) = tied(g, word, low_noise, edits)?;
    debug_assert_eq!(edits, cost);
    Ok((walk, cost))
}

// One contiguous interval of zero-based byte indices in DAG order per draft
// prefix. Active cells are packed by row for traceback. Rolling scores
// remain indexed by the graph's stable IDs, including the source.
#[derive(Clone, Copy, Default)]
struct Row {
    first: usize,
    end: usize,
    offset: usize,
}

impl Row {
    fn nodes(self, g: &Graph) -> impl Iterator<Item = (usize, u8)> + '_ {
        g.dag().nodes().skip(self.first).take(self.end - self.first)
    }

    fn index(self, k: usize) -> usize {
        debug_assert!((self.first..self.end).contains(&k));
        self.offset + (k - self.first)
    }
}

struct Band {
    rows: Vec<Row>,
    // Source is zero. Bytes have ranks 1..=V in DAG order.
    rank: Vec<usize>,
    cells: usize,
}

fn band(g: &Graph, m: usize, edits: usize, head: &[usize], next: &[usize]) -> Result<Band> {
    let n = g.dag().nodes().len();
    let mut rank = filled(n + 1, 0)?;
    let mut lengths = buffer(n + 1)?;
    // Rank zero is the source. Entry k + 1 is the range of walk
    // lengths reaching and including the byte at node index k.
    lengths.push((0usize, 0usize));
    for (v, _) in g.dag().nodes() {
        let mut arc = head[v];
        let (mut shortest, mut longest) = (usize::MAX, 0);
        while arc != g.edges().len() {
            let u = g.edges()[arc].from;
            let (lo, hi) = lengths[rank[u]];
            shortest = shortest.min(lo + 1);
            longest = longest.max(hi + 1);
            arc = next[arc];
        }
        rank[v] = lengths.len();
        lengths.push((shortest, longest));
    }

    // A prefix consuming i draft bytes and j graph bytes costs at
    // least |i - j|. Keep equality with the known optimum for all ties.
    // Lengths can jump at a join. Scan from each end only until the first
    // possible rank. As i decreases the right test can only get stricter,
    // and as i increases the left test can only get stricter.
    // The dense eligibility check in resolve bounds the sum of all
    // row lengths by 24 million, even on a 32-bit target.
    let mut rows = filled(m + 1, Row::default())?;
    let mut end = n;
    for (i, row) in rows.iter_mut().enumerate().rev() {
        while end > 0 && i + edits < lengths[end].0 {
            end -= 1;
        }
        row.end = end;
    }
    let (mut first, mut cells) = (0, 0);
    for (i, row) in rows.iter_mut().enumerate() {
        while first < n && lengths[first + 1].1 + edits < i {
            first += 1;
        }
        row.first = first.min(row.end);
        row.offset = cells;
        cells += row.end - row.first;
    }
    Ok(Band { rows, rank, cells })
}

// Each row consumes one more draft byte. The only predecessors on the
// current row are earlier in DAG order. Equal prices prefer more signed
// support, then a pair, a graph-only step, a draft-only step and lower ID.
fn tied(g: &Graph, word: &[u8], low_noise: bool, edits: usize) -> Result<(Consensus, usize)> {
    let width = g.dag().nodes().len() + 1;
    let (head, next) = super::super::incoming(g).map_err(|_| InputTooLong)?;
    let end = g.edges().len();
    let depth = g.paths().len() as i32;
    let Band { rows, rank, cells } = band(g, word.len(), edits, &head, &next)?;
    let mut back = filled(cells, 0u32)?;
    // Even an unreachable prefix can add at most V + word.len() to
    // this marker. It cannot overflow or win against a valid route.
    let absent = (u32::MAX / 2, 0i32);
    let mut last = filled(width, absent)?;
    let mut here = filled(width, absent)?;
    // Each visited edge contributes at most 2 × depth in magnitude
    // and no edge repeats. The limits give at most 134,218,752 in i32.
    for (row, span) in rows.iter().enumerate() {
        here[SOURCE] = (row as u32, 0);
        for (k, (v, byte)) in span.nodes(g).enumerate() {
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
            back[span.offset + k] = 3 * u as u32 + step;
        }
        // Clear the old row after its last use. An incoming edge may
        // reach back across the entire band to a now absent parent.
        if row != 0 {
            for (v, _) in rows[row - 1].nodes(g) {
                last[v] = absent;
            }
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
        let code = back[rows[row].index(rank[v] - 1)];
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
