//! Arbitrary usize scoring units can exceed the SIMD lanes or even overflow
//! the transformed global weights. Evaluate those requests in original units.
//! The length limit bounds every path score and gap cost to fewer than 96 bits.

use super::{AffineAlignment, AffineError, Scoring};
use crate::local::trace;

#[derive(Clone, Copy, Default)]
struct Reach {
    score: u128,
    start: (usize, usize),
}

impl Reach {
    fn pay(self, cost: u128) -> Self { Self { score: self.score.saturating_sub(cost), ..self } }
}

#[derive(Default)]
pub(super) struct Workspace {
    // Each column stores H followed by one vertical reach per active piece.
    edge: Vec<Reach>,
    history: Vec<u8>,
}

// Retain up to a 4096-square decision matrix. Larger buffers belong to
// this call alone, leaving the warmed allocation intact even on errors.
const RETAIN_BYTES: usize = 16 * 1024 * 1024;

fn prepare<'a, T>(cached: &'a mut Vec<T>, spill: &'a mut Vec<T>, len: usize) -> Result<&'a mut Vec<T>, AffineError> {
    let buffer = if len <= RETAIN_BYTES / size_of::<T>() { cached } else { spill };
    if len > buffer.capacity() {
        // Neither the edge nor the decisions need copying on growth.
        *buffer = Vec::new();
        buffer.try_reserve_exact(len)?;
    } else {
        buffer.clear();
    }
    Ok(buffer)
}

pub(super) fn solve<const TRACE: bool, const N: usize>(
    q: &[u8], t: &[u8], costs: Scoring, unit: usize, minimum: usize, scratch: &mut Workspace,
) -> Result<Option<AffineAlignment>, AffineError> {
    let swapped = q.len() < t.len();
    let (rows, cols) = if swapped { (t, q) } else { (q, t) };
    let mut spill = Workspace::default();
    let len = cols.len().checked_mul(N + 1).ok_or(AffineError::InputTooLong)?;
    let edge = prepare(&mut scratch.edge, &mut spill.edge, len)?;
    edge.resize(len, Reach::default());
    let history = if TRACE {
        let cells = rows.len().checked_mul(cols.len()).ok_or(AffineError::InputTooLong)?;
        prepare(&mut scratch.history, &mut spill.history, cells)?
    } else { &mut spill.history };
    let mut best = Reach::default();
    let mut end = (0, 0);
    for (i, x) in rows.iter().enumerate() {
        let mut diagonal = Reach::default();
        let (mut left, mut horizontal) = (Reach::default(), [Reach::default(); N]);
        for (j, (y, cell)) in cols.iter().zip(edge.chunks_exact_mut(N + 1)).enumerate() {
            let above = cell[0];
            let mut h = if x == y {
                Reach { score: diagonal.score + costs.reward as u128, ..diagonal }
            } else { diagonal.pay(costs.mismatch as u128) };
            let (mut direction, mut flags) = (0, 0);
            for p in 0..N {
                let g = costs.gaps[p];
                let first = g.open as u128 + g.extend as u128;
                let mut step = |from: Reach, gap: &mut Reach, dir: u8| {
                    let (open, extend) = (from.pay(first), gap.pay(g.extend as u128));
                    *gap = if open.score >= extend.score { open } else {
                        flags |= trace::continuation(dir);
                        extend
                    };
                    if gap.score > h.score { h = *gap; direction = dir; }
                };
                step(above, &mut cell[p + 1], 1 + 2 * p as u8);
                step(left, &mut horizontal[p], 2 + 2 * p as u8);
            }
            if diagonal.score == 0 && direction == 0 && h.score > 0 { h.start = (i, j); }
            if TRACE { history.push(direction | flags); }
            (diagonal, cell[0], left) = (above, h, h);
            if h.score > best.score { best = h; end = (i + 1, j + 1); }
        }
    }
    if best.score < minimum as u128 { return Ok(None); }
    let score = (best.score * unit as u128).try_into().map_err(|_| AffineError::ScoreOverflow)?;
    let (mut query, mut target) = (best.start.0..end.0, best.start.1..end.1);
    let runs = if TRACE {
        trace::from_decisions(&rows[query.clone()], &cols[target.clone()], swapped, |i, j| {
            history[(i + query.start) * cols.len() + j + target.start]
        })?
    } else { Vec::new() };
    if swapped { std::mem::swap(&mut query, &mut target); }
    Ok(Some(AffineAlignment { score, query, target, runs }))
}
