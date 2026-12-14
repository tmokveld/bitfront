//! Arbitrary usize scoring units can exceed the SIMD lanes or even overflow
//! the transformed global weights. Evaluate those requests in original units.
//! The length limit bounds every path score and gap cost to fewer than 96 bits.

use super::{AffineAlignment, AffineError, Scoring};
use crate::local::trace::{self, EXTEND_LEFT, EXTEND_UP, LEFT, UP};

#[derive(Clone, Copy, Default)]
struct Reach {
    score: u128,
    start: (usize, usize),
}

impl Reach {
    fn pay(self, cost: u128) -> Self { Self { score: self.score.saturating_sub(cost), ..self } }
}

pub(super) fn solve<const TRACE: bool>(
    q: &[u8], t: &[u8], costs: Scoring, unit: usize, minimum: usize,
) -> Result<Option<AffineAlignment>, AffineError> {
    let swapped = q.len() < t.len();
    let (rows, cols) = if swapped { (t, q) } else { (q, t) };
    let mut edge = Vec::new();
    edge.try_reserve_exact(cols.len())?;
    edge.resize(cols.len(), (Reach::default(), Reach::default()));
    let mut history = Vec::new();
    if TRACE {
        history.try_reserve_exact(rows.len().checked_mul(cols.len()).ok_or(AffineError::InputTooLong)?)?;
    }
    let mut best = Reach::default();
    let mut end = (0, 0);
    let first = costs.open as u128 + costs.extend as u128;
    let gap = |h: Reach, g: Reach, flag| {
        let open = h.pay(first);
        let extend = g.pay(costs.extend as u128);
        if open.score >= extend.score { (open, 0) } else { (extend, flag) }
    };
    for (i, x) in rows.iter().enumerate() {
        let mut diagonal = Reach::default();
        let (mut left, mut horizontal) = (Reach::default(), Reach::default());
        for (j, (y, (above, vertical))) in cols.iter().zip(&mut edge).enumerate() {
            let (up, u) = gap(*above, *vertical, EXTEND_UP);
            let (across, l) = gap(left, horizontal, EXTEND_LEFT);
            let mut h = if x == y {
                Reach { score: diagonal.score + costs.reward as u128, ..diagonal }
            } else { diagonal.pay(costs.mismatch as u128) };
            let mut direction = 0;
            if up.score > h.score { h = up; direction = UP; }
            if across.score > h.score { h = across; direction = LEFT; }
            if diagonal.score == 0 && direction == 0 && h.score > 0 { h.start = (i, j); }
            if TRACE { history.push(direction | u | l); }
            (diagonal, *above, *vertical, left, horizontal) = (*above, h, up, h, across);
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
