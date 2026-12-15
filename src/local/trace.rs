//! Trace affine paths from SIMD cell scores or wide scalar decisions.

use super::Scoring;
use crate::{Error, Op, Run, alignment::push_run};

// A positive cell either came from the diagonal or from a gap whose
// opening cell scored H + open + len*extend. Search both axes in lockstep:
// probing the losing axis costs at most one extra lookup per consumed byte.
pub(super) fn from_scores<const REVERSE: bool>(
    rows: &[u8], cols: &[u8], swapped: bool, costs: Scoring, mut score: usize,
    at: impl Fn(usize, usize) -> usize, runs: &mut Vec<Run>,
) -> Result<(usize, usize), Error> {
    let (mut i, mut j) = (rows.len(), cols.len());
    'path: while score > 0 {
        let x = rows[if REVERSE { rows.len() - i } else { i - 1 }];
        let y = cols[if REVERSE { cols.len() - j } else { j - 1 }];
        let diag = at(i - 1, j - 1);
        let paired = if x == y { diag + costs.reward } else { diag.saturating_sub(costs.mismatch) };
        if paired == score {
            push_run(runs, if x == y { Op::Match } else { Op::Mismatch }, 1)?;
            i -= 1;
            j -= 1;
            score = diag;
            continue;
        }
        // Both axes intersect each strip band in contiguous intervals.
        // A positive opening cell therefore certifies the whole gap.
        // Recover a *whole* gap from H alone. The cheaper affine
        // function can change with len, never within the run. Lane
        // penalties and lengths are bounded by i32::MAX.
        for len in 1..i.max(j) {
            let price = costs.gaps.map(|g| g.open as u64 + len as u64 * g.extend as u64);
            let want = score as u64 + price[0].min(price[1]);
            if want > i32::MAX as u64 { break; }
            if len < i && at(i - len, j) == want as usize {
                score = want as usize;
                push_run(runs, if swapped { Op::Delete } else { Op::Insert }, len)?;
                i -= len;
                continue 'path;
            }
            if len < j && at(i, j - len) == want as usize {
                score = want as usize;
                push_run(runs, if swapped { Op::Insert } else { Op::Delete }, len)?;
                j -= len;
                continue 'path;
            }
        }
        unreachable!("a positive non-diagonal cell has a gap predecessor");
    }
    if !REVERSE { runs.reverse(); }
    Ok((i, j))
}

// A local gap can continue through a cell whose best path is diagonal.
// Low bits select diagonal (0), up/left (1/2) or long up/left (3/4).
// Bits 3..6 retain each state's independent continuation decision.
pub(super) fn continuation(direction: u8) -> u8 { 1 << (direction + 2) }

// The scalar solver already knows the start and end of both spans.
pub(super) fn from_decisions(
    rows: &[u8], cols: &[u8], swapped: bool, code: impl Fn(usize, usize) -> u8,
) -> Result<Vec<Run>, Error> {
    let (mut i, mut j) = (rows.len(), cols.len());
    let mut runs = Vec::new();
    let mut direction = 0;
    while i != 0 || j != 0 {
        let cell = code(i - 1, j - 1);
        if direction == 0 { direction = cell & 7; }
        let op = if direction == 0 {
            i -= 1;
            j -= 1;
            if rows[i] == cols[j] { Op::Match } else { Op::Mismatch }
        } else {
            let up = direction & 1 != 0;
            if up { i -= 1; } else { j -= 1; }
            if cell & continuation(direction) == 0 { direction = 0; }
            if up != swapped { Op::Insert } else { Op::Delete }
        };
        push_run(&mut runs, op, 1)?;
    }
    runs.reverse();
    Ok(runs)
}
