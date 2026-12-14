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
        score += costs.open;
        for len in 1..i.max(j) {
            score += costs.extend;
            if len < i && at(i - len, j) == score {
                push_run(runs, if swapped { Op::Delete } else { Op::Insert }, len)?;
                i -= len;
                continue 'path;
            }
            if len < j && at(i, j - len) == score {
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
// Record both continuation bits independently of the winning direction.
pub(super) const UP: u8 = 1;
pub(super) const LEFT: u8 = 2;
pub(super) const EXTEND_UP: u8 = 4;
pub(super) const EXTEND_LEFT: u8 = 8;

// The scalar solver already knows the start and end of both spans.
pub(super) fn from_decisions(
    rows: &[u8], cols: &[u8], swapped: bool, code: impl Fn(usize, usize) -> u8,
) -> Result<Vec<Run>, Error> {
    let (mut i, mut j) = (rows.len(), cols.len());
    let mut runs = Vec::new();
    let mut direction = 0;
    while i != 0 || j != 0 {
        let cell = code(i - 1, j - 1);
        if direction == 0 { direction = cell & (UP | LEFT); }
        let op = match direction {
            UP => {
                i -= 1;
                if cell & EXTEND_UP == 0 { direction = 0; }
                if swapped { Op::Delete } else { Op::Insert }
            }
            LEFT => {
                j -= 1;
                if cell & EXTEND_LEFT == 0 { direction = 0; }
                if swapped { Op::Insert } else { Op::Delete }
            }
            _ => {
                i -= 1;
                j -= 1;
                if rows[i] == cols[j] { Op::Match } else { Op::Mismatch }
            }
        };
        push_run(&mut runs, op, 1)?;
    }
    runs.reverse();
    Ok(runs)
}
