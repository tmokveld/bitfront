//! Singletrack traceback from match-extended offsets alone. No I/D history,
//! backpointers, per-byte operations or padding for free overhangs.

use super::compute::{Hit, Path};
use super::{Aligner, Error, Summary};
use crate::alignment::push_run;
use crate::wavefront::{UNREACHABLE, matching_words};
use crate::{Op, Run};

struct Step {
    op: Op,
    len: usize,
    matches: usize,
    previous_score: usize,
}

impl Aligner {
    pub(super) fn trace(
        &self, query: &[u8], target: &[u8], hit: Hit, mut runs: Option<&mut Vec<Run>>,
    ) -> Result<Summary, Error> {
        let mut emit = |op, len| {
            if let Some(runs) = &mut runs {
                push_run(runs, op, len).map_err(|_| Error::InputTooLong)?;
            }
            Ok::<_, Error>(())
        };
        let score = hit.score;
        let (query_end, target_end) = match hit.path {
            Path::SingleGap { query, target, prefix } => {
                let matches = query.len().min(target.len());
                let gap = if query.len() > target.len() { Op::Insert } else { Op::Delete };
                emit(Op::Match, matches - prefix)?;
                emit(gap, query.len().abs_diff(target.len()))?;
                emit(Op::Match, prefix)?;
                return Ok(Summary { score, query, target, matches });
            }
            Path::Wavefront { query_end, target_end } => (query_end, target_end),
        };
        let (mut q, mut t) = (query_end, target_end);
        let mut remaining = score;
        let mut matches = 0;
        while remaining != 0 {
            let equal = matching_words::<true>(&query[..q], &target[..t]);
            let step = self.predecessor(remaining, q, t, equal);
            emit(Op::Match, step.matches)?;
            emit(step.op, step.len)?;
            matches += step.matches;
            q -= step.matches + if step.op == Op::Delete { 0 } else { step.len };
            t -= step.matches + if step.op == Op::Insert { 0 } else { step.len };
            remaining = step.previous_score;
        }
        // Score zero consists of matches back to an axis, never free gaps
        // on both inputs. What remains on that axis is outside the path.
        let first = q.min(t);
        emit(Op::Match, first)?;
        Ok(Summary {
            score, query: q - first..query_end, target: t - first..target_end,
            matches: matches + first,
        })
    }

    fn predecessor(&self, score: usize, q: usize, t: usize, equal: usize) -> Step {
        let history = &self.workspace.matches;
        let k = t as i32 - q as i32;
        let low = (t - equal) as i32;
        // A substitution must precede the entire equality window. A gap
        // may end *inside* it, notably in homopolymers and tandem repeats.
        if equal < q.min(t) && let Some(previous_score) = score.checked_sub(self.mismatch)
            && history.at(previous_score).get(k, UNREACHABLE) == low - 1
        {
            return Step { op: Op::Mismatch, len: 1, matches: equal, previous_score };
        }
        // Break ties by shorter gap, then piece order, then target-only
        // before query-only (WFA's insertion is a SAM deletion).
        for len in 1..=q.max(t) {
            let mut affordable = false;
            for gap in std::iter::once(self.first).chain(self.second) {
                let Some(previous_score) = gap.cost(len).and_then(|cost| score.checked_sub(cost)) else {
                    continue;
                };
                affordable = true;
                let row = history.at(previous_score);
                if len <= t {
                    let h = row.get(k - len as i32, UNREACHABLE);
                    if h >= 0 && h >= low - len as i32 && h <= (t - len) as i32 {
                        return Step { op: Op::Delete, len, matches: t - len - h as usize, previous_score };
                    }
                }
                if len <= q {
                    let h = row.get(k + len as i32, UNREACHABLE);
                    if h >= low && h <= t as i32 {
                        return Step { op: Op::Insert, len, matches: t - h as usize, previous_score };
                    }
                }
            }
            if !affordable { break; }
        }
        unreachable!("every nonzero optimal M cell has a substitution or a gap predecessor")
    }
}
