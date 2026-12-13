//! Visit splits right to left, tracing each leaf with Singletrack.
//! All pieces share the same scratch space and optional reverse run list.

use super::compute::{Hit, Path};
use super::wavefront::Band;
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
        &mut self, query: &[u8], target: &[u8], hit: Hit, mut runs: Option<&mut Vec<Run>>,
    ) -> Result<Summary, Error> {
        if let Path::Split { query: q, target: t, left, right, starts, query_end, target_end } = hit.path {
            // The split owns no rows. Finish one child before reusing the
            // workspace for its sibling, and merge runs across both seams.
            let suffix = self.piece(
                &query[q.end..query_end], &target[t.end..target_end], Band { lo: 0, hi: 0 }, right, runs.as_deref_mut(),
            )?;
            if let Some(out) = &mut runs && (!q.is_empty() || !t.is_empty()) {
                let op = if q.is_empty() { Op::Delete } else { Op::Insert };
                push_run(out, op, q.len() + t.len()).map_err(|_| Error::InputTooLong)?;
            }
            let prefix = self.piece(&query[..q.start], &target[..t.start], starts, left, runs)?;
            return Ok(Summary {
                score: hit.score, query: prefix.query.start..query_end, target: prefix.target.start..target_end,
                matches: prefix.matches + suffix.matches,
            });
        }
        self.singletrack(query, target, hit, runs)
    }

    fn piece(
        &mut self, query: &[u8], target: &[u8], starts: Band, score: usize, runs: Option<&mut Vec<Run>>,
    ) -> Result<Summary, Error> {
        let hit = self.search_piece(query, target, starts, score)?;
        debug_assert_eq!(hit.score, score);
        self.trace(query, target, hit, runs)
    }

    fn singletrack(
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
            Path::Split { .. } | Path::ScoreOnly => unreachable!("leaf traceback requires an endpoint"),
        };
        let (mut q, mut t) = (query_end, target_end);
        let mut remaining = score;
        let mut matches = 0;
        while remaining != 0 {
            let step = self.predecessor(remaining, &query[..q], &target[..t]);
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

    fn predecessor(&self, score: usize, query: &[u8], target: &[u8]) -> Step {
        let history = &self.workspace.matches;
        let (q, t) = (query.len(), target.len());
        let k = t as i32 - q as i32;
        // Only verify matches between a candidate edit and the current cell.
        // A gap ending here needs no scan, even inside a long repeat. Share
        // verified bytes (and the first unequal byte) across candidates.
        let mut equal = 0;
        let mut stopped = false;
        let mut suffix = |offset: i32, advance: usize| {
            let end = usize::try_from(offset).ok()? + advance;
            let needed = t.checked_sub(end)?;
            if needed > equal && !stopped {
                equal += matching_words::<true>(&query[q - needed..q - equal], &target[end..t - equal]);
                stopped = equal < needed;
            }
            (needed <= equal).then_some(needed)
        };
        // An earlier M cell is fully extended, so if both inputs have a
        // byte left at that cell, those bytes differ.
        if let Some(previous_score) = score.checked_sub(self.mismatch)
            && let Some(matches) = suffix(history.at(previous_score).get(k, UNREACHABLE), 1)
        {
            return Step { op: Op::Mismatch, len: 1, matches, previous_score };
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
                if len <= t && let Some(matches) = suffix(row.get(k - len as i32, UNREACHABLE), len) {
                    return Step { op: Op::Delete, len, matches, previous_score };
                }
                if len <= q && let Some(matches) = suffix(row.get(k + len as i32, UNREACHABLE), 0) {
                    return Step { op: Op::Insert, len, matches, previous_score };
                }
            }
            if !affordable { break; }
        }
        unreachable!("every nonzero optimal M cell has a substitution or a gap predecessor")
    }
}
