//! Dispatch grid paths directly. Visit wavefront splits right to left,
//! tracing each leaf with Singletrack. All pieces share the same scratch
//! space and optional reverse run list.

use super::compute::{Hit, Path, TraceRows};
use super::wavefront::{Band, Rows};
use super::{Aligner, Error, Gap, Summary};
use crate::alignment::push_run;
use crate::wavefront::matching_words;
use crate::{Op, Run};

// All three costs are in the selected leaf's history units.
struct Traceback {
    remaining: usize,
    mismatch: usize,
    gaps: [Option<Gap>; 2],
}

struct Step {
    op: Op,
    len: usize,
    matches: usize,
    previous_score: usize,
}

impl Aligner {
    #[inline]
    pub(super) fn trace(
        &mut self, query: &[u8], target: &[u8], hit: Hit, runs: Option<&mut Vec<Run>>,
    ) -> Result<Summary, Error> {
        // Keep the large function below out of calls that do not need it.
        #[cfg(test)]
        super::tests::path_work();
        if let Path::Joined { matches } = hit.path {
            return Ok(Summary { score: hit.score, query: 0..query.len(), target: 0..target.len(), matches });
        }
        self.retrieve(query, target, hit, runs)
    }

    #[inline(never)]
    fn retrieve(
        &mut self, query: &[u8], target: &[u8], hit: Hit, mut runs: Option<&mut Vec<Run>>,
    ) -> Result<Summary, Error> {
        if let Path::Grid { model, region } = hit.path {
            let result = self.workspace.grid.trace(model, region, query, target, hit.score, runs);
            self.workspace.grid.release();
            return result;
        }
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
        let record = runs.is_some();
        let mut emit = |op, len| {
            if let Some(runs) = &mut runs {
                push_run(runs, op, len).map_err(|_| Error::InputTooLong)?;
            }
            Ok::<_, Error>(())
        };
        let score = hit.score;
        let (query_end, target_end, reduced, prices) = match hit.path {
            Path::Separated(gaps) => {
                let (n, m) = (query.len(), target.len());
                if record {
                    let op = if n > m { Op::Insert } else { Op::Delete };
                    let mut end = n.max(m);
                    for gap in gaps.into_iter().rev().filter(|g| !g.is_empty()) {
                        emit(Op::Match, end - gap.end)?;
                        emit(op, gap.len())?;
                        end = gap.start;
                    }
                    emit(Op::Match, end)?;
                }
                return Ok(Summary { score, query: 0..n, target: 0..m, matches: n.min(m) });
            }
            Path::SingleGap { query, target, prefix } => {
                let matches = query.len().min(target.len());
                let gap = if query.len() > target.len() { Op::Insert } else { Op::Delete };
                emit(Op::Match, matches - prefix)?;
                emit(gap, query.len().abs_diff(target.len()))?;
                emit(Op::Match, prefix)?;
                return Ok(Summary { score, query, target, matches });
            }
            Path::Substitutions { start } => {
                if record {
                    let mut end = query.len();
                    while end != 0 {
                        let same = matching_words::<true>(&query[..end], &target[start..start + end]);
                        emit(Op::Match, same)?;
                        end -= same;
                        if end == 0 { break; }
                        emit(Op::Mismatch, 1)?;
                        end -= 1;
                    }
                }
                let matches = query.len() - score / self.mismatch;
                return Ok(Summary { score, query: 0..query.len(), target: start..start + query.len(), matches });
            }
            Path::Wavefront { query_end, target_end, reduced, prices } => (query_end, target_end, reduced, prices),
            Path::Grid { .. } | Path::Split { .. } | Path::Joined { .. } | Path::ScoreOnly => unreachable!("leaf traceback requires an endpoint"),
        };
        let trace = if let Some(second) = self.second.filter(|_| reduced) {
            let r = second.reduction;
            Traceback { remaining: score / r.unit, mismatch: self.mismatch / r.unit, gaps: [Some(r.gap), None] }
        } else {
            Traceback { remaining: score, mismatch: self.mismatch, gaps: [Some(self.first), self.second.map(|s| s.gap)] }
        };
        let (q, t) = (&query[..query_end], &target[..target_end]);
        let (start_q, start_t, matches) = match self.workspace.history() {
            TraceRows::Compact(rows) => trace.walk(rows, i16::MIN, prices, q, t, emit)?,
            TraceRows::Wide(rows) => trace.walk(rows, i32::MIN, prices, q, t, emit)?,
        };
        Ok(Summary { score, query: start_q..query_end, target: start_t..target_end, matches })
    }
}

// Removing the final byte of each prefix cannot increase its optimal
// price. Thus prices on a diagonal are sorted. Only an exact price is
// a possible predecessor of the optimal cell being traced.
fn table_reach<T: Copy + Into<i32>>(table: &[T], n: usize, m: usize, score: usize, k: i32) -> i32 {
    if k < -(n as i32) || k > m as i32 { return -1; }
    let (i, j) = ((-k).max(0) as usize, k.max(0) as usize);
    let first = i * (m + 1) + j;
    let price = |d: usize| table[first + d * (m + 2)].into() as usize;
    let (mut lo, mut hi) = (0, (n - i).min(m - j) + 1);
    while lo < hi {
        let mid = (lo + hi) / 2;
        if price(mid) <= score { lo = mid + 1; } else { hi = mid; }
    }
    if lo == 0 || price(lo - 1) != score { -1 } else { (j + lo - 1) as i32 }
}

impl Traceback {
    fn walk<T: Copy + Eq + Into<i32>>(
        self, history: &Rows<T>, nil: T, prices: bool, query: &[u8], target: &[u8],
        emit: impl FnMut(Op, usize) -> Result<(), Error>,
    ) -> Result<(usize, usize, usize), Error> {
        if prices {
            let table = history.prices();
            self.walk_with(query, target, |s, k| table_reach(table, query.len(), target.len(), s, k), emit)
        } else {
            self.walk_with(query, target, |s, k| history.at(s).get(k, nil).into(), emit)
        }
    }

    fn walk_with(
        mut self, query: &[u8], target: &[u8], reach: impl Fn(usize, i32) -> i32,
        mut emit: impl FnMut(Op, usize) -> Result<(), Error>,
    ) -> Result<(usize, usize, usize), Error> {
        let (mut q, mut t) = (query.len(), target.len());
        let mut matches = 0;
        while self.remaining != 0 {
            let step = self.predecessor(&reach, &query[..q], &target[..t]);
            emit(Op::Match, step.matches)?;
            emit(step.op, step.len)?;
            matches += step.matches;
            q -= step.matches + if step.op == Op::Delete { 0 } else { step.len };
            t -= step.matches + if step.op == Op::Insert { 0 } else { step.len };
            self.remaining = step.previous_score;
        }
        // Score zero consists of matches back to an axis, never free gaps
        // on both inputs. What remains on that axis is outside the path.
        let first = q.min(t);
        emit(Op::Match, first)?;
        Ok((q - first, t - first, matches + first))
    }

    fn predecessor(
        &self, reach: &impl Fn(usize, i32) -> i32, query: &[u8], target: &[u8],
    ) -> Step {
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
        if let Some(previous_score) = self.remaining.checked_sub(self.mismatch)
            && let Some(matches) = suffix(reach(previous_score, k), 1)
        {
            return Step { op: Op::Mismatch, len: 1, matches, previous_score };
        }
        // Break ties by shorter gap, then piece order, then target-only
        // before query-only (WFA's insertion is a SAM deletion).
        for len in 1..=q.max(t) {
            let mut affordable = false;
            for gap in self.gaps.into_iter().flatten() {
                let Some(previous_score) = gap.cost(len).and_then(|cost| self.remaining.checked_sub(cost)) else {
                    continue;
                };
                affordable = true;
                if len <= t && let Some(matches) = suffix(reach(previous_score, k - len as i32), len) {
                    return Step { op: Op::Delete, len, matches, previous_score };
                }
                if len <= q && let Some(matches) = suffix(reach(previous_score, k + len as i32), 0) {
                    return Step { op: Op::Insert, len, matches, previous_score };
                }
            }
            if !affordable { break; }
        }
        unreachable!("every nonzero optimal M cell has a substitution or a gap predecessor")
    }
}
