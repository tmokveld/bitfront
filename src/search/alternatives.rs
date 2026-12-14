use super::{Continuation, Overhang, dna::Target, overhang::Matrix};
use crate::{Alignment, Error, Op, Run, alignment::push_run};
use std::ops::{ControlFlow, Range};

/// Scratch for ascending endpoints of one oriented query against one target.
#[derive(Default)]
pub(super) struct Alternatives {
    costs: Matrix,
    window: Range<usize>,
    stack: Vec<Frame>,
    departures: Vec<usize>,
    // Exact shortcuts whose N fraction depends on the as-yet unknown start.
    other_ends: Vec<usize>,
    runs: Vec<Run>,
}

#[derive(Clone, Copy)]
struct Position {
    i: usize,
    j: usize,
    spent: usize,
    diagonal: usize,
    // A substitution doesn't separate opposite gaps; an exact match does.
    gap: Option<Op>,
}

impl Position {
    fn step(mut self, op: Op) -> Self {
        self.i -= usize::from(op != Op::Delete);
        self.j -= usize::from(op != Op::Insert);
        self.spent += usize::from(op != Op::Match);
        match op {
            Op::Match => self.gap = None,
            Op::Mismatch => {}
            Op::Insert | Op::Delete => {
                self.gap = Some(op);
                if op == Op::Insert {
                    self.diagonal += 1;
                } else {
                    self.diagonal -= 1;
                }
            }
        }
        self
    }
}

#[derive(Clone, Copy)]
struct Choice {
    op: Op,
    check_end: bool,
}

struct Frame {
    parent: Position,
    siblings: [Option<Choice>; 2],
    departure: usize,
    check_end: bool,
}

fn exact(target: &Target<'_>, query: &[u8], start: usize) -> bool {
    target
        .text
        .get(start..start + query.len())
        .is_some_and(|text| query.iter().zip(text).all(|(&q, &t)| target.equal(q, t)))
}

struct Trace<'a> {
    query: &'a [u8],
    target: &'a Target<'a>,
    query_end: usize,
    text_end: usize,
    k: usize,
    costs: &'a Matrix,
    start: usize,
}

impl Trace<'_> {
    // Rejoining a visited diagonal preserves both ends. On a new diagonal
    // the exact run instead reaches the query end at a different text end.
    // Extending a span with no new Ns cannot invalidate it. Shortening one
    // can, if any N remains, even when the exact run itself contains none.
    fn needs_start(&self, next: Position) -> bool {
        if self.target.max_n.is_none_or(|limit| limit == 1.0) {
            return false;
        }
        let end = next.j + (self.query.len() - next.i);
        let start = if end >= self.text_end {
            self.text_end
        } else {
            // At most one extra target byte per remaining edit.
            next.j.saturating_sub(next.i + (self.k - next.spent))
        };
        self.target.text[start..end].contains(&b'N')
    }

    fn choices(&self, at: Position, departures: &[usize]) -> [Option<Choice>; 3] {
        let Position { i, j, spent, gap, .. } = at;
        let diagonal = (j > self.start).then(|| {
            if self.target.equal(self.query[i - 1], self.target.text[j - 1]) {
                Op::Match
            } else {
                Op::Mismatch
            }
        });
        // Don't break up a perfect prefix. An N-rejected prefix, however,
        // must not hide a shorter valid alignment to this same suffix.
        let gaps = spent < self.k
            && (self.costs.get(i, j) != 0 || !self.target.permits(j.saturating_sub(i)..self.text_end));
        // A deletion at column one would become a leading deletion after clipping.
        let delete = (gaps && i < self.query_end && j > self.start.max(1) && gap != Some(Op::Insert))
            .then_some(Op::Delete);
        let insert = (gaps && gap != Some(Op::Delete)).then_some(Op::Insert);

        let mut ranked = [(usize::MAX, None); 3];
        for (slot, op) in ranked.iter_mut().zip([diagonal, delete, insert]) {
            let Some(op) = op else { continue };
            let next = at.step(op);
            let bound = next.spent + self.costs.get(next.i, next.j);
            if bound > self.k {
                continue;
            }
            let mut check_end = false;
            if next.diagonal != at.diagonal {
                let row = departures[next.diagonal];
                if exact(self.target, &self.query[next.i..row], next.j) {
                    if row != self.query.len() || !self.needs_start(next) {
                        continue;
                    }
                    check_end = true;
                }
            }
            *slot = (bound, Some(Choice { op, check_end }));
        }
        // Stable ties favor overlap, then target-only gaps over query-only ones.
        ranked.sort_by_key(|&(bound, _)| bound);
        ranked.map(|(_, op)| op)
    }
}

impl Alternatives {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn visit(
        &mut self,
        query: &[u8],
        target: &Target<'_>,
        k: usize,
        overhang: Option<Overhang>,
        end: usize,
        partial: bool,
        mut emit: impl FnMut(bool, Range<usize>, &Alignment) -> Continuation,
    ) -> Result<ControlFlow<()>, Error> {
        let text_end = end.min(target.text.len());
        let right = end - text_end;
        let query_end = query.len() - right;
        // In complete-only mode no path can escape a terminal run of Ns
        // covering its entire possible span. Avoid an exponential rejected walk.
        if !partial
            && let Some(limit) = target.max_n
            && limit < 1.0
            && target.text[text_end - 1] == b'N'
            && (limit == 0.0
                || target.text[text_end.saturating_sub(query_end + k)..text_end]
                    .iter()
                    .all(|&b| b == b'N'))
        {
            return Ok(ControlFlow::Continue(()));
        }
        let left_limit = overhang.map_or(0, |h| h.limit(query.len()));
        let mut at = Position {
            i: query_end,
            j: text_end,
            spent: overhang.map_or(0, |h| h.penalty(right)),
            diagonal: k,
            gap: None,
        };

        // A perfect, admissible suffix has only one distinct traceback, even
        // with spare budget. Don't build a quadratic matrix for a long exact hit.
        let overlap = query_end.min(text_end);
        let left = query_end - overlap;
        let perfect = left <= left_limit
            && overhang.is_none_or(|h| h.penalty(left) == 0)
            && exact(target, &query[left..query_end], text_end - overlap)
            && (at.spent == k || target.permits(text_end - overlap..text_end));
        if !perfect {
            // Include one more traceback width so nearby ends share a fill.
            let width = query.len() + k;
            let start = text_end.saturating_sub(width);
            if start < self.window.start || text_end > self.window.end {
                let window = start..target.text.len().min(text_end.saturating_add(width));
                self.costs.fill(query, target, window.clone(), overhang)?;
                self.window = window;
            }
            // Every step off a diagonal costs one, so only 2k+1 can be reached.
            self.departures.clear();
            self.departures.try_reserve(2 * k + 1)?;
            self.departures.resize(2 * k + 1, query.len());
        }
        let trace = Trace {
            query,
            target,
            query_end,
            text_end,
            k,
            costs: &self.costs,
            start: self.window.start,
        };
        self.stack.clear();
        self.other_ends.clear();
        self.runs.clear();
        let mut path = Alignment {
            score: 0,
            target: text_end..text_end,
            runs: std::mem::take(&mut self.runs),
        };
        if perfect && !partial {
            push_run(&mut path.runs, Op::Match, overlap)?;
            at.i -= overlap;
            at.j -= overlap;
        }
        let outcome = loop {
            // At the left edge there is just one canonical clip. Any excess
            // query bytes have already been consumed as ordinary insertions.
            let complete = at.i == 0 || (at.j == 0 && at.i <= left_limit);
            let mut descend = !complete;
            let report = if complete {
                target.permits(at.j..text_end)
                    && !self.other_ends.iter().any(|&end| target.permits(at.j..end))
            } else {
                partial && at.j < text_end
            };
            if report {
                path.score = at.spent;
                if complete {
                    path.score += overhang.map_or(0, |h| h.penalty(at.i));
                }
                path.target.start = at.j;
                path.runs.reverse();
                let action = emit(complete, at.i..query_end, &path);
                path.runs.reverse();
                match action {
                    Continuation::Continue => {}
                    Continuation::Prune => descend = false,
                    Continuation::Break => break ControlFlow::Break(()),
                }
            }

            let mut choices = if !descend {
                [None; 3]
            } else if perfect {
                [Some(Choice { op: Op::Match, check_end: false }), None, None]
            } else {
                trace.choices(at, &self.departures)
            };
            // Pop exhausted branches until there's another edge to follow.
            // No frames are needed before the first fork.
            while choices[0].is_none() {
                let Some(frame) = self.stack.pop() else { break };
                at = frame.parent;
                if frame.check_end {
                    self.other_ends.pop();
                }
                self.departures[at.diagonal] = frame.departure;
                choices = [frame.siblings[0], frame.siblings[1], None];
                let run = path.runs.last_mut().unwrap();
                run.len -= 1;
                if run.len == 0 {
                    path.runs.pop();
                }
            }
            let [Some(Choice { op, check_end }), second, third] = choices else {
                break ControlFlow::Continue(());
            };
            let next = at.step(op);
            if check_end {
                // Only gaps can add a check, so there are at most k per path.
                self.other_ends.try_reserve(1)?;
                self.other_ends.push(next.j + (query.len() - next.i));
            }
            if !perfect {
                let departure = std::mem::replace(&mut self.departures[at.diagonal], at.i);
                if second.is_some() || !self.stack.is_empty() {
                    self.stack.try_reserve(1)?;
                    self.stack.push(Frame {
                        parent: at,
                        siblings: [second, third],
                        departure,
                        check_end,
                    });
                }
            }
            push_run(&mut path.runs, op, 1)?;
            at = next;
        };
        self.runs = path.runs;
        Ok(outcome)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use Op::{Delete as D, Insert as I, Match as M, Mismatch as X};

    fn literal(text: &[u8]) -> Target<'_> {
        Target {
            text,
            clean: &[],
            max_n: None,
        }
    }

    fn ops(path: &Alignment) -> Vec<Op> {
        path.runs
            .iter()
            .flat_map(|run| std::iter::repeat_n(run.op, run.len))
            .collect()
    }

    #[test]
    fn keeps_tied_gap_placements_and_more_expensive_substitutions() {
        let mut paths = Vec::new();
        let flow = Alternatives::default()
            .visit(b"ACA", &literal(b"ACCA"), 2, None, 4, false, |_, _, path| {
                paths.push((path.score, ops(path)));
                Continuation::Continue
            })
            .unwrap();
        assert_eq!(flow, ControlFlow::Continue(()));
        assert!(paths.contains(&(1, vec![M, D, M, M])));
        assert!(paths.contains(&(1, vec![M, M, D, M])));
        assert!(paths.contains(&(1, vec![X, M, M])));
        assert!(paths.contains(&(2, vec![X, I, M])));
        for (_, path) in paths {
            assert_ne!(path.first(), Some(&D));
            assert_ne!(path.last(), Some(&D));
            for edits in path.split(|&op| op == M) {
                assert!(!edits.contains(&I) || !edits.contains(&D));
            }
        }
    }

    #[test]
    fn pruning_one_suffix_preserves_its_siblings_and_break_stops_the_walk() {
        let target = literal(b"AA");
        let mut walk = Alternatives::default();
        let mut paths = Vec::new();
        let flow = walk
            .visit(b"AAA", &target, 1, None, 2, true, |complete, span, path| {
                if complete {
                    paths.push(ops(path));
                } else if span == (2..3) && path.target == (1..2) {
                    return Continuation::Prune;
                }
                Continuation::Continue
            })
            .unwrap();
        assert_eq!(flow, ControlFlow::Continue(()));
        assert_eq!(paths, [vec![M, M, I]]);
        paths.clear();
        let flow = walk
            .visit(b"AAA", &target, 1, None, 2, false, |_, _, path| {
                paths.push(ops(path));
                Continuation::Break
            })
            .unwrap();
        assert_eq!(flow, ControlFlow::Break(()));
        assert_eq!(paths, [vec![I, M, M]]);
    }

    #[test]
    fn spare_budget_does_not_break_up_an_exact_run() {
        let mut paths = Vec::new();
        let _ = Alternatives::default()
            .visit(b"ACA", &literal(b"CACA"), 2, None, 4, false, |_, _, path| {
                paths.push((path.target.clone(), ops(path)));
                Continuation::Continue
            })
            .unwrap();
        assert_eq!(paths, [(1..4, vec![M, M, M])]);
    }

    #[test]
    fn clips_both_ends_once_and_charges_excess_as_insertions() {
        let overhang = Overhang {
            cost: 0.75,
            max: Some(2),
        };
        let mut paths = Vec::new();
        let _ = Alternatives::default()
            .visit(
                b"TTTACGG",
                &literal(b"AC"),
                3,
                Some(overhang),
                4,
                false,
                |_, span, path| {
                    paths.push((span, path.target.clone(), path.score, ops(path)));
                    Continuation::Continue
                },
            )
            .unwrap();
        assert_eq!(paths, [(2..5, 0..2, 3, vec![I, M, M])]);
    }

    #[test]
    fn rejected_wildcard_match_does_not_hide_a_shorter_path() {
        let target = Target {
            text: b"NCA",
            clean: &[],
            max_n: Some(0.0),
        };
        let mut paths = Vec::new();
        let _ = Alternatives::default()
            .visit(b"ACA", &target, 1, None, 3, false, |_, _, path| {
                paths.push((path.target.clone(), path.score, ops(path)));
                Continuation::Continue
            })
            .unwrap();
        assert_eq!(paths, [(1..3, 1, vec![I, M, M])]);
    }
}
