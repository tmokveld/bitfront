//! Infix DP at record boundaries. A left clip changes the initial column;
//! a right clip reads a shorter query at the last real text column.

use super::{Overhang, dna::Target};
use crate::{Alignment, Error, Op, alignment::push_run};
use std::{mem, ops::Range};

// (score, clipped query bytes). A window inside the record has no discount.
fn boundary(m: usize, start: usize, overhang: Option<Overhang>) -> impl Iterator<Item = (usize, usize)> {
    let discount = overhang.filter(|_| start == 0);
    let limit = discount.map_or(0, |o| o.limit(m));
    (0..=m).map(move |i| {
        let clip = i.min(limit);
        (i - clip + discount.map_or(0, |o| o.penalty(clip)), clip)
    })
}

// For a path, carry (left clip, target start) and prefer more overlap on
// score ties. Scores alone need neither coordinate, so use T = ().
type Cell<T> = (usize, T);

#[inline]
fn step<T: Copy + Ord>(diagonal: Cell<T>, left: Cell<T>, up: Cell<T>, equal: bool) -> (Cell<T>, Op) {
    let mut best = (diagonal.0 + usize::from(!equal), diagonal.1);
    let mut op = if equal { Op::Match } else { Op::Mismatch };
    for (parent, gap) in [(left, Op::Delete), (up, Op::Insert)] {
        let candidate = (parent.0 + 1, parent.1);
        if candidate < best {
            best = candidate;
            op = gap;
        }
    }
    (best, op)
}

/// Alternative paths need the lower bound at every predecessor, not just
/// the optimal predecessor. Keep whole columns, indexed by absolute text end.
#[derive(Default)]
pub(super) struct Matrix {
    start: usize,
    height: usize,
    scores: Vec<usize>,
}

impl Matrix {
    pub(super) fn fill(
        &mut self,
        query: &[u8],
        target: &Target<'_>,
        window: Range<usize>,
        overhang: Option<Overhang>,
    ) -> Result<(), Error> {
        self.start = window.start;
        self.height = query.len() + 1;
        let size = self
            .height
            .checked_mul(window.len() + 1)
            .ok_or(Error::InputTooLong)?;
        let scores = &mut self.scores;
        scores.clear();
        scores.try_reserve(size)?;
        scores.extend(boundary(query.len(), self.start, overhang).map(|(score, _)| score));
        for &b in &target.text[window] {
            let prev = scores.len() - self.height;
            let mut up = (0, ());
            scores.push(0);
            for (i, &a) in query.iter().enumerate() {
                let diagonal = (scores[prev + i], ());
                let left = (scores[prev + i + 1], ());
                (up, _) = step(diagonal, left, up, target.equal(a, b));
                scores.push(up.0);
            }
        }
        Ok(())
    }

    #[inline]
    pub(super) fn get(&self, i: usize, j: usize) -> usize {
        self.scores[(j - self.start) * self.height + i]
    }
}

fn column<T>(
    m: usize,
    used: usize,
    start: usize,
    overhang: Overhang,
    origin: impl Fn(usize, usize) -> T,
) -> Result<Vec<Cell<T>>, Error> {
    let mut cells = Vec::new();
    cells.try_reserve_exact(used + 1)?;
    cells.extend(
        boundary(m, start, Some(overhang))
            .take(used + 1)
            .map(|(s, c)| (s, origin(c, start))),
    );
    Ok(cells)
}

fn advance<T: Copy + Ord>(
    cells: &mut [Cell<T>],
    query: &[u8],
    target: &Target<'_>,
    j: usize,
    start: T,
    mut record: impl FnMut(Op),
) {
    let b = target.text[j];
    let mut up = (0, start);
    let mut diagonal = mem::replace(&mut cells[0], up);
    for (cell, &a) in cells[1..].iter_mut().zip(query) {
        let (next, op) = step(diagonal, *cell, up, target.equal(a, b));
        diagonal = mem::replace(cell, next);
        up = next;
        record(op);
    }
}

pub(super) fn prefix<E: From<super::Error>>(
    query: &[u8],
    target: &Target<'_>,
    k: usize,
    overhang: Overhang,
    visit: impl FnMut(usize, usize) -> Result<(), E>,
) -> Result<(), E> {
    let end = target.text.len().min(query.len() + k);
    scan::<false, E>(query, target, k, overhang, 0..end, visit)
}

pub(super) fn suffix<E: From<super::Error>>(
    query: &[u8],
    target: &Target<'_>,
    k: usize,
    overhang: Overhang,
    visit: impl FnMut(usize, usize) -> Result<(), E>,
) -> Result<(), E> {
    let n = target.text.len();
    if overhang.limit(query.len()) == 0 || overhang.penalty(1) > k {
        return Ok(());
    }
    // Every right clip removes at least one query byte and costs at least
    // penalty(1); only the remaining budget can pay for extra target bytes.
    let width = query.len() - 1 + k - overhang.penalty(1);
    scan::<true, E>(query, target, k, overhang, n.saturating_sub(width)..n, visit)
}

fn scan<const RIGHT: bool, E: From<super::Error>>(
    query: &[u8],
    target: &Target<'_>,
    k: usize,
    overhang: Overhang,
    window: Range<usize>,
    mut visit: impl FnMut(usize, usize) -> Result<(), E>,
) -> Result<(), E> {
    if window.is_empty() {
        return Ok(());
    }
    // Only an active N filter needs the exact span during scoring. Propagate
    // its start in the rolling column so tied paths agree with traceback.
    if target.max_n.is_some_and(|limit| limit < 1.0) && target.text[window.clone()].contains(&b'N') {
        sweep::<RIGHT, _, E>(
            query,
            target,
            k,
            overhang,
            window,
            |c, s| (c, s),
            |end, score, (_, start)| {
                if target.permits(start..end.min(target.text.len())) {
                    visit(end, score)?;
                }
                Ok(())
            },
        )
    } else {
        sweep::<RIGHT, _, E>(
            query,
            target,
            k,
            overhang,
            window,
            |_, _| (),
            |end, score, ()| visit(end, score),
        )
    }
}

fn sweep<const RIGHT: bool, T: Copy + Ord, E: From<super::Error>>(
    query: &[u8],
    target: &Target<'_>,
    k: usize,
    overhang: Overhang,
    window: Range<usize>,
    origin: impl Fn(usize, usize) -> T,
    mut visit: impl FnMut(usize, usize, T) -> Result<(), E>,
) -> Result<(), E> {
    let m = query.len();
    let used = m - usize::from(RIGHT);
    let mut cells = column(m, used, window.start, overhang, &origin).map_err(super::Error::from)?;
    for j in window {
        advance(&mut cells, query, target, j, origin(0, j + 1), |_| {});
        if !RIGHT && cells[m].0 <= k {
            visit(j + 1, cells[m].0, cells[m].1)?;
        }
    }
    if RIGHT {
        for clip in 1..=overhang.limit(m) {
            let penalty = overhang.penalty(clip);
            if penalty > k {
                break;
            }
            let (distance, start) = cells[m - clip];
            if distance + penalty <= k {
                visit(target.text.len() + clip, distance + penalty, start)?;
            }
        }
    }
    Ok(())
}

pub(super) fn traceback(
    query: &[u8],
    target: &Target<'_>,
    end: usize,
    score: usize,
    overhang: Overhang,
) -> Result<(Range<usize>, Alignment), Error> {
    let real = end.min(target.text.len());
    let right = end - real;
    let used = query.len() - right;
    let distance = score - overhang.penalty(right);
    let start = real.saturating_sub(used + distance);
    let mut cells = column(query.len(), used, start, overhang, |c, s| (c, s))?;
    let size = used.checked_mul(real - start).ok_or(Error::InputTooLong)?;
    let mut directions = Vec::new();
    directions.try_reserve_exact(size)?;
    for j in start..real {
        advance(&mut cells, query, target, j, (0, j + 1), |op| directions.push(op));
    }
    let (best, (clip, first)) = cells[used];
    debug_assert_eq!(best, distance);
    debug_assert!(clip < used && first < real);
    let mut runs = Vec::new();
    let (mut i, mut j) = (used, real);
    while i > 0 && j > start {
        let op = directions[(j - start - 1) * used + i - 1];
        push_run(&mut runs, op, 1)?;
        i -= usize::from(op != Op::Delete);
        j -= usize::from(op != Op::Insert);
    }
    // The left boundary may include ordinary insertions beyond the cap.
    push_run(&mut runs, Op::Insert, i - clip)?;
    runs.reverse();
    Ok((
        clip..used,
        Alignment {
            score,
            target: first..real,
            runs,
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    // Enumerate spans and independent global edit scripts rather than using
    // the production boundary recurrence or its traceback tie rules.
    fn distance(a: &[u8], b: &[u8]) -> usize {
        if a.is_empty() || b.is_empty() {
            return a.len() + b.len();
        }
        let diagonal = distance(&a[1..], &b[1..]) + usize::from(a[0] != b[0]);
        diagonal.min(1 + distance(&a[1..], b).min(distance(a, &b[1..])))
    }

    fn brute(query: &[u8], text: &[u8], end: usize, overhang: Overhang) -> usize {
        let real = end.min(text.len());
        let used = query.len() - (end - real);
        let mut best = usize::MAX;
        for clip in 0..=overhang.max.unwrap_or(used).min(used - 1) {
            let penalty =
                (clip as f32 * overhang.cost) as usize + ((end - real) as f32 * overhang.cost) as usize;
            for start in 0..if clip == 0 { real } else { 1 } {
                best = best.min(penalty + distance(&query[clip..used], &text[start..real]));
            }
        }
        best
    }

    fn replay(query: &[u8], target: &Target<'_>, end: usize, score: usize, overhang: Overhang) {
        let (pattern, hit) = traceback(query, target, end, score, overhang).unwrap();
        let right = query.len() - pattern.end;
        assert_eq!(hit.score, score);
        assert_eq!(hit.target.end, end.min(target.text.len()));
        assert_eq!(hit.target.end + right, end);
        assert!(!pattern.is_empty() && !hit.target.is_empty());
        assert!(pattern.start == 0 || hit.target.start == 0);
        assert!(pattern.start.max(right) <= overhang.limit(query.len()));
        let (mut i, mut j) = (pattern.start, hit.target.start);
        let mut cost = overhang.penalty(i) + overhang.penalty(right);
        let mut previous = None;
        for run in hit.runs {
            assert!(run.len > 0 && previous != Some(run.op));
            previous = Some(run.op);
            for _ in 0..run.len {
                if matches!(run.op, Op::Match | Op::Mismatch) {
                    assert_eq!(run.op == Op::Match, target.equal(query[i], target.text[j]));
                }
                i += usize::from(run.op != Op::Delete);
                j += usize::from(run.op != Op::Insert);
                cost += usize::from(run.op != Op::Match);
            }
        }
        assert_eq!((i, j, cost), (pattern.end, hit.target.end, score));
    }

    fn words(len: usize) -> impl Iterator<Item = Vec<u8>> {
        (0usize..1 << len).map(move |bits| (0..len).map(|i| b"AC"[(bits >> i) & 1]).collect())
    }

    #[test]
    fn alternative_bounds_discount_only_the_original_left_edge() {
        let query = b"TTACA";
        let target = Target {
            text: b"ACAGACA",
            clean: &[],
            max_n: None,
        };
        let overhang = Overhang {
            cost: 0.5,
            max: Some(2),
        };
        let ordinary = Overhang {
            cost: 1.0,
            max: Some(0),
        };
        let mut matrix = Matrix::default();
        for (window, discount) in [(0..4, Some(overhang)), (4..7, Some(overhang)), (0..3, None)] {
            matrix.fill(query, &target, window.clone(), discount).unwrap();
            let policy = if window.start == 0 {
                discount.unwrap_or(ordinary)
            } else {
                ordinary
            };
            for j in window.start + 1..=window.end {
                for i in 1..=query.len() {
                    let expected = brute(
                        &query[..i],
                        &target.text[window.clone()],
                        j - window.start,
                        policy,
                    );
                    assert_eq!(matrix.get(i, j), expected, "{i} {j} {window:?}");
                }
            }
        }
    }

    #[test]
    fn clipped_ends_and_paths_match_exhaustive_spans() {
        for query in (1..=4).flat_map(words) {
            for text in (0..=4).flat_map(words) {
                let target = Target {
                    text: &text,
                    clean: &[],
                    max_n: None,
                };
                for (cost, max) in [
                    (0.0, None),
                    (0.5, None),
                    (0.75, Some(2)),
                    (0.0, Some(0)),
                    (1.0, None),
                ] {
                    let overhang = Overhang { cost, max };
                    let m = query.len();
                    let n = text.len();
                    let limit = max.unwrap_or(m).min(m - 1);
                    let ends = if n == 0 { 0 } else { n + limit };
                    let scores: Vec<_> = (1..=ends)
                        .map(|e| (e, brute(&query, &text, e, overhang)))
                        .collect();
                    for k in [0, m - 1] {
                        let mut actual = Vec::new();
                        let mut visit = |end, score| {
                            actual.push((end, score));
                            Ok::<_, crate::search::Error>(())
                        };
                        prefix(&query, &target, k, overhang, &mut visit).unwrap();
                        suffix(&query, &target, k, overhang, &mut visit).unwrap();
                        let expected: Vec<_> = scores
                            .iter()
                            .copied()
                            .filter(|&(e, s)| s <= k && (e <= m + k || e > n))
                            .collect();
                        assert_eq!(actual, expected, "{query:?} {text:?} {overhang:?} {k}");
                        for (end, score) in actual {
                            replay(&query, &target, end, score, overhang);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn iupac_filter_uses_the_traced_span_at_both_edges() {
        let overhang = Overhang { cost: 0.5, max: None };
        for limit in [0.25, 1.0] {
            let target = Target {
                text: b"NAA",
                clean: &[],
                max_n: Some(limit),
            };
            let mut ends = Vec::new();
            let mut visit = |end, score| {
                replay(b"AA", &target, end, score, overhang);
                ends.push(end);
                Ok::<_, crate::search::Error>(())
            };
            prefix(b"AA", &target, 1, overhang, &mut visit).unwrap();
            suffix(b"AA", &target, 1, overhang, &mut visit).unwrap();
            assert_eq!(ends, if limit < 1.0 { vec![3, 4] } else { vec![1, 2, 3, 4] });
        }
    }
}
