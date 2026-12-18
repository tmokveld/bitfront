//! Independent reference used by both the affine tests and the fuzz harness.

use crate::affine::{Aligner, Alignment, Error, Gap, Location, Mode, Summary};
use crate::{AlignmentSteps, Op, Step};
use std::{cmp::Reverse, ops::Range};

#[derive(Clone, Copy, Debug)]
pub struct Costs<'a> {
    pub mismatch: usize,
    pub gaps: &'a [(usize, usize)],
}

impl Costs<'_> {
    pub fn aligner(self) -> Aligner {
        match *self.gaps {
            [(open, extend)] => Aligner::new(self.mismatch, open, extend),
            [(o, e), (p, f)] => Aligner::two_piece(
                self.mismatch, Gap { open: o, extend: e }, Gap { open: p, extend: f },
            ),
            _ => unreachable!(),
        }.unwrap()
    }

    // Price even the losing piece in a wider type. Overflow is a property
    // of the optimum, not of an intermediate candidate or a gap formula.
    fn wide_gap(self, len: usize) -> u128 {
        self.gaps.iter().map(|&(o, e)| o as u128 + len as u128 * e as u128).min().unwrap()
    }

    pub fn gap(self, len: usize) -> usize {
        self.wide_gap(len).try_into().unwrap()
    }
}

fn allowances(mode: Mode, m: usize) -> [usize; 4] {
    match mode {
        Mode::Global => [0; 4],
        Mode::Prefix => [0, 0, 0, m],
        Mode::Suffix => [0, 0, m, 0],
        Mode::Infix => [0, 0, m, m],
        Mode::EndsFree { query_prefix, query_suffix, target_prefix, target_suffix } => {
            [query_prefix, query_suffix, target_prefix, target_suffix]
        }
    }
}

// Scalar DP over complete gaps of every possible length, independent of
// wavefronts, gap states, and traceback. Carry the preferred starting pair
// forward in each cell. Rank ends before starts when selecting the winner.
pub(crate) fn optimum(q: &[u8], t: &[u8], mode: Mode, costs: Costs<'_>) -> Option<Location> {
    let (n, m) = (q.len(), t.len());
    let [qp, qs, tp, ts] = allowances(mode, m);
    let idx = |i: usize, j: usize| i * (m + 1) + j;
    let gaps: Vec<_> = (0..=n.max(m)).map(|len| costs.wide_gap(len)).collect();
    let mut dp = vec![(u128::MAX, Reverse(0), 0); (n + 1) * (m + 1)];
    let mut best = (u128::MAX, 0, Reverse(0), Reverse(0), 0);
    for i in 0..=n {
        for j in 0..=m {
            let from = |i, j, penalty| {
                let (cost, start_t, start_q) = dp[idx(i, j)];
                (cost + penalty, start_t, start_q)
            };
            let mut cell = if (i == 0 && j <= tp) || (j == 0 && i <= qp) {
                (0, Reverse(j), i)
            } else if i != 0 && j != 0 {
                from(i - 1, j - 1, u128::from(q[i - 1] != t[j - 1]) * costs.mismatch as u128)
            } else {
                (u128::MAX, Reverse(0), 0)
            };
            for h in 0..i {
                cell = cell.min(from(h, j, gaps[i - h]));
            }
            for h in 0..j {
                cell = cell.min(from(i, h, gaps[j - h]));
            }
            dp[idx(i, j)] = cell;
            if (i == n && j >= m - ts) || (j == m && i >= n - qs) {
                best = best.min((cell.0, j, Reverse(i), cell.1, cell.2));
            }
        }
    }
    let (score, end_t, Reverse(end_q), Reverse(start_t), start_q) = best;
    Some(Location { score: score.try_into().ok()?, query: start_q..end_q, target: start_t..end_t })
}

fn legal(n: usize, m: usize, mode: Mode, a: &Range<usize>, b: &Range<usize>) {
    let [qp, qs, tp, ts] = allowances(mode, m);
    assert!(a.start <= a.end && a.end <= n && b.start <= b.end && b.end <= m);
    assert!(a.start == 0 || b.start == 0);
    assert!(a.start <= qp && b.start <= tp);
    assert!(a.end == n || b.end == m);
    assert!(n - a.end <= qs && m - b.end <= ts);
}

pub fn replay(q: &[u8], t: &[u8], mode: Mode, costs: Costs<'_>, path: &Alignment) -> Summary {
    let (a, b) = (&path.query, &path.target);
    legal(q.len(), t.len(), mode, a, b);
    let (mut q, mut t) = (&q[a.clone()], &t[b.clone()]);
    let (mut score, mut matches) = (0, 0);
    let mut previous = None;
    let mut steps = path.steps();
    for run in &path.runs {
        let (i, j) = (a.end - q.len(), b.end - t.len());
        assert!(run.len > 0);
        assert_ne!(previous, Some(run.op));
        previous = Some(run.op);
        match run.op {
            Op::Match => {
                assert_eq!(q[..run.len], t[..run.len]);
                matches += run.len;
            }
            Op::Mismatch => {
                assert!(q[..run.len].iter().zip(&t[..run.len]).all(|(x, y)| x != y));
                score += costs.mismatch as u128 * run.len as u128;
            }
            Op::Insert | Op::Delete => score += costs.wide_gap(run.len),
        }
        if run.op != Op::Delete { q = &q[run.len..]; }
        if run.op != Op::Insert { t = &t[run.len..]; }
        assert_eq!(steps.next(), Some(Step {
            op: run.op, query: i..a.end - q.len(), target: j..b.end - t.len(),
        }));
    }
    assert_eq!(steps.next(), None);
    assert_eq!((q.len(), t.len()), (0, 0));
    assert_eq!(score, path.score as u128);
    Summary { score: path.score, query: a.clone(), target: b.clone(), matches }
}

// Rolling absolute costs for larger, small-penalty global cases. Independent
// of lane arithmetic, clipping, tiling, and how far a wavefront reaches.
// Keep using the whole-gap oracle for arbitrary allowances and overflow.
pub fn global_score(q: &[u8], t: &[u8], costs: Costs<'_>) -> usize {
    let mut row: Vec<_> = (0..=t.len()).map(|j| if j == 0 { 0 } else { costs.gap(j) }).collect();
    let mut down = vec![[usize::MAX; 2]; row.len()];
    for (i, &b) in q.iter().enumerate() {
        let mut diag = row[0];
        row[0] = costs.gap(i + 1);
        let mut right = [usize::MAX; 2];
        for j in 1..=t.len() {
            let mut h = diag + usize::from(b != t[j - 1]) * costs.mismatch;
            diag = row[j];
            for (k, &(o, e)) in costs.gaps.iter().enumerate() {
                down[j][k] = down[j][k].min(row[j] + o) + e;
                right[k] = right[k].min(row[j - 1] + o) + e;
                h = h.min(down[j][k]).min(right[k]);
            }
            row[j] = h;
        }
    }
    row[t.len()]
}

pub fn check_global(aligner: &mut Aligner, q: &[u8], t: &[u8], costs: Costs<'_>) {
    let expected = Location { query: 0..q.len(), target: 0..t.len(), score: global_score(q, t, costs) };
    check_result(aligner, q, t, Mode::Global, costs, Some(expected));
}

pub fn check(aligner: &mut Aligner, q: &[u8], t: &[u8], mode: Mode, costs: Costs<'_>) {
    check_result(aligner, q, t, mode, costs, optimum(q, t, mode, costs));
}

fn check_result(
    aligner: &mut Aligner, q: &[u8], t: &[u8], mode: Mode, costs: Costs<'_>, expected: Option<Location>,
) {
    let Some(expected) = expected else {
        assert_eq!(aligner.score(q, t, mode), Err(Error::ScoreOverflow));
        assert_eq!(aligner.locate(q, t, mode), Err(Error::ScoreOverflow));
        assert_eq!(aligner.summary(q, t, mode), Err(Error::ScoreOverflow));
        assert_eq!(aligner.align(q, t, mode), Err(Error::ScoreOverflow));
        assert_eq!(aligner.score_at_most(q, t, mode, usize::MAX), Ok(None));
        assert_eq!(aligner.locate_at_most(q, t, mode, usize::MAX), Ok(None));
        assert_eq!(aligner.summary_at_most(q, t, mode, usize::MAX), Ok(None));
        assert_eq!(aligner.align_at_most(q, t, mode, usize::MAX), Ok(None));
        return;
    };
    let (k, end_q, end_t) = (expected.score, expected.query.end, expected.target.end);
    assert_eq!(aligner.score(q, t, mode), Ok(k), "{q:?} {t:?} {mode:?} {costs:?}");
    let hit = aligner.locate(q, t, mode).unwrap();
    assert_eq!(hit, expected, "{q:?} {t:?} {mode:?} {costs:?}");
    legal(q.len(), t.len(), mode, &hit.query, &hit.target);
    if mode != Mode::Global {
        let global = optimum(&q[hit.query.clone()], &t[hit.target.clone()], Mode::Global, costs);
        assert_eq!(global.unwrap().score, hit.score);
    }
    if k > 0 {
        assert_eq!(aligner.locate_at_most(q, t, mode, k - 1), Ok(None));
        assert_eq!(aligner.align_at_most(q, t, mode, k - 1), Ok(None));
        assert_eq!(aligner.summary_at_most(q, t, mode, k - 1), Ok(None));
        assert_eq!(aligner.score_at_most(q, t, mode, k - 1), Ok(None));
    }
    let path = aligner.align(q, t, mode).unwrap();
    assert_eq!((path.score, path.query.end, path.target.end), (k, end_q, end_t), "{q:?} {t:?} {mode:?} {costs:?}");
    let summary = replay(q, t, mode, costs, &path);
    assert_eq!(aligner.summary(q, t, mode).unwrap(), summary);
    // One extra unit can admit a second opening or switch traceback
    // strategies. Both successful bounds must preserve the chosen path.
    for limit in k..=k.saturating_add(1) {
        assert_eq!(aligner.score_at_most(q, t, mode, limit), Ok(Some(k)));
        assert_eq!(aligner.summary_at_most(q, t, mode, limit).unwrap().as_ref(), Some(&summary));
        assert_eq!(aligner.align_at_most(q, t, mode, limit).unwrap().as_ref(), Some(&path));
        assert_eq!(aligner.locate_at_most(q, t, mode, limit).unwrap().as_ref(), Some(&hit));
    }
}
