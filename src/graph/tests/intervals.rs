//! Enumerate both intervals on each complete raw walk, including both
//! possible empty intervals. Rank complete scripts, never DP predecessors.
//! Shared with the fuzz drivers. No call into the graph solver.

use super::affine_oracle::Costs;
use super::oracle::{Path, S, Span, replay_costs};
use super::scripts::{self, Script};
use crate::graph::{Alignment, Placement};
use crate::{CigarFormat, Op};
use std::{borrow::Borrow, ops::Range};

#[derive(Clone, Copy, Debug)]
pub enum Objective {
    Prefix,
    Infix,
    Overlap([usize; 4]),
    Local(usize),
}

impl Objective {
    pub fn reward(self) -> usize {
        if let Self::Local(r) = self { r } else { 0 }
    }

    pub(super) fn allows(self, m: usize, n: usize, i: usize, j: usize, a: usize, b: usize) -> bool {
        match self {
            Self::Prefix => i == 0 && j == m && a == 0,
            Self::Infix => i == 0 && j == m,
            Self::Local(_) => true,
            Self::Overlap([qp, qs, gp, gs]) => {
                i <= qp && m - j <= qs && a <= gp && n - b <= gs
                    && (i == 0 || a == 0) && (j == m || b == n)
            }
        }
    }
}

struct Pick<'a, T> {
    order: (u128, usize, usize),
    query: Range<usize>,
    span: Span<'a>,
    script: T,
}

impl<T: Borrow<Script>> Pick<'_, T> {
    fn key(&self) -> (usize, &[usize], &[Op]) {
        (self.span.start, self.span.ids, &self.script.borrow().steps)
    }

    fn beats(&self, old: &Self) -> bool {
        self.order.cmp(&old.order).then_with(|| scripts::compare(self.key(), old.key())).is_lt()
    }
}

// Exhaustive tests can cache an optimal script per pair of byte slices.
// Equal suffixes on a fixed walk see the same predecessor IDs. This
// makes that cache independent of which graph spelled each slice.
pub fn select<T: Borrow<Script>>(
    q: &[u8], paths: &[Path], mode: Objective, mut script: impl FnMut(&[u8], &[u8]) -> T,
) -> Option<Placement> {
    let m = q.len();
    let reward = mode.reward() as u128;
    let mut best = None;
    for path in paths {
        let n = path.ids.len();
        for a in 0..=n {
            let start = path.ids[..a].last().copied().unwrap_or(S);
            for b in a..=n {
                let span = Span { start, ids: &path.ids[a..b], text: &path.text[a..b] };
                for i in 0..=m {
                    for j in i..=m {
                        if !mode.allows(m, n, i, j, a, b) { continue; }
                        let script = script(&q[i..j], span.text);
                        let loss = script.borrow().price + ((m - j + i) as u128) * reward;
                        let order = if reward == 0 { (loss, span.end(), j) } else { (loss, j, span.end()) };
                        let offer = Pick { order, query: i..j, span, script };
                        if best.as_ref().is_none_or(|old| offer.beats(old)) { best = Some(offer); }
                    }
                }
            }
        }
    }
    let Pick { span, query, script, order: (loss, ..) } = best.unwrap();
    let value = if reward == 0 { loss } else { m as u128 * reward - loss };
    let score = usize::try_from(value).ok()?;
    Some(Placement {
        start: span.start, end: span.end(),
        alignment: Alignment { score, query, walk: span.ids.to_vec(), runs: script.borrow().runs() },
    })
}

pub fn tiny(q: &[u8], paths: &[Path], costs: Costs<'_>, mode: Objective) -> Option<Placement> {
    select(q, paths, mode, |x, y| scripts::scored(x, y, costs, mode.reward()))
}

// Find a single complete path witnessing the reported cuts, vertices
// and both flanks, then reprice the actual runs in the original units.
pub fn replay(q: &[u8], paths: &[Path], costs: Costs<'_>, mode: Objective, hit: &Placement) {
    let h = &hit.alignment;
    let (i, j) = (h.query.start, h.query.end);
    let text = paths.iter().find_map(|path| {
        let a = if hit.start == S { 0 } else { 1 + path.ids.iter().position(|&id| id == hit.start)? };
        let b = a + h.walk.len();
        (path.ids.get(a..b) == Some(&h.walk) && mode.allows(q.len(), path.ids.len(), i, j, a, b))
            .then(|| &path.text[a..b])
    }).expect("no complete walk witnesses both clips");
    assert_eq!(hit.end, h.walk.last().copied().unwrap_or(hit.start));
    let cost = replay_costs(&q[i..j], text, costs, &h.runs);
    let mut matches = 0;
    let mut cigar = String::new();
    for run in &h.runs {
        cigar.push_str(&run.len.to_string());
        cigar.push(match run.op {
            Op::Match => { matches += run.len; '=' }
            Op::Mismatch => 'X',
            Op::Insert => 'I',
            Op::Delete => 'D',
        });
    }
    assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), cigar);
    if let Objective::Local(reward) = mode {
        assert_eq!(h.score as u128 + cost, matches as u128 * reward as u128);
    } else {
        assert_eq!(h.score as u128, cost);
    }
}

#[cfg(test)]
mod tests {
    use super::{Objective::*, *};
    use crate::graph::tests::oracle::Input;

    #[test]
    fn independent_crop_and_script_choices() {
        let costs = Costs { mismatch: 2, gaps: &[(3, 1)] };
        for (q, t, mode, score, range, cuts, cigar) in [
            (&b"A"[..], &b"AA"[..], Prefix, 0, 0..1, (0, 1), "1="),
            (b"A", b"AA", Infix, 0, 0..1, (0, 1), "1="),
            (b"A", b"AA", Overlap([0; 4]), 4, 0..1, (0, 2), "1D1="),
            (b"XA", b"AY", Overlap([1, 0, 0, 1]), 0, 1..2, (0, 1), "1="),
            (b"XA", b"YA", Overlap([1, 0, 1, 0]), 2, 0..2, (0, 2), "1X1="),
            (b"A", b"T", Local(2), 0, 0..0, (0, 0), ""),
            (b"AXBB", b"AYBB", Local(2), 4, 2..4, (2, 4), "2="),
            (b"AC", b"CA", Local(2), 2, 0..1, (1, 2), "1="),
        ] {
            let paths = Input::chain(t).paths().unwrap();
            let hit = tiny(q, &paths, costs, mode).unwrap();
            replay(q, &paths, costs, mode, &hit);
            assert_eq!(hit.alignment.query, range);
            assert_eq!(hit.alignment.score, score);
            assert_eq!((hit.start, hit.end), cuts);
            assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), cigar);
        }
    }
}
