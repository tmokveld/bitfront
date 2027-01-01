//! Exhaust complete tiny scripts. Rank their decisions from the end, without
//! computing any partial optimum. Price each maximal run after enumeration.

use super::affine_oracle::Costs;
use super::oracle::{Model, Path, S, Span, fixed_price};
use crate::{Op, Run};
use std::cmp::Ordering;

#[derive(Debug)]
pub(crate) struct Script {
    pub price: u128,
    pub steps: Vec<Op>,
    pub examined: usize,
}

impl Script {
    pub fn runs(&self) -> Vec<Run> {
        self.steps.chunk_by(|a, b| a == b).map(|chunk| Run {
            op: chunk[0], len: chunk.len(),
        }).collect()
    }
}

// First compare terminal IDs. At each column compare the operation,
// continuation before opening, then the predecessor ID (source first).
// For a fixed walk equal suffixes always imply the same graph cursor,
// so IDs can be omitted while choosing a script for a single spelling.
type Candidate<'a> = (usize, &'a [usize], &'a [Op]);

pub(super) fn compare(a: Candidate<'_>, b: Candidate<'_>) -> Ordering {
    let end = |(start, ids, _): Candidate<'_>| ids.last().copied().unwrap_or(start);
    fn keys((start, ids, ops): Candidate<'_>) -> impl Iterator<Item = (u8, bool, usize)> + '_ {
        let mut nodes = ids.iter().rev().peekable();
        ops.iter().enumerate().rev().map(move |(i, &op)| {
            if op != Op::Insert { nodes.next(); }
            let kind = match op {
                Op::Match | Op::Mismatch => 0,
                Op::Delete => 1,
                Op::Insert => 2,
            };
            let opens = kind != 0 && (i == 0 || ops[i - 1] != op);
            (kind, opens, nodes.peek().map_or(start, |&&id| id))
        })
    }
    end(a).cmp(&end(b)).then_with(|| keys(a).cmp(keys(b)))
}

pub(super) fn enumerate(
    q: &[u8], t: &[u8], steps: &mut Vec<Op>, visit: &mut impl FnMut(&[Op]),
) {
    if q.is_empty() && t.is_empty() {
        visit(steps);
        return;
    }
    let mut take = |op, di, dj| {
        steps.push(op);
        enumerate(&q[di..], &t[dj..], steps, visit);
        steps.pop();
    };
    if !q.is_empty() { take(Op::Insert, 1, 0); }
    if !t.is_empty() { take(Op::Delete, 0, 1); }
    if !q.is_empty() && !t.is_empty() {
        take(if q[0] == t[0] { Op::Match } else { Op::Mismatch }, 1, 1);
    }
}

pub(crate) fn tiny(q: &[u8], t: &[u8], (mismatch, open, extend): Model) -> Script {
    priced(q, t, Costs { mismatch, gaps: &[(open, extend)] })
}

pub(super) fn priced(q: &[u8], t: &[u8], costs: Costs<'_>) -> Script {
    let best = scored(q, t, costs, 0);
    assert_eq!(fixed_price(q, t, costs), usize::try_from(best.price).ok());
    best
}

// For a fixed pair of slices, minimize penalties plus the reward
// forgone on each query byte that did not match. This is the slice's
// all-match reward minus its similarity. No resets or gap states.
pub(super) fn scored(q: &[u8], t: &[u8], costs: Costs<'_>, reward: usize) -> Script {
    let mut best = Script { price: u128::MAX, steps: Vec::new(), examined: 0 };
    let reward = reward as u128;
    enumerate(q, t, &mut Vec::new(), &mut |steps| {
        best.examined += 1;
        let price = steps.chunk_by(|a, b| a == b).map(|run| {
            let n = run.len() as u128;
            match run[0] {
                Op::Match => 0,
                Op::Mismatch => n * (costs.mismatch as u128 + reward),
                Op::Insert | Op::Delete => costs.gaps.iter()
                    .map(|&(o, e)| o as u128 + n * e as u128).min().unwrap()
                    + if run[0] == Op::Insert { n * reward } else { 0 },
            }
        }).sum();
        if price < best.price || (price == best.price && compare((S, &[], steps), (S, &[], &best.steps)).is_lt()) {
            best.price = price;
            best.steps.clear();
            best.steps.extend_from_slice(steps);
        }
    });
    best
}

pub(crate) fn winner<'a>(
    paths: &'a [Path], scripts: impl ExactSizeIterator<Item = &'a Script>,
) -> (&'a Path, &'a Script) {
    assert_eq!(paths.len(), scripts.len());
    paths.iter().zip(scripts).min_by(|(a, x), (b, y)| {
        x.price.cmp(&y.price).then_with(|| compare((S, &a.ids, &x.steps), (S, &b.ids, &y.steps)))
    }).unwrap()
}

pub(super) fn placed<'a, 'b>(
    offers: impl Iterator<Item = (Span<'a>, &'b Script)>,
) -> (Span<'a>, &'b Script) {
    offers.min_by(|(a, x), (b, y)| {
        x.price.cmp(&y.price).then_with(|| compare((a.start, a.ids, &x.steps), (b.start, b.ids, &y.steps)))
    }).unwrap()
}
