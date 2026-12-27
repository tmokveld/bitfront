//! Exhaust complete tiny scripts. Rank their decisions from the end, without
//! computing any partial optimum. Price openings while generating forwards.

use super::oracle::{Model, Path, S, Span, whole_gaps};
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

fn compare(a: Candidate<'_>, b: Candidate<'_>) -> Ordering {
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

fn enumerate(
    q: &[u8], t: &[u8], model: Model, price: u128, steps: &mut Vec<Op>, best: &mut Script,
) {
    if q.is_empty() && t.is_empty() {
        best.examined += 1;
        if price < best.price || (price == best.price && compare((S, &[], steps), (S, &[], &best.steps)).is_lt()) {
            best.price = price;
            best.steps.clone_from(steps);
        }
        return;
    }
    let (x, o, e) = model;
    let mut take = |op, cost: usize, di, dj| {
        let opens = matches!(op, Op::Insert | Op::Delete) && steps.last() != Some(&op);
        let next = price + cost as u128 + u128::from(opens) * o as u128;
        steps.push(op);
        enumerate(&q[di..], &t[dj..], model, next, steps, best);
        steps.pop();
    };
    if !q.is_empty() { take(Op::Insert, e, 1, 0); }
    if !t.is_empty() { take(Op::Delete, e, 0, 1); }
    if !q.is_empty() && !t.is_empty() {
        if q[0] == t[0] { take(Op::Match, 0, 1, 1); }
        else { take(Op::Mismatch, x, 1, 1); }
    }
}

pub(crate) fn tiny(q: &[u8], t: &[u8], model: Model) -> Script {
    let mut best = Script { price: u128::MAX, steps: Vec::new(), examined: 0 };
    enumerate(q, t, model, 0, &mut Vec::new(), &mut best);
    assert_eq!(whole_gaps(q, t, model), usize::try_from(best.price).ok());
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
