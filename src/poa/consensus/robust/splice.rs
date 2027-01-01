//! Keep a few local improvements when a full change looks uncertain.
//! Shared nodes occur in the same order on both walks. An interval
//! between them can follow either witness, including at either end.

use super::{
    Consensus, Estimate, Graph, Origin, Reads, Result, buffer, distance, filled, join, push, total,
};
use std::cmp::Reverse;
use std::ops::Range;

struct Part {
    a: Range<usize>,
    b: Range<usize>,
    cost: usize,
}

fn parts(g: &Graph, a: &Consensus, b: &Consensus) -> Result<Vec<Part>> {
    let mut index = filled(g.dag().nodes().len() + 1, usize::MAX)?;
    for (j, &id) in b.walk.iter().enumerate() {
        index[id] = j;
    }
    let mut changes = Vec::new();
    let (mut x, mut y) = (0, 0);
    for (i, j) in a
        .walk
        .iter()
        .enumerate()
        .map(|(i, &id)| (i, index[id]))
        .filter(|&(_, j)| j != usize::MAX)
        .chain([(a.walk.len(), b.walk.len())])
    {
        let cost = distance(&a.sequence[x..i], &b.sequence[y..j])?;
        if cost > 0 {
            push(&mut changes, Part { a: x..i, b: y..j, cost })?;
        }
        (x, y) = (i + 1, j + 1);
    }
    Ok(changes)
}

const MAX: usize = 4;

#[derive(Clone, Copy, Default)]
struct Selection {
    score: i64,
    ids: [usize; MAX],
    len: usize,
}

// The descending scan keeps every interval available at most once.
// Positive costs bound the list length. Two lists at equal spend
// cannot be strict prefixes, so extending both preserves their order.
fn optimize(prices: &[(usize, i64)], budget: usize) -> Selection {
    let mut states = [None; MAX + 1];
    states[0] = Some(Selection::default());
    for (i, &(cost, gain)) in prices.iter().enumerate() {
        if gain <= 0 {
            continue;
        }
        for k in (cost..=budget).rev() {
            let Some(mut next) = states[k - cost] else { continue };
            next.ids[next.len] = i;
            next.len += 1;
            next.score += gain;
            if states[k]
                .is_none_or(|prior| (next.score, Reverse(next.ids)) > (prior.score, Reverse(prior.ids)))
            {
                states[k] = Some(next);
            }
        }
    }
    states
        .into_iter()
        .enumerate()
        .filter_map(|(i, s)| s.map(|v| (i, v)))
        .max_by_key(|(spent, v)| (v.score, Reverse(*spent)))
        .unwrap()
        .1
}

fn weakest(c: &Consensus, r: &Range<usize>) -> i64 {
    // Include the transition into the right join or sink.
    *c.edge_support[r.start..=r.end].iter().min().unwrap() as i64
}

pub(super) fn rescue(
    g: &Graph,
    cap: &Consensus,
    offer: &Consensus,
    old: &Consensus,
    reads: &Reads,
    budget: usize,
) -> Result<Option<Consensus>> {
    if cap.walk.len().max(offer.walk.len()) > 2048 {
        return Ok(None);
    }
    let changes = parts(g, cap, offer)?;
    if changes.is_empty() || changes.len() > 96 {
        return Ok(None);
    }
    let a = &cap.sequence;
    let prior = distance(a, &old.sequence)? as i64;
    let baseline = total(a, reads)? as i64;
    let mut prices = buffer(changes.len())?;
    for part in &changes {
        let gain = if part.cost > budget {
            0
        } else {
            let word = join(&[&a[..part.a.start], &offer.sequence[part.b.clone()], &a[part.a.end..]])?;
            let agreement = prior - distance(&word, &old.sequence)? as i64;
            let difference = baseline - total(&word, reads)? as i64;
            let support = weakest(offer, &part.b) - weakest(cap, &part.a);
            reads.len() as i64 * (part.cost as i64 + agreement) + 2 * difference + support
        };
        prices.push((part.cost, gain));
    }
    let selection = optimize(&prices, budget);
    if selection.len == 0 {
        return Ok(None);
    }
    let mut ids = buffer(cap.walk.len() + budget)?;
    let mut at = 0;
    for &i in &selection.ids[..selection.len] {
        let part = &changes[i];
        ids.extend_from_slice(&cap.walk[at..part.a.start]);
        ids.extend_from_slice(&offer.walk[part.b.clone()]);
        at = part.a.end;
    }
    ids.extend_from_slice(&cap.walk[at..]);
    let answer = g.consensus_from_walk(&ids)?;
    Ok((answer.sequence != *a).then_some(answer))
}

pub(super) fn restrain(
    g: &Graph,
    mut v: Estimate,
    old: &Consensus,
    cap: &Consensus,
    reads: &Reads,
    budget: usize,
) -> Result<Estimate> {
    v.answer = match rescue(g, cap, &v.answer, old, reads, budget)? {
        Some(answer) => answer,
        None => super::duplicate(cap)?,
    };
    v.origin = Origin::Ordinary;
    v.stop = true;
    Ok(v)
}

pub(super) fn cut(
    g: &Graph,
    v: Estimate,
    old: &Consensus,
    cap: &Consensus,
    reads: &Reads,
) -> Result<Estimate> {
    let budget = (cap.walk.len() / 60).clamp(1, MAX);
    if distance(&v.answer.sequence, &cap.sequence)? <= budget {
        return Ok(v);
    }
    restrain(g, v, old, cap, reads, budget)
}

#[test]
fn short_lists_match_all_subsets() {
    let items = [(1, -1), (1, 0), (1, 1), (1, 2), (2, 2), (3, 4), (5, 9)];
    for mut code in 0..items.len().pow(4) {
        let prices: [_; 4] = std::array::from_fn(|_| {
            let elem = items[code % items.len()];
            code /= items.len();
            elem
        });
        for budget in 1..=MAX {
            let mut options = Vec::new();
            for mask in 0..16 {
                let ids: Vec<_> = (0..4).filter(|i| mask & (1 << i) != 0).collect();
                let cost = ids.iter().map(|&i| prices[i].0).sum::<usize>();
                let sum = ids.iter().map(|&i| prices[i].1).sum::<i64>();
                if cost <= budget {
                    options.push((sum, Reverse(cost), Reverse(ids)));
                }
            }
            let (score, _, Reverse(ids)) = options.into_iter().max().unwrap();
            let got = optimize(&prices, budget);
            assert_eq!(score, got.score);
            assert_eq!(ids, got.ids[..got.len]);
        }
    }
}
