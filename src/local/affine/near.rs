//! Simple paid paths whose rewards can be certified from their flanks.

use super::{AffineAlignment, AffineError, Op, Scoring};
use crate::{alignment::push_run, wavefront::matching_words};
use std::ops::Range;

pub(super) struct Path {
    score: u128,
    query: Range<usize>,
    target: Range<usize>,
    split: usize,
}

impl Path {
    fn literal(reward: usize, len: usize, i: usize, j: usize) -> Self {
        Self { score: reward as u128 * len as u128, query: i..i + len, target: j..j + len, split: 0 }
    }

    pub(super) fn finish<const TRACE: bool>(
        self, q: &[u8], t: &[u8], minimum: usize, unit: usize,
    ) -> Result<Option<AffineAlignment>, AffineError> {
        let Self { query, target, split, score } = self;
        if score < minimum as u128 { return Ok(None); }
        let score = (score * unit as u128).try_into().map_err(|_| AffineError::ScoreOverflow)?;
        let mut runs = Vec::new();
        if TRACE {
            if query.len() != target.len() {
                let op = if query.len() > target.len() { Op::Insert } else { Op::Delete };
                push_run(&mut runs, Op::Match, split)?;
                push_run(&mut runs, op, query.len().abs_diff(target.len()))?;
                push_run(&mut runs, Op::Match, query.len().min(target.len()) - split)?;
            } else {
                let (q, t) = (&q[query.clone()], &t[target.clone()]);
                let mut i = 0;
                while i < q.len() {
                    let n = matching_words::<false>(&q[i..], &t[i..]);
                    push_run(&mut runs, Op::Match, n)?;
                    i += n;
                    if i == q.len() { break; }
                    push_run(&mut runs, Op::Mismatch, 1)?;
                    i += 1;
                }
            }
        }
        Ok(Some(AffineAlignment { score, query, target, runs }))
    }
}

struct Budget {
    drift: usize,
    breaks: usize,
}

impl Budget {
    fn new(costs: Scoring, loss: u128) -> Option<Self> {
        // A strictly better script loses at most loss - 1. Each missed
        // short match costs a reward. An insertion can interrupt at most
        // one disjoint seed and costs at least the one-byte gap price.
        debug_assert!(loss > 0);
        let unit = costs.reward as u128;
        let breaks = (loss - 1) / unit.min(costs.gap(1));
        if breaks > 24 { return None; }
        Some(Self { drift: ((loss - 1) / unit) as usize, breaks: breaks as usize })
    }

    fn anchor(&self, short: &[u8], long: &[u8], span: Range<usize>, offset: usize) -> bool {
        const LEN: usize = 4;
        if span.len() < LEN * (self.breaks + 1) { return false; }
        let delta = long.len() - short.len();
        let mut forced = 0;
        // The x-th match is in short[x..=x+drift] and at most
        // x+delta+drift in long. This bounds every competing occurrence
        // of an intact seed. A failed uniqueness test proves nothing.
        for i in (span.start..=span.end - LEN).step_by(LEN).take(2 * (self.breaks + 1)) {
            let lo = i.saturating_sub(self.drift);
            let hi = (i + delta + self.drift).min(long.len() - LEN);
            let seed = &short[i..i + LEN];
            if !(lo..=hi).any(|j| j != i + offset && seed == &long[j..j + LEN]) {
                forced += 1;
                if forced > self.breaks { return true; }
            }
        }
        false
    }
}

pub(super) fn simple(q: &[u8], t: &[u8], costs: Scoring) -> Option<Path> {
    let (short, long) = if q.len() <= t.len() { (q, t) } else { (t, q) };
    let m = short.len();
    let delta = long.len() - m;
    if delta > 64 || m < 2 { return None; }
    let r = costs.reward;
    let x = costs.mismatch;
    let first = matching_words::<false>(short, long);
    if first == m { return Some(Path::literal(r, m, 0, 0)); }
    if delta > 0 {
        if m < 18 { return None; }
        if first == 0 {
            return (short == &long[delta..]).then(|| Path::literal(r, m, q.len() - m, t.len() - m));
        }
        if short[first..] != long[first + delta..] { return None; }
        let loss = costs.gap(delta);
        let budget = Budget::new(costs, loss)?;
        if !budget.anchor(short, long, 0..first, 0) || !budget.anchor(short, long, first..m, delta) {
            return None;
        }
        // Reaching both anchors requires at least delta inserted bytes.
        let score = m as u128 * r as u128 - loss;
        return Some(Path { score, query: 0..q.len(), target: 0..t.len(), split: first });
    }

    // The unequal strings cannot earn m rewards. A literal shift or
    // clipped edge already attains the next highest possible reward.
    if first == m - 1 { return Some(Path::literal(r, m - 1, 0, 0)); }
    if q[1..] == t[..m - 1] { return Some(Path::literal(r, m - 1, 1, 0)); }
    if q[..m - 1] == t[1..] { return Some(Path::literal(r, m - 1, 0, 1)); }
    if q[first + 1..] == t[first + 1..] {
        if first == 0 { return Some(Path::literal(r, m - 1, 1, 1)); }
        // Fewer than m - 1 matches already lose at least x more.
        // At m - 1, every nonliteral path pays at least x.
        if x <= r && x as u128 <= costs.gap(1) {
            let score = (m - 1) as u128 * r as u128 - x as u128;
            return Some(Path { score, query: 0..m, target: 0..m, split: 0 });
        }
    }

    if m < 128 || x as u128 > 2 * costs.gap(1) { return None; }
    let start = usize::from(first == 0);
    let end = m - usize::from(q.last() != t.last());
    let mut loss = (start + m - end) as u128 * r as u128;
    // Clip differing end bytes. Every interior mismatch needs forced
    // zero-diagonal anchors on both sides, shared with its neighbors.
    let mut positions = [0; 12];
    let mut count = 0;
    let mut i = start;
    loop {
        i += matching_words::<false>(&q[i..end], &t[i..end]);
        if i == end { break; }
        if count == positions.len() || i == start || i + 1 == end { return None; }
        positions[count] = i;
        count += 1;
        i += 1;
        loss += r as u128 + x as u128;
    }
    let budget = Budget::new(costs, loss)?;
    let mut from = start;
    for &to in positions[..count].iter().chain([&end]) {
        if !budget.anchor(q, t, from..to, 0) { return None; }
        from = to + 1;
    }
    // Each distinct internal interval between forced matches loses one
    // reward and pays either a substitution or two opposite gaps. Every
    // differing exterior requires at least one lost reward.
    let score = m as u128 * r as u128 - loss;
    Some(Path { score, query: start..end, target: start..end, split: 0 })
}

#[test]
fn unique_seeds_certify_a_gap_but_repeats_do_not() {
    use crate::affine::Gap;
    let costs = Scoring {
        reward: 3, mismatch: 5, gaps: [Gap { open: 4, extend: 3 }, Gap { open: 18, extend: 1 }],
    };
    let q: Vec<_> = (0..144).collect();
    let mut t = q.clone();
    t.splice(72..72, [255; 7]);
    assert_eq!(simple(&q, &t, costs).unwrap().score, 407);
    t.fill(0);
    t[72..79].fill(255);
    assert!(simple(&[0; 144], &t, costs).is_none());
}
