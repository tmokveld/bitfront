//! Decide between complete supported walks. All distances here are
//! observations or differences between proposals. A threshold computed
//! from output lengths cannot bound the unknown template error.

use super::{
    Consensus, Estimate, Graph, Origin, Reads, Result, buffer, distance, filled, join, project,
};
use std::cmp::Reverse;

mod flanks;

struct Votes {
    wins: usize,
    losses: usize,
    gain: i64,
    largest: i64,
}

fn compare(a: &[u8], b: &[u8], reads: &Reads) -> Result<Votes> {
    let mut votes = Votes { wins: 0, losses: 0, gain: 0, largest: i64::MIN };
    for r in reads {
        let change = distance(b, r)? as i64 - distance(a, r)? as i64;
        votes.wins += usize::from(change > 0);
        votes.losses += usize::from(change < 0);
        votes.gain += change;
        votes.largest = votes.largest.max(change);
    }
    Ok(votes)
}

impl Votes {
    fn against(&self, n: usize) -> bool {
        5 * self.losses >= 4 * n && self.gain < 0
    }
}

pub(super) fn finish(
    g: &Graph,
    reads: &Reads,
    incoming: Consensus,
    base: Consensus,
    seed: Estimate,
) -> Result<Consensus> {
    let n = reads.len();
    let c = &base.sequence;
    let errors = super::total(c, reads)?;
    let depth_bytes = n * c.len();
    let (offer, price) = project::resolve(g, &seed.word, &seed.answer, 12 * errors <= depth_bytes)?;
    let w = &offer.sequence;
    let a = distance(w, &incoming.sequence)?;
    let b = distance(w, c)?;
    let gap = distance(c, &incoming.sequence)?;
    let votes = compare(w, c, reads)?;
    if (5..=8).contains(&b)
        && gap > 8
        && 4 * votes.losses >= 3 * n
        && votes.gain < 0
        && price <= 1
        && let Some(answer) = flanks::adjust(g, reads, &seed.word, w, c)?
    {
        return Ok(answer);
    }

    if b > 4 && n <= 8 && price > 0 && votes.losses == n {
        let mut histogram = [0usize; 256];
        for &byte in &seed.word {
            histogram[byte as usize] += 1;
        }
        if histogram.iter().any(|&count| 3 * count >= 2 * seed.word.len()) {
            return Ok(base);
        }
    }
    // Sparse evidence: keep a restrained estimate if the raw draft
    // would reverse that choice and move far from both anchors.
    let prior = &seed.answer.sequence;
    if seed.stop && a > 4 && b > 4 && (n < 8 || n <= 9 && votes.gain < 0) && distance(w, prior)? > 4 {
        return Ok(seed.answer);
    }
    let small = (c.len().min(incoming.sequence.len()).saturating_sub(1) / 50).min(4);
    let common = compare(w, &incoming.sequence, reads)?;
    if gap <= 4
        && price > 4
        && !seed.word.is_empty()
        && common.gain <= 0
        && votes.gain < 0
        && !matches!(seed.origin, Origin::Contained | Origin::Balanced)
        && reads.iter().any(|r| r.len() != reads[0].len())
        && distance(c, prior)? > 4
        && compare(prior, c, reads)?.against(n)
    {
        return Ok(base);
    }
    if a == 0 && b > small && gap <= 4 && votes.against(n) {
        return Ok(base);
    }
    if 8 * errors <= depth_bytes {
        if small < 4 && gap <= small && a > small && b <= 4 && votes.gain < 0 && common.gain <= 0 {
            return Ok(base);
        }
        if small == 1 && a == 2 && gap == 2 && b == 0 {
            if let Some(middle) = compromise(g, reads, &incoming, &base)? {
                return Ok(middle);
            }
            if common.wins <= common.losses && common.gain <= 0 && common.gain <= common.largest {
                return Ok(incoming);
            }
        }
    }
    Ok(offer)
}

// Here the two incumbent strings are two edits apart and the offer
// spells the second. A word at most one edit from each must be exactly
// one edit from each. Neither incumbent qualifies. Try both splices
// at up to 16 rejoins and at most eight short projected alternatives.
fn compromise(g: &Graph, reads: &Reads, a: &Consensus, b: &Consensus) -> Result<Option<Consensus>> {
    let mut index = filled(g.dag().nodes().len() + 1, 0)?;
    for (j, &id) in b.walk.iter().enumerate() {
        index[id] = j + 1;
    }
    let mut pool = buffer(40)?;
    let (mut i, mut j) = (0, 0);
    for (k, &id) in a.walk.iter().enumerate() {
        let (x, y) = (k + 1, index[id]);
        if y == 0 {
            continue;
        }
        if a.sequence[i..x] != b.sequence[j..y] {
            let p = join(&[&a.walk[..x], &b.walk[y..]])?;
            let q = join(&[&b.walk[..y], &a.walk[x..]])?;
            pool.push(g.consensus_from_walk(&p)?);
            pool.push(g.consensus_from_walk(&q)?);
            if pool.len() == 32 {
                break;
            }
        }
        (i, j) = (x, y);
    }
    if a.sequence.len().max(b.sequence.len()) <= 512 {
        for (x, y) in [(&a.sequence, &b.sequence), (&b.sequence, &a.sequence)] {
            let start = x.iter().zip(y).take_while(|(u, v)| u == v).count();
            let end =
                x[start..].iter().rev().zip(y[start..].iter().rev()).take_while(|(u, v)| u == v).count();
            let (p, q) = (x.len() - start - end, y.len() - start - end);
            if p.max(q) > 12 {
                continue;
            }
            for k in 1..p.max(q).min(5) {
                let word = join(&[&x[..start + k.min(p)], &y[start + k.min(q)..]])?;
                if word != *x && word != *y {
                    pool.push(project::nearest(g, &word)?);
                }
            }
        }
    }
    let mut best = None;
    let mut costs = buffer(reads.len())?;
    for (k, trial) in pool.iter().enumerate() {
        let w = &trial.sequence;
        if pool[..k].iter().any(|z| z.sequence == *w)
            || distance(w, &a.sequence)? != 1
            || distance(w, &b.sequence)? != 1
        {
            continue;
        }
        costs.clear();
        for r in reads {
            costs.push(distance(w, r)?);
        }
        costs.sort_unstable();
        let sum: usize = costs[..costs.len() - costs.len() / 5].iter().sum();
        let key = (sum, Reverse(trial.total_support), k);
        if best.is_none_or(|v| key < v) {
            best = Some(key);
        }
    }
    Ok(best.map(|(_, _, k)| pool.swap_remove(k)))
}
