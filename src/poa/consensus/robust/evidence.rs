//! Characterize disagreement with a draft, including recurrent
//! differences shared by two groups of observations.

use super::{Reads, Result, alignment, buffer, collect, distance, pileup, push};
use crate::Op;
use std::cmp::Reverse;

#[derive(Default, Copy, Clone)]
pub(super) struct Stats {
    pub edits: usize,
    pub longest: usize,
    pub cost: usize,
    pub variance: f64,
    pub far: usize,
    long_mass: usize,
}

impl Stats {
    pub fn scan(w: &[u8], reads: &Reads) -> Result<Self> {
        let n = reads.len();
        let mean = reads.iter().map(Vec::len).sum::<usize>() as f64 / n as f64;
        let mut out = Self::default();
        let mut variance = 0.;
        for r in reads {
            variance += (r.len() as f64 - mean).powi(2);
            let (mut longest, mut long, mut shared, mut edits) = (0, 0, 0, 0);
            for run in alignment(r, w)?.runs {
                let z = run.len;
                if run.op == Op::Match {
                    shared += z.saturating_sub(8);
                } else {
                    edits += z;
                    if run.op != Op::Mismatch {
                        longest = longest.max(z);
                        if z >= 6 {
                            long += z;
                        }
                    }
                }
            }
            // Lost length-nine windows on the two strings. A single
            // long interruption destroys fewer than scattered edits.
            out.cost += w.len().saturating_sub(8) + r.len().saturating_sub(8) - 2 * shared;
            out.edits += edits;
            out.longest = out.longest.max(longest);
            out.long_mass += long;
            out.far += usize::from(long * 3 >= edits && longest >= 8);
        }
        out.variance = variance / (n - 1).max(1) as f64 * n as f64 / out.edits.max(n) as f64;
        Ok(out)
    }

    pub fn concentrated(self, n: usize) -> bool {
        self.long_mass * 3 >= self.edits && self.longest >= 7
            || self.far * 3 >= n
            || self.variance >= 4. && self.longest >= 6
    }

    pub fn clustered(self, n: usize) -> bool {
        self.edits >= 3 * n
            && (self.cost <= 6 * self.edits
                || self.cost <= 9 * self.edits && self.variance < 0.20
                || self.concentrated(n) && (3 * self.far >= n || self.longest >= 12))
    }
}

// Count identical observations once per alignment, preserving all
// memberships. The expensive models run only at depth ≤ 128.
fn classes(reads: &Reads) -> Result<Vec<(&[u8], u128)>> {
    let mut sorted = collect(reads.iter().enumerate().map(|(i, r)| (r.as_slice(), 1u128 << i)))?;
    sorted.sort_unstable();
    let mut result = buffer(sorted.len())?;
    for group in sorted.chunk_by(|a, b| a.0 == b.0) {
        result.push((group[0].0, group.iter().fold(0, |set, x| set | x.1)));
    }
    Ok(result)
}

// Group edits at a position by kind, first byte and length. Compare
// the smaller partitions up to complementation.
fn sites(seq: &[u8], groups: &[(&[u8], u128)], n: usize) -> Result<Vec<(usize, u128)>> {
    let all = u128::MAX >> (128 - n);
    let mut events = Vec::new();
    for &(r, mask) in groups {
        let (mut i, mut j) = (0, 0);
        for run in alignment(r, seq)?.runs {
            let len = run.len;
            match run.op {
                Op::Match => {}
                Op::Mismatch => {
                    for k in 0..len {
                        push(&mut events, ((j + k, 0, r[i + k], 1), mask))?;
                    }
                }
                Op::Insert => push(&mut events, ((j, 1, r[i], len), mask))?,
                Op::Delete => push(&mut events, ((j, 2, seq[j], len), mask))?,
            }
            if run.op != Op::Delete {
                i += len;
            }
            if run.op != Op::Insert {
                j += len;
            }
        }
    }
    events.sort_unstable();
    let mut supported = Vec::new();
    for group in events.chunk_by(|a, b| a.0 == b.0) {
        let set = group.iter().fold(0u128, |s, e| s | e.1);
        let other = all ^ set;
        let (count, bits) = (set.count_ones(), set).min((other.count_ones(), other));
        if count >= 3 && count as usize * 10 >= n {
            let ((pos, ..), _) = group[0];
            push(&mut supported, (pos, bits))?;
        }
    }
    Ok(supported)
}

// Seek nearly the same partition at multiple separated sites.
// Rank before applying the three-site reliability screen.
fn strongest(sites: &[(usize, u128)], n: usize) -> Option<u128> {
    if sites.len() > 4096 {
        return None;
    }
    let mut best = None;
    for &(pos, candidate) in sites {
        let mut next = 0;
        let (mut sum, mut votes) = (0, 0);
        for &(j, set) in sites {
            if j < next {
                continue;
            }
            let d = (candidate ^ set).count_ones();
            let delta = d.min(n as u32 - d);
            if delta * 3 <= candidate.count_ones().min(set.count_ones()) {
                votes += 1;
                sum += candidate.count_ones() - delta;
                next = j + 12;
            }
        }
        let key = (sum, votes, Reverse(pos), Reverse(candidate));
        if votes >= 2 && best.is_none_or(|b| key > b) {
            best = Some(key);
        }
    }
    let (_, votes, _, Reverse(group)) = best?;
    (votes >= 3).then_some(group)
}

fn center(set: &[&[u8]], half: usize) -> Result<Vec<u8>> {
    let subset = collect(set.iter().copied().skip(half).step_by(2))?;
    let first = pileup::step(subset[subset.len() / 2], &subset)?;
    pileup::step(&first, &subset)
}

// Return the number of distinct observations only on a credible split.
// Test how often each interleaved half predicts the other. Membership
// itself was inferred using both halves.
pub(super) fn split(seq: &[u8], reads: &Reads) -> Result<Option<usize>> {
    let n = reads.len();
    if n < 4 {
        return Ok(None);
    }
    let groups = classes(reads)?;
    if groups.len() == 2 {
        return Ok(groups.iter().all(|x| x.1.count_ones() >= 2).then_some(2));
    }
    if groups.len() < 2 || n < 6 {
        return Ok(None);
    }
    let group = require!(strongest(&sites(seq, &groups, n)?, n));
    let mut sets = [buffer(n)?, buffer(n)?];
    for (i, read) in reads.iter().enumerate() {
        sets[((group >> i) & 1) as usize].push(read.as_slice());
    }
    for list in &mut sets {
        if list.len() < 3 {
            return Ok(None);
        }
        list.sort_unstable();
    }
    let mut correct = [0usize; 2];
    for half in 0..2 {
        let words = [center(&sets[0], half)?, center(&sets[1], half)?];
        let gap = distance(&words[0], &words[1])?;
        if gap < 2 {
            return Ok(None);
        }
        for k in 0..2 {
            for r in sets[k].iter().skip(1 - half).step_by(2) {
                let own = distance(r, &words[k])?;
                let other = distance(r, &words[1 - k])?;
                correct[k] += usize::from(3 * own + gap <= 3 * other);
            }
        }
    }
    Ok((0..2).all(|i| 3 * correct[i] >= 2 * sets[i].len()).then_some(groups.len()))
}
