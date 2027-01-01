//! Compare competing ends under clipping, unshared trailing bytes
//! and a mixture of the two. Reverse the observations for a left end.

use super::emission::Rates;
use super::{
    Consensus, Estimate, Graph, Reads, Result, alignment, alphabet, buffer, copy, distance, duplicate,
    filled, project,
};
use crate::Op;
use std::cmp::Reverse;
const EMPTY: f64 = f64::NEG_INFINITY;

pub(super) fn ambiguous(old: &[u8], proposed: &[u8], reads: &Reads) -> Result<Option<bool>> {
    if old.len().min(proposed.len()) < 36 || old == proposed {
        return Ok(None);
    }
    for left in [true, false] {
        let (a, b) = if left {
            (&old[..10], &proposed[..10])
        } else {
            (&old[old.len() - 10..], &proposed[proposed.len() - 10..])
        };
        if distance(a, b)? < 2 {
            continue;
        }
        let mut shifts = buffer(reads.len())?;
        for read in reads {
            let (mut pos, mut shift) = (0, 0isize);
            for run in alignment(read, old)?.runs {
                let next = if run.op == Op::Insert { pos } else { pos + run.len };
                if (left && pos < 8) || (!left && next + 8 > old.len()) {
                    shift += match run.op {
                        Op::Insert => run.len as isize,
                        Op::Delete => -(run.len as isize),
                        _ => 0,
                    };
                }
                pos = next;
            }
            shifts.push(shift);
        }
        let n = reads.len();
        if 2 * shifts.iter().filter(|&&x| x != 0).count() >= n
            && shifts.iter().any(|x| x.unsigned_abs() >= 3)
            && shifts.iter().map(|x| x.unsigned_abs()).sum::<usize>() * 3 >= 4 * n
        {
            shifts.sort_unstable();
            shifts.dedup();
            if shifts.len() >= 3 {
                return Ok(Some(left));
            }
        }
    }
    Ok(None)
}

const WIDTH: usize = 12;
const TRIM: usize = 8;
type Alternatives = [Option<(i64, bool)>; TRIM + 1];
type Corner = [[f64; WIDTH + 1]; TRIM + WIDTH + 1];

fn add(a: f64, b: f64) -> f64 {
    if a == EMPTY {
        return b;
    }
    if b == EMPTY {
        return a;
    }
    a.max(b) + (-(a - b).abs()).exp().ln_1p()
}

// Log likelihood of the prefixes with i draft bytes and j read bytes
// omitted. Store only two forward rows and the relevant corner.
fn corner(w: &[u8], r: &[u8], p: Rates, k: usize) -> Result<Option<Corner>> {
    let ch = p.kernel(k);
    let n = r.len();
    let mut last = filled(n + 1, 0f64)?;
    let mut next = filled(n + 1, 0f64)?;
    last[0] = 1.;
    let mut table = [[EMPTY; WIDTH + 1]; TRIM + WIDTH + 1];
    let mut scale = 0.;
    for i in 0..=w.len() {
        if let Some(row) = table.get_mut(w.len() - i) {
            for j in 0..=n.min(WIDTH) {
                row[j] = last[n - j].ln() + scale;
            }
        }
        if i == w.len() {
            break;
        }
        for j in 0..=n {
            next[j] = last[j] * ch.drop;
            if j > 0 {
                next[j] += last[j - 1] * ch.single(w[i], r[j - 1]);
            }
            if j > 1 {
                next[j] += last[j - 2] * ch.pair(w[i], r[j - 2], r[j - 1]);
            }
        }
        let z = next.iter().copied().fold(0., f64::max);
        if z < 1e-240 || !z.is_finite() {
            return Ok(None);
        }
        scale += z.ln();
        for x in &mut next {
            *x /= z;
        }
        std::mem::swap(&mut last, &mut next);
    }
    Ok(Some(table))
}

type Level = [[f64; WIDTH + 1]; 3];

fn scores(w: &[u8], reads: &Reads, rates: &[Rates], k: usize) -> Result<Option<Alternatives>> {
    let lnk = (k as f64).ln();
    let mut levels: [Level; TRIM + 1] = [[[0.; WIDTH + 1]; 3]; TRIM + 1];
    for (r, &p) in reads.iter().zip(rates) {
        let table = require!(corner(w, r, p, k)?);
        for (i, level) in levels.iter_mut().enumerate() {
            let (mut a, mut d) = (EMPTY, EMPTY);
            for j in 0..=WIDTH {
                let cost = ((j + 1) as f64).ln();
                d = add(d, table[i + j][0]);
                a = add(a, table[i][j] - lnk * j as f64);
                level[0][j] += d - cost;
                level[1][j] += a - cost;
                level[2][j] += add(a, d) - cost - std::f64::consts::LN_2;
            }
        }
    }
    Ok(Some(std::array::from_fn(|i| {
        let mut best = None;
        for line in &levels[i] {
            for (j, &x) in line.iter().enumerate() {
                if !x.is_finite() {
                    continue;
                }
                let adjusted = x - lnk * (w.len() - i) as f64 - ((j + 1) as f64).ln();
                let score = (adjusted * 1024.).round() as i64;
                if best.is_none_or(|(s, _)| score > s) {
                    best = Some((score, j != 0));
                }
            }
        }
        best
    })))
}

fn propose(old: &[u8], cap: &[u8], reads: &Reads, left: bool) -> Result<Option<Vec<u8>>> {
    if old.len() > 576 || reads.iter().any(|r| r.len() > 640 || r.is_empty()) {
        return Ok(None);
    }
    let k = alphabet(reads)?.len();
    if k < 2 || distance(old, cap)? > 16 {
        return Ok(None);
    }
    let orient = |word: &[u8]| {
        let mut x = copy(word)?;
        if left {
            x.reverse();
        }
        Ok::<_, super::ConsensusError>(x)
    };
    let (a, b) = (orient(old)?, orient(cap)?);
    let mut seen = buffer(reads.len())?;
    let mut rates = buffer(reads.len())?;
    for r in reads {
        let x = orient(r)?;
        let err = distance(&a, &x)?.min(distance(&b, &x)?).max(1) as f64 / b.len() as f64;
        rates.push(Rates::balanced(err.clamp(0.01, 0.22)));
        seen.push(x);
    }
    let sa = require!(scores(&a, &seen, &rates, k)?);
    let sb = require!(scores(&b, &seen, &rates, k)?);
    let mut offers = buffer(2 * (TRIM + 1))?;
    for (word, values) in [(&a, sa), (&b, sb)] {
        for (i, pair) in values.into_iter().enumerate() {
            let Some((score, changed)) = pair else { continue };
            let prefix = &word[..word.len() - i];
            let rank = (score, Reverse(distance(prefix, &b)?), Reverse(prefix.len()), Reverse(prefix));
            if let Some(x) = offers.iter_mut().find(|(_, s, _)| *s == prefix) {
                *x = (rank, prefix, changed);
            } else {
                offers.push((rank, prefix, changed));
            }
        }
    }
    let baseline = require!(offers.iter().find(|(_, w, _)| *w == b)).0.0;
    let (key, word, changed) = require!(offers.into_iter().max_by_key(|x| x.0));
    if key.0 - baseline <= 2048 || !changed {
        return Ok(None);
    }
    Ok(Some(orient(word)?))
}

pub(super) fn choose(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    reads: &Reads,
    left: bool,
) -> Result<Estimate> {
    let Some(word) = propose(&old.sequence, &cap.sequence, reads, left)? else {
        return Estimate::held(cap);
    };
    let answer = if word == old.sequence { duplicate(old)? } else { project::nearest(g, &word)? };
    if distance(&answer.sequence, &word)? > 1
        || distance(&answer.sequence, &cap.sequence)? > (cap.walk.len() / 56).clamp(1, 2)
    {
        return Estimate::held(cap);
    }
    Ok(Estimate::new(word, answer))
}
