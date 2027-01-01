//! Check for a one-period length error using unique tokens on both
//! sides of a repeat. Compare the inferred change inside the interval
//! to the length drift outside it, discarding joint outliers.

use super::{Consensus, Graph, Reads, Result, buffer, distance, join, project};
use std::cmp::Reverse;

fn longest(word: &[u8]) -> Option<(usize, usize, usize)> {
    let mut runs = None;
    for p in 1..=12 {
        let mut start = 0;
        for i in p..word.len() {
            if word[i] != word[i - p] {
                start = i + 1 - p;
                continue;
            }
            let len = i + 1 - start;
            if len >= 24 && len >= 8 * p && 3 * len >= word.len() {
                let key = (len, Reverse(p), Reverse(start));
                if runs.is_none_or(|k| key > k) {
                    runs = Some(key);
                }
            }
        }
    }
    runs.map(|(n, Reverse(p), Reverse(start))| (start, start + n, p))
}

fn unique(text: &[u8], key: &[u8]) -> Option<usize> {
    let mut sites = text.windows(key.len());
    let start = sites.position(|s| s == key)?;
    sites.all(|s| s != key).then_some(start)
}

fn tokens(word: &[u8], bound: usize) -> Result<Vec<(usize, &[u8])>> {
    let shifts = [0, 2, 5, 8, 12, 17, 22, 28, 34, 41, 48, 56, 68, 80, 96];
    let mut parts = buffer(3 * shifts.len())?;
    for shift in shifts {
        for k in [10, 8, 6] {
            if shift + k > bound {
                continue;
            }
            let end = bound - shift;
            let token = &word[end - k..end];
            if unique(word, token).is_some() {
                parts.push((end, token));
            }
        }
    }
    Ok(parts)
}

fn anchor(parts: &[(usize, &[u8])], read: &[u8]) -> Option<(i64, i64)> {
    parts
        .iter()
        .filter_map(|&(end, token)| {
            let observed = unique(read, token)? + token.len();
            (observed.abs_diff(end) <= 8 + end / 4).then_some((
                end + 4 * (token.len() - 6),
                token.len(),
                end,
                observed,
            ))
        })
        .max()
        .map(|(_, _, end, observed)| (observed as i64, end as i64))
}

fn median(v: &mut [i64]) -> i64 {
    v.sort_unstable();
    (v[(v.len() - 1) / 2] + v[v.len() / 2]) / 2
}

fn center(rows: &[[i64; 4]], k: usize) -> Result<(i64, i64)> {
    let mut v = super::super::collect(rows.iter().map(|r| r[k]))?;
    let m = median(&mut v);
    for x in &mut v {
        *x = (*x - m).abs();
    }
    Ok((m, median(&mut v).max(1)))
}

fn supports(reads: &Reads, word: &[u8], left: usize, right: usize, delta: i64) -> Result<bool> {
    let rev = super::super::collect(word.iter().rev().copied())?;
    let front = tokens(word, left)?;
    let back = tokens(&rev, word.len() - right)?;
    let mut rows = buffer(reads.len())?;
    let mut reversed = buffer(reads.iter().map(Vec::len).max().unwrap())?;
    for r in reads {
        let Some((a, u)) = anchor(&front, r) else { continue };
        reversed.clear();
        reversed.extend(r.iter().rev().copied());
        let Some((b, v)) = anchor(&back, &reversed) else { continue };
        let outer = u + v;
        let inner = word.len() as i64 - outer;
        let seen = r.len() as i64 - a - b;
        if inner > 0 && seen > 0 {
            rows.push([a + b - outer, outer, seen - inner, inner]);
        }
    }
    if rows.len() < 4 {
        return Ok(false);
    }
    let (x, dx) = center(&rows, 0)?;
    let (y, dy) = center(&rows, 2)?;
    rows.retain(|r| (r[0] - x).abs() <= 4 * dx && (r[2] - y).abs() <= 4 * dy);
    if rows.len() < 4 || rows.len() * 2 < reads.len() || y * delta <= 0 {
        return Ok(false);
    }
    let sum = |k: usize| rows.iter().map(|r| r[k]).sum::<i64>();
    let (drift, extent, net, inside) = (sum(0), sum(1), sum(2), sum(3));
    let difference = net * extent - drift * inside;
    let scale = rows.len() as i64 * (extent + drift);
    // The mean change, rounded to nearest with half ties toward zero,
    // should agree in direction or round to zero.
    Ok(difference.signum() == delta.signum() || 2 * difference.abs() <= scale)
}

pub(super) fn adjust(
    g: &Graph,
    reads: &Reads,
    word: &[u8],
    offer: &[u8],
    base: &[u8],
) -> Result<Option<Consensus>> {
    let Some((left, right, p)) = longest(word) else { return Ok(None) };
    let delta = base.len() as i64 - word.len() as i64;
    if !(2..=4).contains(&p)
        || delta.unsigned_abs() < p as u64
        || !reads.iter().any(|r| r.len() < word.len())
        || !reads.iter().any(|r| r.len() > word.len())
    {
        return Ok(None);
    }
    let drift: i64 = reads.iter().map(|r| r.len() as i64 - word.len() as i64).sum();
    if drift * delta <= 0 || !supports(reads, word, left, right, delta)? {
        return Ok(None);
    }
    let trial = if delta > 0 {
        join(&[&word[..left + p], &word[left..]])?
    } else {
        join(&[&word[..left], &word[left + p..]])?
    };
    let result = project::nearest(g, &trial)?;
    Ok((distance(&result.sequence, offer)? <= 4 && distance(&result.sequence, base)? <= 4)
        .then_some(result))
}
