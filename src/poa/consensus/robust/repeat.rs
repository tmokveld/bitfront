//! Locate a low-diversity segment between identifiable flanks.
//! Contiguous copies, one abundant symbol and approximate repeats
//! provide different evidence about the two boundaries.

use super::{Result, buffer, collect, copy, distance, fit, period, push};
use period::Region;
use std::cmp::Reverse;

pub(super) mod phase;

// Last row of global unit edit distance. On a tie, prefer a read
// prefix close in length to the flank, then the shorter prefix.
pub(super) fn cut(flank: &[u8], read: &[u8]) -> Result<(usize, usize)> {
    let mut row = collect(0..=read.len())?;
    for (i, &a) in flank.iter().enumerate() {
        let mut diagonal = i;
        row[0] = i + 1;
        for (j, &b) in read.iter().enumerate() {
            let prev = row[j + 1];
            row[j + 1] = (diagonal + usize::from(a != b)).min(1 + prev.min(row[j]));
            diagonal = prev;
        }
    }
    Ok(row.into_iter().enumerate().min_by_key(|&(j, cost)| (cost, j.abs_diff(flank.len()), j)).unwrap())
}

pub(super) fn dominant(w: &[u8]) -> Result<Option<Region>> {
    let mut seen = [false; 256];
    let mut best = None;
    let mut high = 0;
    for &byte in w {
        if std::mem::replace(&mut seen[byte as usize], true) {
            continue;
        }
        let (mut left, mut covered, mut score) = (0, 0, 0i32);
        for (i, &b) in w.iter().enumerate() {
            score += if b == byte { 1 } else { -8 };
            covered += usize::from(b == byte);
            if score <= 0 {
                score = 0;
                left = i + 1;
                covered = 0;
            } else if score > high {
                high = score;
                best = Some((left, i + 1, covered, byte));
            }
        }
    }
    let (left, right, covered, b) = require!(best);
    Ok(Some(Region { left, right, covered, motif: copy(&[b])?, phase: 0 }))
}

pub(super) fn span(w: &[u8]) -> Result<Option<Region>> {
    let good = |r: &Region| {
        r.length() * 3 >= w.len()
            && r.length() >= 80
            && w.len() - r.length() >= 40
            && 10 * r.covered >= 9 * r.length()
    };
    let periodic = period::strongest(w)?.filter(|r| good(r) && r.motif.len() > 1);
    Ok(periodic.into_iter().chain(dominant(w)?.filter(good)).max_by_key(|r| r.covered))
}

pub(super) fn interval(w: &[u8], p: usize) -> Option<(i32, usize, usize)> {
    let mut best = None;
    let (mut start, mut score) = (0, 0);
    for i in p..w.len() {
        score += if w[i] == w[i - p] { 1 } else { -2 };
        if score < 0 {
            score = 0;
            start = i - p + 1;
        } else if score > 0 && best.is_none_or(|(high, _, _)| score > high) {
            best = Some((score, start, i + 1));
        }
    }
    best
}

pub(super) fn primitive(w: &[u8]) -> bool {
    !(1..w.len()).any(|p| w.len().is_multiple_of(p) && w[..w.len() - p] == w[p..])
}

pub(super) fn canonical<const N: usize>(word: &[u8]) -> [u8; N] {
    let n = word.len();
    let mut best = [0; N];
    best[..n].copy_from_slice(word);
    let mut trial = best;
    for _ in 1..n {
        trial[..n].rotate_left(1);
        best = best.min(trial);
    }
    best
}

pub(super) fn mode(w: &[u8], p: usize) -> Result<Option<(Vec<u8>, usize)>> {
    let mut keys = collect(w.windows(p).map(canonical::<16>))?;
    keys.sort_unstable();
    let group = require!(keys.chunk_by(|a, b| a == b).max_by_key(|g| (g.len(), Reverse(g[0]))));
    let winner = &group[0][..p];
    if !primitive(winner) {
        return Ok(None);
    }
    Ok(Some((copy(winner)?, group.len())))
}

pub(super) fn start(w: &[u8], motif: &[u8]) -> Result<usize> {
    let p = motif.len();
    let n = w.len().min((3 * p).max(12));
    let mut best = (usize::MAX, 0, 0);
    for phase in 0..p {
        let mut sample = [0; 50];
        for (i, b) in sample[..n + 2].iter_mut().enumerate() {
            *b = motif[(phase + i) % p];
        }
        for len in n.saturating_sub(2)..=n + 2 {
            best = best.min((distance(&w[..n], &sample[..len])?, n.abs_diff(len), phase));
        }
    }
    Ok(best.2)
}

pub(super) fn lag(w: &[u8]) -> Result<Option<Region>> {
    let mut best = None;
    for p in 2..=16 {
        let Some((score, left, right)) = interval(w, p) else { continue };
        let n = right - left;
        if n < 80.max(6 * p) || 4 * n < w.len() || w.len() - n < 40 || 3 * score < (n - p) as i32 {
            continue;
        }
        let x = &w[left..right];
        let Some((mut motif, count)) = mode(x, p)? else { continue };
        let rank = (score, count, Reverse(p));
        if 4 * count <= n - p || best.as_ref().is_some_and(|(key, _)| *key >= rank) {
            continue;
        }
        let k = start(x, &motif)?;
        motif.rotate_left(k);
        let rev = |s: &[u8]| collect(s.iter().rev().copied());
        let phase = (p - start(&rev(x)?, &rev(&motif)?)?) % p;
        let covered = (score as usize + 2 * (n - p)) / 3 + p;
        best = Some((rank, Region { left, right, motif, phase, covered }));
    }
    Ok(best.map(|(_, region)| region))
}

pub(super) fn detect(w: &[u8]) -> Result<Option<Region>> {
    if let Some(r) = span(w)? {
        return Ok(Some(r));
    }
    if let Some(r) = lag(w)? {
        return Ok(Some(r));
    }
    // A low-information region with unknown period. Zero coverage
    // distinguishes these cuts from evidence for a single symbol.
    let (mut start, mut score) = (0, 0i32);
    let mut best = None;
    for (i, v) in fit::information(w)?.into_iter().enumerate() {
        score += if v < 0.12 { 1 } else { -2 };
        if score < 0 {
            score = 0;
            start = i + 1;
        } else if best.is_none_or(|(s, _, _)| score > s) {
            best = Some((score, start, i + 1));
        }
    }
    let (score, left, right) = require!(best);
    let n = right - left;
    if n < 96 || 4 * n < w.len() || w.len() - n < 35 || 2 * score < n as i32 {
        return Ok(None);
    }
    Ok(Some(Region { left, right, covered: 0, phase: 0, motif: copy(&[w[left]])? }))
}

pub(super) fn stretch(w: &[u8], r: &Region, size: usize) -> Result<Option<Vec<u8>>> {
    let b = r.motif[0];
    let middle = &w[r.left..r.right];
    let plain = middle.iter().filter(|&&v| v == b).count();
    let wanted = require!(size.checked_sub(middle.len() - plain));
    if plain == 0 {
        return Ok(None);
    }
    let len = w.len() - middle.len() + size;
    super::limit(len, super::MAX_WORK, "bytes in a length estimate")?;
    let mut out = buffer(len)?;
    out.extend_from_slice(&w[..r.left]);
    let mut rank = 0;
    let target = |i| (i * wanted + plain / 2) / plain;
    for &c in middle {
        if c == b {
            let added = target(rank + 1) - target(rank);
            out.resize(out.len() + added, b);
            rank += 1;
        } else {
            out.push(c);
        }
    }
    out.extend_from_slice(&w[r.right..]);
    Ok(Some(out))
}

// Distribute whole copies across matching stretches. Keep interruptions.
pub(super) fn adjust(w: &[u8], r: &Region, size: usize) -> Result<Option<Vec<u8>>> {
    let n = r.length();
    let p = r.motif.len();
    if p == 1 {
        return stretch(w, r, size);
    }
    let units = (size.abs_diff(n) + p / 2) / p;
    if units == 0 {
        return Ok(Some(copy(w)?));
    }
    let x = &w[r.left..r.right];
    let mut spans = Vec::new();
    let (mut i, mut total) = (p, 0);
    while i < n {
        let j = i;
        while i < n && x[i] == x[i - p] {
            i += 1;
        }
        let count = (i - j) / p;
        if count > 0 {
            push(&mut spans, (j, count))?;
            total += count;
        }
        i += 1;
    }
    if total == 0 || size < n && units > total {
        return Ok(None);
    }
    let extra = units * p;
    let len = if size > n { w.len() + extra } else { w.len() - extra };
    super::limit(len, super::MAX_WORK, "bytes in a repeat adjustment")?;
    let mut out = buffer(len)?;
    out.extend_from_slice(&w[..r.left]);
    let quota = |k| (k * units + total / 2) / total;
    let (mut at, mut covered) = (0, 0);
    for (j, count) in spans {
        let take = quota(covered + count) - quota(covered);
        out.extend_from_slice(&x[at..j]);
        if size > n {
            for _ in 0..take {
                out.extend_from_slice(&x[j..j + p]);
            }
            at = j;
        } else {
            at = j + p * take;
        }
        covered += count;
    }
    out.extend_from_slice(&w[r.left + at..]);
    debug_assert_eq!(out.len(), len);
    Ok(Some(out))
}

// Sum over the possible number of silent steps ending in each
// phase. Reverse the recurrence for the suffix of an observation.
pub(super) fn close(row: &mut [f64], drop: f64, factor: f64, reverse: bool) {
    let n = row.len();
    let index = |j| if reverse { n - 1 - j } else { j };
    let mut mass = 0.;
    for j in 0..n {
        mass = row[index(j)] + drop * mass;
    }
    mass *= factor;
    for j in 0..n {
        mass = row[index(j)] + drop * mass;
        row[index(j)] = mass;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cuts_match_separate_distances_to_all_prefixes() {
        let words: Vec<Vec<_>> = (1..64usize)
            .map(|mut code| {
                let mut w = Vec::new();
                while code > 1 {
                    w.push((code % 2) as u8);
                    code /= 2;
                }
                w
            })
            .collect();
        for w in &words {
            for read in &words {
                let (cost, _, pos) = (0..=read.len())
                    .map(|i| (crate::distance(w, &read[..i]).unwrap(), i.abs_diff(w.len()), i))
                    .min()
                    .unwrap();
                assert_eq!(cut(w, read).unwrap(), (pos, cost));
            }
        }
    }

    #[test]
    fn both_directions_sum_all_silent_turns() {
        let d = 0.43f64;
        for n in 1..=16 {
            for reverse in [false, true] {
                let mut row: Vec<_> = (1..=n).map(|j| j as f64).collect();
                let mut want = vec![0.; n];
                for (j, &x) in row.iter().enumerate() {
                    for steps in 0..128 {
                        let off = if reverse { n - steps % n } else { steps % n };
                        want[(j + off) % n] += x * d.powi(steps as i32);
                    }
                }
                close(&mut row, d, 1. / (1. - d.powi(n as i32)), reverse);
                for (x, y) in row.iter().zip(want) {
                    assert!((x - y).abs() < 1e-11);
                }
            }
        }
    }
}
