//! Assemble exact pieces displaced between reads. At each new position
//! each read offers at most one vote per byte, even in a repeat.

use super::{
    Consensus, Estimate, Graph, Origin, Reads, Result, alphabet, baseline, buffer, copy, duplicate,
    evidence::Stats, filled, project,
};
use baseline::{Base, Kind, one_way};

pub(super) fn prefix(reads: &Reads, need: usize, limit: usize, stop: &[u8]) -> Result<Option<Vec<u8>>> {
    let letters = alphabet(reads)?;
    let depth = reads.len();
    if depth < need || letters.is_empty() {
        return Ok(None);
    }
    let mut code = [0; 256];
    for (k, &b) in letters.iter().enumerate() {
        code[b as usize] = k;
    }
    // Each cell is the matching suffix length just before a possible
    // next byte or end. Make an exact prefix outrank an interior match.
    let mut rows = buffer(depth)?;
    for r in reads {
        let mut row = filled(r.len() + 1, 0usize)?;
        row[0] = 9;
        rows.push(row);
    }
    let mut offers = filled((letters.len() + 1) * depth, 0usize)?;
    let mut word = buffer(limit)?;
    loop {
        offers.fill(0);
        for (i, (row, read)) in rows.iter().zip(reads).enumerate() {
            for (j, &len) in row.iter().enumerate() {
                if len >= 8 {
                    let k = read.get(j).map_or(letters.len(), |&b| code[b as usize]);
                    let slot = &mut offers[k * depth + i];
                    *slot = (*slot).max(len);
                }
            }
        }
        // The longest context supported by at least 'need' reads
        // for the same next byte determines the voting threshold.
        let cutoff = offers
            .chunks_exact_mut(depth)
            .map(|row| *row.select_nth_unstable(depth - need).1)
            .max()
            .unwrap();
        if cutoff < 8 {
            return Ok(None);
        }
        let mut winner = None;
        let mut high = (0, 0);
        for (k, row) in offers.chunks_exact(depth).enumerate() {
            let votes = row.iter().filter(|&&n| n >= cutoff);
            let key = (votes.clone().count(), votes.sum::<usize>());
            if key > high {
                high = key;
                winner = Some(k);
            } else if key == high {
                winner = None;
            }
        }
        let k = require!(winner);
        if k == letters.len() {
            return Ok(stop.is_empty().then_some(word));
        }
        if word.len() == limit {
            return Ok(None);
        }
        let b = letters[k];
        word.push(b);
        if !stop.is_empty() && word.ends_with(stop) {
            return Ok(Some(word));
        }
        for (r, row) in reads.iter().zip(&mut rows) {
            for j in (0..r.len()).rev() {
                row[j + 1] = if r[j] == b { row[j] + 1 } else { 0 };
            }
            row[0] = 0;
        }
    }
}

pub(super) fn consistent(
    g: &Graph,
    old: &Consensus,
    cap: &Consensus,
    reads: &Reads,
) -> Result<Option<Estimate>> {
    let (n, m) = (reads.len(), reads[0].len());
    if !(4..=64).contains(&n) || !(64..=2048).contains(&m) || one_way(&cap.sequence, reads) {
        return Ok(None);
    }
    let stats = Stats::scan(&cap.sequence, reads)?;
    if 9 * stats.edits < stats.cost && !stats.concentrated(n) {
        return Ok(None);
    }
    let rev = baseline::reverse(reads)?;
    let mut last = n + 1;
    for divisor in [3, 4, 8, 64] {
        let need = n.div_ceil(divisor).max(2);
        if need == last {
            continue;
        }
        last = need;
        let Some(word) = prefix(reads, need, 3 * m / 2, &[])? else { continue };
        if 3 * word.len() < 2 * m
            || !prefix(&rev, need, 3 * m / 2, &[])?.is_some_and(|v| v.iter().rev().eq(&word))
        {
            continue;
        }
        let origin = if one_way(&word, reads) {
            Origin::Contained
        } else if divisor <= 4 && word.len() == m && Stats::scan(&word, reads)?.cost <= stats.cost {
            Origin::Balanced
        } else {
            continue;
        };
        let answer = if word == old.sequence {
            duplicate(old)?
        } else if word == cap.sequence {
            duplicate(cap)?
        } else {
            project::nearest(g, &word)?
        };
        return Ok(Some(Estimate::new(word, answer).with_origin(origin)));
    }
    Ok(None)
}

// Called for equal lengths, an established overlap, or clustered errors.
pub(super) fn select(g: &Graph, old: &Consensus, reads: &Reads, base: &Base) -> Result<Estimate> {
    let cap = &base.nearest;
    if base.kind == Kind::Overlap {
        return Ok(Estimate::new(copy(&base.word)?, duplicate(cap)?).with_origin(Origin::Contained));
    }
    let moved = base.kind == Kind::Columns && base.word != cap.sequence;
    if base.kind == Kind::Columns && !moved
        || base.kind == Kind::Edge && reads.iter().all(|r| r.len() == reads[0].len())
    {
        return Estimate::held(cap);
    }
    let anchor = if moved { old } else { cap };
    if one_way(&anchor.sequence, reads) {
        return Ok(Estimate::held(anchor)?.with_origin(Origin::Contained));
    }
    if let Some(word) = baseline::stitch(reads, &[11, 15, 9], true)?
        && reads.iter().all(|r| 2 * r.len().max(word.len()) <= 3 * r.len().min(word.len()))
    {
        let answer = project::nearest(g, &word)?;
        return Ok(Estimate::new(word, answer).with_origin(Origin::Bridge));
    }
    let mut held = Estimate::held(anchor)?;
    if moved {
        held.word = copy(&base.word)?;
    }
    Ok(held)
}
