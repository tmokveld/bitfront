//! Establish one supported reference walk. Strong length imbalance
//! suggests insertions or deletions. With equal lengths, a column vote
//! must also fit the observations under global edit distance.

use super::{Consensus, Graph, Reads, Result, buffer, copy, duplicate, filled, project, total};
use std::cmp::Reverse;

mod polish;

#[derive(Clone, Copy, Eq, PartialEq)]
pub(super) enum Kind {
    Edge,
    Columns,
    Overlap,
    Incoming,
    Refined,
}

pub(super) struct Base {
    pub word: Vec<u8>,
    pub kind: Kind,
    pub nearest: Consensus,
}

pub(super) fn build(
    g: &Graph,
    old: &Consensus,
    reads: &Reads,
    workers: super::Workers,
) -> Result<Base> {
    let w = &old.sequence;
    let size = reads.iter().map(Vec::len).sum::<usize>();
    let mass = w.len() * reads.len();
    let edits = total(w, reads)?;
    if size > mass && 4 * (size - mass) >= 3 * edits {
        let nearest = edge_vote(g, size)?;
        return Ok(Base { word: Vec::new(), kind: Kind::Edge, nearest });
    }
    let equal = reads.iter().all(|s| s.len() == reads[0].len());
    let (word, kind) = if equal && let Some(word) = plurality(w, reads)? {
        (word, Kind::Columns)
    } else if equal || size < mass && 4 * (mass - size) >= 3 * edits {
        match stitch(reads, &[11], false)? {
            Some(word) => (word, Kind::Overlap),
            None => (copy(w)?, Kind::Incoming),
        }
    } else {
        let width = (4 + (edits / reads.len()).isqrt()).min(14);
        (polish::refine(w, reads, width, workers)?, Kind::Refined)
    };
    let nearest = if word == *w { duplicate(old)? } else { project::nearest(g, &word)? };
    Ok(Base { word, kind, nearest })
}

fn plurality(old: &[u8], reads: &Reads) -> Result<Option<Vec<u8>>> {
    let len = reads[0].len();
    let mut word = buffer(len)?;
    let mut mismatches = 0;
    for i in 0..len {
        let mut counts = [0usize; 256];
        for r in reads {
            counts[r[i] as usize] += 1;
        }
        let (n, _, Reverse(byte)) = reads
            .iter()
            .map(|r| {
                let b = r[i];
                (counts[b as usize], old.len() == len && b == old[i], Reverse(b))
            })
            .max()
            .unwrap();
        word.push(byte);
        mismatches += reads.len() - n;
    }
    Ok((5 * mismatches <= 6 * total(&word, reads)?).then_some(word))
}

pub(super) fn subsequence(short: &[u8], long: &[u8]) -> bool {
    let mut it = long.iter();
    short.iter().all(|s| it.any(|t| s == t))
}

pub(super) fn one_way(w: &[u8], reads: &Reads) -> bool {
    !w.is_empty() && (reads.iter().all(|r| subsequence(r, w)) || reads.iter().all(|r| subsequence(w, r)))
}

// The key must be sorted. Require an outright winner with two votes.
fn mode<T: Copy + Eq>(mut sorted: &[T]) -> Option<T> {
    let mut high = 1;
    let mut best = None;
    while let Some(&key) = sorted.first() {
        let n = sorted.iter().take_while(|&&x| x == key).count();
        if n > high {
            high = n;
            best = Some(key);
        } else if n == high {
            best = None;
        }
        sorted = &sorted[n..];
    }
    best
}

fn follow(reads: &Reads, k: usize) -> Result<Option<Vec<u8>>> {
    if reads.iter().any(|x| x.len() < k) {
        return Ok(None);
    }
    let mut heads = super::collect(reads.iter().map(|x| &x[..k]))?;
    heads.sort_unstable();
    let Some(head) = mode(&heads) else { return Ok(None) };
    let size = reads.iter().map(|x| x.len() + 1 - k).sum::<usize>();
    let mut arcs = buffer(size)?;
    for read in reads {
        for (i, context) in read.windows(k).enumerate() {
            arcs.push((context, read.get(i + k).copied()));
        }
    }
    arcs.sort_unstable();
    let mut seen = filled(arcs.len(), false)?;
    let mut word = buffer(k + arcs.len())?;
    word.extend_from_slice(head);
    let mut offers = Vec::new();
    loop {
        let last = &word[word.len() - k..];
        let start = arcs.partition_point(|(key, _)| *key < last);
        if start == arcs.len() || seen[start] {
            return Ok(None);
        }
        seen[start] = true;
        offers.clear();
        for &(key, byte) in &arcs[start..] {
            if key != last {
                break;
            }
            super::push(&mut offers, byte)?;
        }
        match mode(&offers) {
            None => return Ok(None),
            Some(None) => return Ok(Some(word)),
            Some(Some(b)) => word.push(b),
        }
    }
}

pub(super) fn reverse(reads: &Reads) -> Result<Vec<Vec<u8>>> {
    let mut out = buffer(reads.len())?;
    for r in reads {
        out.push(super::collect(r.iter().rev().copied())?);
    }
    Ok(out)
}

pub(super) fn stitch(reads: &Reads, widths: &[usize], either: bool) -> Result<Option<Vec<u8>>> {
    let mut backwards = None;
    for &k in widths {
        let Some(w) = follow(reads, k)? else { continue };
        let valid = if either { one_way(&w, reads) } else { reads.iter().all(|r| subsequence(r, &w)) };
        if !valid {
            continue;
        }
        if backwards.is_none() {
            backwards = Some(reverse(reads)?);
        }
        if let Some(other) = follow(backwards.as_ref().unwrap(), k)?
            && other.iter().rev().eq(&w)
        {
            return Ok(Some(w));
        }
    }
    Ok(None)
}

pub(super) fn edge_vote(g: &Graph, size: usize) -> Result<Consensus> {
    // Maximize the signed edge vote. One point dominates a change
    // in raw support even if a path used *all* recorded traversals.
    let depth = g.paths().len() as i128;
    let factor = (size + g.paths().len() + 1) as i128;
    g.consensus_by(|e| {
        let n = e.support as i128;
        Some((2 * n - depth) * factor + n)
    })
}
