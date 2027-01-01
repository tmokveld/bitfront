//! Convert quantized log gains into one deterministic batch of
//! nonoverlapping edits. A cut may coincide with the end of the word.

use super::{Result, buffer, filled, push};
use std::cmp::Reverse;

pub(super) type Change<'a> = (Reverse<i64>, usize, usize, &'a [u8]);

// Rows contain one deletion followed by insertion / substitution pairs
// in byte order. For a run only propose length changes at its start.
pub(super) fn single<'a>(
    w: &[u8],
    letters: &'a [u8],
    scores: &[i64],
    minimum: i64,
) -> Result<Vec<Change<'a>>> {
    let mut out = Vec::new();
    for (i, row) in scores.chunks_exact(1 + 2 * letters.len()).enumerate() {
        if row[0] > minimum && i < w.len() && (i == 0 || w[i] != w[i - 1]) {
            push(&mut out, (Reverse(row[0]), i, 1, &[][..]))?;
        }
        for (k, b) in letters.iter().enumerate() {
            let add = row[2 * k + 1];
            let sub = row[2 * k + 2];
            let one = std::slice::from_ref(b);
            if add > minimum && (i == 0 || w[i - 1] != *b) {
                push(&mut out, (Reverse(add), i, 0, one))?;
            }
            if sub > minimum && i < w.len() && w[i] != *b {
                push(&mut out, (Reverse(sub), i, 1, one))?;
            }
        }
    }
    Ok(out)
}

pub(super) fn batch(
    word: &[u8],
    mut edits: Vec<Change<'_>>,
    spacing: usize,
    region: impl Fn(usize, usize, usize) -> (usize, usize),
) -> Result<Option<Vec<u8>>> {
    if edits.is_empty() {
        return Ok(None);
    }
    edits.sort_unstable();
    let mut blocked = filled(word.len() + 1, false)?;
    let mut chosen = Vec::new();
    for (_, pos, take, add) in edits {
        let (start, end) = region(pos, take, add.len());
        if blocked[start..=end].contains(&true) {
            continue;
        }
        blocked[start.saturating_sub(spacing)..=(end + spacing).min(word.len())].fill(true);
        push(&mut chosen, (pos, take, add))?;
    }
    rewrite(word, &mut chosen).map(Some)
}

pub(super) fn rewrite(word: &[u8], edits: &mut [(usize, usize, &[u8])]) -> Result<Vec<u8>> {
    edits.sort_unstable();
    let len = edits.iter().fold(word.len(), |n, (_, take, add)| n - take + add.len());
    super::limit(len, super::MAX_WORK, "bytes in an edited word")?;
    let mut result = buffer(len)?;
    let mut at = 0;
    for &(i, take, add) in edits.iter() {
        result.extend_from_slice(&word[at..i]);
        result.extend_from_slice(add);
        at = i + take;
    }
    result.extend_from_slice(&word[at..]);
    Ok(result)
}
