//! Align each observation to a draft. Insertions need a strict
//! majority. Existing positions survive a tie with the gap count.

use super::{InputTooLong, Result, alignment, buffer, collect, push};
use crate::Op;
use std::cmp::Reverse;

#[derive(Default)]
struct Votes {
    frequent: [(u8, usize); 4],
    extra: Vec<(u8, usize)>,
    total: usize,
}

impl Votes {
    fn count(&mut self, byte: u8) -> Result<()> {
        self.total += 1;
        for (b, n) in self.frequent.iter_mut().chain(&mut self.extra) {
            if *n == 0 || *b == byte {
                *b = byte;
                *n += 1;
                return Ok(());
            }
        }
        push(&mut self.extra, (byte, 1))
    }

    fn best(&self, prev: Option<u8>) -> u8 {
        self.frequent
            .iter()
            .chain(&self.extra)
            .max_by_key(|&&(b, n)| (n, Some(b) == prev, Reverse(b)))
            .unwrap()
            .0
    }
}

pub(super) fn step(draft: &[u8], reads: &[impl AsRef<[u8]>]) -> Result<Vec<u8>> {
    let mut aligned = collect((0..draft.len()).map(|_| Votes::default()))?;
    let mut extra = collect((0..=draft.len()).map(|_| Vec::<Votes>::new()))?;
    for word in reads {
        let word = word.as_ref();
        let mut i = 0;
        let mut j = 0;
        for run in alignment(word, draft)?.runs {
            match run.op {
                Op::Delete => j += run.len,
                Op::Match | Op::Mismatch => {
                    for slot in &mut aligned[j..j + run.len] {
                        slot.count(word[i])?;
                        i += 1;
                    }
                    j += run.len;
                }
                Op::Insert => {
                    let row = &mut extra[j];
                    if row.len() < run.len {
                        row.try_reserve_exact(run.len - row.len()).map_err(|_| InputTooLong)?;
                        row.resize_with(run.len, Votes::default);
                    }
                    for slot in &mut row[..run.len] {
                        slot.count(word[i])?;
                        i += 1;
                    }
                }
            }
        }
    }
    let mut result = buffer(draft.len())?;
    for (j, row) in extra.iter().enumerate() {
        for slot in row {
            if 2 * slot.total <= reads.len() {
                break;
            }
            push(&mut result, slot.best(None))?;
        }
        if j < draft.len() && 2 * aligned[j].total >= reads.len() {
            push(&mut result, aligned[j].best(Some(draft[j])))?;
        }
    }
    Ok(result)
}
