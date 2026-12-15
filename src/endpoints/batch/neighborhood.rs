//! A more selective filter for large panels of short, collision-prone seeds.
//! With 2b-1 edits, one of b disjoint query blocks has at most one edit.
//! Index every such spelling in the same two-bit alphabet as the exact probes.
//! Projection collisions only add work: the original profiles verify every hit.

use super::{Candidates, digit, key};

// A block of at least 11 bytes still has this prefix after a deletion.
const PREFIX: usize = 10;
const BUCKETS: usize = 1 << (2 * PREFIX);
const MAX_ENTRIES: usize = 128 * 1024;

struct Entry {
    word: u32,
    next: u32,
    id: u16,
    offset: u8,
    // Number of low bits to discard from the rolling word for this spelling.
    shift: u8,
}

pub(super) struct Neighborhood {
    span: usize,
    present: Vec<u64>,
    ranks: Vec<u32>,
    heads: Vec<u32>,
    entries: Vec<Entry>,
}

// Insertions of a symbol identical to its predecessor can be shifted to
// the start of that run. Likewise, delete just one representative per run.
pub(super) fn spellings(word: usize, len: usize, mut emit: impl FnMut(usize, usize)) {
    emit(word, len);
    for i in 0..len {
        let shift = 2 * i;
        let suffix = word & ((1 << shift) - 1);
        let prefix = word >> shift;
        let base = prefix & 3;
        if i == 0 || (suffix >> (shift - 2)) & 3 != base {
            emit(((prefix >> 2) << shift) | suffix, len - 1);
        }
        for replacement in 0..4 {
            if replacement != base {
                emit(word ^ ((base ^ replacement) << shift), len);
                emit((((prefix << 2) | replacement) << shift) | suffix, len + 1);
            }
        }
    }
    for first in 0..4 {
        emit((first << (2 * len)) | word, len + 1);
    }
}

// One chain per occupied prefix, rather than a 4 MiB array of mostly zeros.
fn rank(ranks: &[u32], prefix: usize, bits: u64) -> usize {
    let below = (1u64 << (prefix % 64)) - 1;
    (ranks[prefix / 64] + (bits & below).count_ones()) as usize
}

impl Neighborhood {
    pub(super) fn new(queries: &[&[u8]], n: usize, k: usize) -> Option<Self> {
        // Amortize construction over many lanes, and leave long, already
        // selective exact seeds alone. Even k has an unpaired exact seed.
        if queries.len() < 64 || k.is_multiple_of(2) {
            return None;
        }
        let blocks = k.div_ceil(2);
        let span = n.div_ceil(blocks) + 1;
        if n / blocks <= PREFIX || span > 15 {
            return None;
        }
        // Per block: original + 3L substitutions + <= L deletions + 3L+4
        // insertions. This cap also bounds lane IDs well below u16::MAX.
        let capacity = queries.len().checked_mul(7 * n + 5 * blocks)?;
        if capacity > MAX_ENTRIES {
            return None;
        }
        let mut present = vec![0u64; BUCKETS / 64];
        let mut entries = Vec::with_capacity(capacity);
        for (id, query) in queries.iter().enumerate() {
            for b in 0..blocks {
                let offset = b * n / blocks;
                let block = &query[offset..(b + 1) * n / blocks];
                spellings(key(block), block.len(), |word, len| {
                    let prefix = word >> (2 * (len - PREFIX));
                    present[prefix / 64] |= 1 << (prefix % 64);
                    entries.push(Entry {
                        word: word as u32,
                        next: 0,
                        id: id as u16,
                        offset: offset as u8,
                        shift: (2 * (span - len)) as u8,
                    });
                });
            }
        }
        let mut ranks = Vec::with_capacity(present.len());
        let mut occupied = 0;
        for bits in &present {
            ranks.push(occupied);
            occupied += bits.count_ones();
        }
        let mut heads = vec![0; occupied as usize];
        for (i, entry) in entries.iter_mut().enumerate() {
            let prefix = entry.word as usize >> (2 * (span - PREFIX) - usize::from(entry.shift));
            let slot = rank(&ranks, prefix, present[prefix / 64]);
            entry.next = heads[slot];
            heads[slot] = (i + 1) as u32;
        }
        Some(Self {
            span,
            present,
            ranks,
            heads,
            entries,
        })
    }

    pub(super) fn estimated_windows(&self, bytes: usize) -> usize {
        (self.entries.len() * bytes).div_ceil(BUCKETS)
    }

    pub(super) fn collect(&self, tile: &[u8], out: &mut Candidates<'_>) -> Option<()> {
        let shift = 2 * (self.span - PREFIX);
        let mask = (1 << (2 * self.span)) - 1;
        let mut probe = |start: usize, word: usize| {
            let prefix = word >> shift;
            let bits = self.present[prefix / 64];
            if bits & (1 << (prefix % 64)) == 0 {
                return Some(());
            }
            let mut link = self.heads[rank(&self.ranks, prefix, bits)];
            while link != 0 {
                // Many one-edit spellings can share a prefix. One busy
                // bucket doesn't predict the density of later positions.
                out.probe_chain(out.last)?;
                let entry = &self.entries[link as usize - 1];
                link = entry.next;
                if word >> entry.shift == entry.word as usize {
                    let end = start + self.span - usize::from(entry.shift) / 2;
                    out.predict(u32::from(entry.id), start, usize::from(entry.offset), end)?;
                }
            }
            Some(())
        };
        // The first tile has at least n-k bytes, subsequent ones also carry
        // n+k-1 bytes of history. Both are at least PREFIX, but a final
        // deletion can leave less than a full rolling word (including k=1).
        let warmup = (self.span - 1).min(tile.len());
        let mut word = key(&tile[..warmup]);
        for (start, &byte) in tile[warmup..].iter().enumerate() {
            word = ((word << 2) | digit(byte)) & mask;
            probe(start, word)?;
        }
        // Zero-pad only the lookup. predict() rejects any spelling that
        // would actually consume the padding, even if its trailing bits match.
        word <<= 2 * (self.span - 1 - warmup);
        for start in tile.len() - warmup..=tile.len() - PREFIX {
            word = (word << 2) & mask;
            probe(start, word)?;
        }
        Some(())
    }
}
