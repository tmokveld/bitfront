//! Find every occurrence of each disjoint query seed, in order per seed.
//! The caller decides which edits can disrupt seeds and how far they drift.

pub(crate) const MAX_SEEDS: usize = 256;

// Return false on early termination, including excessive hash collisions.
// Only a complete scan can exclude placements elsewhere in the target.
pub(crate) fn scan<const LEN: usize>(
    query: &[u8], target: &[u8], count: usize, mut visit: impl FnMut(usize, usize) -> bool,
) -> bool {
    const WORD: usize = size_of::<u64>();
    const HASH_BITS: usize = 10;
    fn bucket(bytes: &[u8]) -> usize {
        let word = u64::from_le_bytes(*bytes.first_chunk().unwrap());
        (word.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> (64 - HASH_BITS)) as usize
    }

    // A 16-byte seed contains an aligned word at any of eight phases.
    // An eight-byte seed needs a probe at every target byte. Index every
    // phase and chain collisions so no occurrence is lost.
    let stride = (LEN - WORD + 1).min(WORD);
    let mut heads = [0u16; 1 << HASH_BITS];
    let mut next = [0u16; MAX_SEEDS * WORD];
    for (i, seed) in query.chunks_exact(LEN).take(count).enumerate() {
        for phase in 0..stride {
            let head = &mut heads[bucket(&seed[phase..])];
            let id = i * stride + phase;
            next[id] = *head;
            *head = (id + 1) as u16;
        }
    }
    let mut work = target.len();
    for (i, word) in target.windows(WORD).step_by(stride).enumerate() {
        let mut link = heads[bucket(word)];
        while link != 0 {
            if work == 0 { return false; }
            work -= 1;
            let id = link as usize - 1;
            link = next[id];
            let q = id / stride * LEN;
            let Some(j) = (i * stride).checked_sub(id % stride) else { continue };
            if target.get(j..j + LEN) == Some(&query[q..q + LEN]) && !visit(q, j) {
                return false;
            }
        }
    }
    true
}
