//! Index concrete spellings of short, disjoint IUPAC anchors. Only canonical
//! target windows use this index. Lane IDs always refer to the original masks.

use super::{Candidates, digit, neighborhood::spellings, rolling_keys};

pub(super) struct Anchors {
    heads: Vec<u32>,
    links: Vec<Link>,
    masks: Vec<u8>,
    width: usize,
}

struct Link {
    next: u32,
    id: u32,
    from: u8,
}

// At most nine symbols: even the all-N product fits in a 32-bit usize.
fn variants(masks: &[u8]) -> usize {
    masks.iter().map(|m| m.count_ones() as usize).product()
}

fn expand(masks: &[u8], word: usize, save: &mut impl FnMut(usize)) {
    if let Some((&mask, tail)) = masks.split_first() {
        for (i, &base) in b"ACGT".iter().enumerate() {
            if mask & (1 << i) != 0 {
                expand(tail, (word << 2) | digit(base), save);
            }
        }
    } else {
        save(word);
    }
}

// Pick the geometry once for the prospective group. Removing an expensive
// pattern must not change the pieces used to admit its neighbours.
#[derive(Clone, Copy)]
pub(crate) struct AnchorLayout {
    count: usize,
    width: usize,
    edit: bool,
}

impl AnchorLayout {
    pub(crate) fn new(n: usize, k: usize, lanes: usize) -> Self {
        // With k+1 pieces one is intact. For k = 2b-1 one of b pieces has
        // at most one edit: a 9-base anchor still supplies an 8-base key
        // after a deletion. Only build neighborhoods for full lane groups
        // when the exact pieces would give shorter keys.
        let edit = lanes >= 16 && k % 2 == 1 && n / k.div_ceil(2) >= 9 && n / (k + 1) < 8;
        let count = if edit { k.div_ceil(2) } else { k + 1 };
        // Keep small exact tables within 16 KiB. Approximate candidates
        // require a full profile scan, so prefer the most selective key.
        let cap = if k == 0 && lanes < 32 { 6 } else { 8 };
        Self { count, width: (n / count).min(cap), edit }
    }

    fn seeds(self, masks: &[u8]) -> impl Iterator<Item = (usize, usize)> + '_ {
        let len = self.width + usize::from(self.edit);
        (0..self.count).map(move |i| {
            let start = i * masks.len() / self.count;
            let end = (i + 1) * masks.len() / self.count;
            let (offset, copies) = masks[start..end].windows(len).map(variants)
                .enumerate().min_by_key(|&(_, copies)| copies).unwrap();
            (start + offset, copies)
        })
    }

    // No more alternatives per anchor than a four-base keyspace. With
    // at most four ambiguous bases even the worst placement fits.
    pub(crate) fn accepts(self, query: &[u8], mask: &[u8; 256]) -> bool {
        if query.iter().filter(|&&b| mask[b as usize].count_ones() > 1).nth(4).is_none() {
            return true;
        }
        let mut masks = [0; 64];
        for (slot, &b) in masks.iter_mut().zip(query) {
            *slot = mask[b as usize];
        }
        self.seeds(&masks[..query.len()]).all(|(_, copies)| copies <= 256)
    }
}

impl Anchors {
    pub(super) fn new(
        queries: &[&[u8]], layout: AnchorLayout, mask: &[u8; 256], left: &mut usize,
    ) -> Option<Self> {
        let n = queries[0].len();
        let AnchorLayout { count, width, edit } = layout;
        let len = width + usize::from(edit);
        let buckets = 1usize << (2 * width);
        let bytes = queries.len().checked_mul(n)?;
        let mut available = left.checked_sub(bytes)?.checked_sub(buckets * size_of::<u32>())?;
        let mut masks = Vec::with_capacity(bytes);
        // count <= n, and the byte count above limits even the temporary offsets.
        let mut seeds = Vec::with_capacity(queries.len() * count);
        let mut capacity = 0;
        for q in queries {
            let base = masks.len();
            masks.extend(q.iter().map(|&b| mask[b as usize]));
            for (offset, copies) in layout.seeds(&masks[base..]) {
                debug_assert!(copies <= 256);
                // Original, 3L substitutions, <=L deletions and <=3L+4 insertions.
                let entries = if edit { copies * (7 * len + 5) } else { copies };
                available = available.checked_sub(entries * size_of::<Link>())?;
                capacity += entries;
                seeds.push(base + offset);
            }
        }
        // A probe costs about a packed column. Skip the neighborhood if
        // its projected mean chain already costs more than dense scoring.
        if edit && capacity.div_ceil(buckets) > super::packed_groups(queries.len(), n) {
            return None;
        }
        let mut links = Vec::with_capacity(capacity);
        let mut heads = vec![0; buckets];
        for start in seeds {
            let first = links.len();
            let mut insert = |hash: usize| {
                // Different edits or spellings can share a projected prefix.
                if heads[hash] as usize <= first {
                    links.push(Link {
                        next: heads[hash],
                        id: (start / n) as u32,
                        from: (start % n) as u8,
                    });
                    heads[hash] = links.len() as u32;
                }
            };
            expand(&masks[start..start + len], 0, &mut |word| {
                if edit {
                    spellings(word, len, |w, size| insert(w >> (2 * (size - width))));
                } else {
                    insert(word);
                }
            });
        }
        *left = available;
        Some(Self { heads, links, masks, width })
    }

    pub(super) fn estimated_windows(&self, bytes: usize) -> usize {
        (self.links.len() * bytes).div_ceil(self.heads.len())
    }

    pub(super) fn collect(&self, tile: &[u8], out: &mut Candidates<'_>) -> Option<()> {
        for (pos, hash) in rolling_keys(tile, self.width, self.heads.len() - 1).enumerate() {
            let mut link = self.heads[hash];
            while link != 0 {
                out.probe(pos)?;
                let p = &self.links[(link - 1) as usize];
                link = p.next;
                let from = usize::from(p.from);
                // An exact key proves the middle; check only its flanks.
                // At k > 0 the shared verifier scores the original lane.
                if out.k == 0 && self.width < out.n {
                    let Some(start) = pos.checked_sub(from) else { continue };
                    let Some(text) = tile.get(start..start + out.n) else { continue };
                    let base = p.id as usize * out.n;
                    let q = &self.masks[base..base + out.n];
                    // digit() orders bases A,C,T,G, not A,C,G,T.
                    let matches = |i: usize| q[i] & [1, 2, 8, 4][digit(text[i])] != 0;
                    if !(0..from).all(matches) || !(from + self.width..out.n).all(matches) {
                        continue;
                    }
                }
                out.predict(p.id, pos, from, pos + self.width)?;
            }
        }
        Some(())
    }
}
