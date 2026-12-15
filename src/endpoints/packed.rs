//! Scan disjoint short seeds at sixteen consecutive target starts at a time.

use super::{MIN_INDEX, Pending};
use crate::wavefront::matching_words;
use wide::u8x16;

type Verify<'a> = dyn FnMut(usize, usize, usize) -> bool + 'a;

// One bit per disjoint seed. Below four bytes even random DNA produces
// frequent candidates. At eight bytes the strided index is selective.
pub(crate) fn eligible(n: usize, m: usize, k: usize) -> bool {
    m >= MIN_INDEX && (2..=7).contains(&k) && (4..=7).contains(&(n / (k + 1)))
}

// This projection distinguishes A/C/G/T. For arbitrary bytes it is just
// a fingerprint: confirm the entire seed before consulting its neighbour.
pub(super) fn digit(byte: u8) -> usize {
    usize::from((byte & 6) >> 1)
}

pub(super) fn key(bytes: &[u8]) -> usize {
    bytes.iter().fold(0, |bits, &b| (bits << 2) | digit(b))
}

const LANES: usize = 16;
const BLOCK: usize = LANES + 6 - 1;

// On baseline x86, wide emulates each shuffle with 16 scalar table lookups.
// Compare the same six projected digits with SSE2 instead.
const COMPARE: bool = cfg!(all(
    any(target_arch = "x86", target_arch = "x86_64"),
    not(target_feature = "ssse3"),
));

// Sixteen adjacent two-byte keys, in the same digit order as `key`.
#[inline]
fn keys(block: &[u8; BLOCK], pos: usize) -> u8x16 {
    let load = |i: usize| u8x16::from_array(*block[i..].first_chunk().unwrap()) & u8x16::splat(6);
    (load(pos) << 1u32) | (load(pos + 1) >> 1u32)
}

// At the first mismatch the one remaining edit must skip a query byte,
// a target byte, or both. The end away from the seed is free.
pub(super) fn one_edit<const REV: bool>(q: &[u8], t: &[u8]) -> bool {
    let same = matching_words::<REV>(q, t);
    if same + 1 >= q.len() { return true; }
    if t.len() < q.len() - 1 { return false; }
    if REV {
        let q = &q[..q.len() - same];
        let t = &t[..t.len() - same];
        let (a, b) = (&q[..q.len() - 1], &t[..t.len() - 1]);
        t.ends_with(a) || b.ends_with(a) || b.ends_with(q)
    } else {
        let (q, t) = (&q[same..], &t[same..]);
        t.starts_with(&q[1..]) || t[1..].starts_with(&q[1..]) || t[1..].starts_with(q)
    }
}

#[inline]
pub(super) fn supports_peer(id: usize, peer: &[u8], text: &[u8], seed: std::ops::Range<usize>) -> bool {
    if id.is_multiple_of(2) {
        one_edit::<false>(peer, &text[seed.end..])
    } else {
        one_edit::<true>(peer, &text[..seed.start])
    }
}

#[derive(Clone, Copy, Default)]
struct Seed<'a> {
    offset: usize,
    bytes: &'a [u8],
}

#[derive(Clone, Copy)]
struct Fingerprint {
    head: u8x16,
    tail: u8x16,
    mask: u8x16,
}

struct Index<'a> {
    seeds: [Seed<'a>; 8],
    masks: [u8x16; 3],
    fingerprints: [Fingerprint; if COMPARE { 8 } else { 0 }],
}

impl<'a> Index<'a> {
    fn new(query: &'a [u8], count: usize, width: usize) -> Self {
        let mut seeds = [Seed::default(); 8];
        let mut masks = [[0; 16]; 3];
        // The tail is a nibble; unused slots can never match.
        let unused = Fingerprint { head: u8x16::ZERO, tail: u8x16::MAX, mask: u8x16::ZERO };
        let mut fingerprints = [unused; if COMPARE { 8 } else { 0 }];
        // Give spare bytes to the last seeds: an odd final seed has no
        // neighbour to filter it, so make it as selective as possible.
        let short = count - query.len() % count;
        let mut offset = 0;
        for (s, seed) in seeds.iter_mut().take(count).enumerate() {
            let end = offset + width + usize::from(s >= short);
            let bytes = &query[offset..end];
            *seed = Seed { offset, bytes };
            offset = end;
            if COMPARE {
                let tail = &bytes[4..bytes.len().min(6)];
                let shift = 2 * (2 - tail.len());
                fingerprints[s] = Fingerprint {
                    head: u8x16::splat(key(&bytes[..4]) as u8),
                    tail: u8x16::splat((key(tail) << shift) as u8),
                    mask: u8x16::splat(15 << shift),
                };
                continue;
            }
            // Intersect three dinucleotide lookups per start. A four- or
            // five-byte seed accepts every completion of the last key,
            // including padding at the end of a tile.
            for (table, pos) in masks.iter_mut().zip([0, 2, 4]) {
                let pair = &bytes[pos..bytes.len().min(pos + 2)];
                let span = 16 >> (2 * pair.len());
                let first = key(pair) * span;
                for bits in &mut table[first..first + span] {
                    *bits |= 1 << s;
                }
            }
        }
        Self { seeds, masks: masks.map(u8x16::from_array), fingerprints }
    }

    #[inline]
    fn candidates(&self, [a, b, c]: [u8x16; 3], count: usize) -> u8x16 {
        if !COMPARE {
            let [x, y, z] = self.masks;
            return x.shuffle(a) & y.shuffle(b) & z.shuffle(c);
        }
        let head = (a << 4u32) | b;
        let bit = |i: usize| {
            let Fingerprint { head: h, tail, mask } = self.fingerprints[i];
            head.simd_eq(h) & (c & mask).simd_eq(tail) & u8x16::splat(1 << i)
        };
        let lo = bit(0) | bit(1) | bit(2) | bit(3);
        if count <= 4 { lo } else { lo | bit(4) | bit(5) | bit(6) | bit(7) }
    }

    // Partition k+1 seeds into pairs and at most one singleton. If every
    // pair costs at least two edits, the singleton must exist and be exact.
    // Otherwise some pair has an exact seed and a partner within one edit.
    fn supports(&self, s: usize, text: &[u8], j: usize, after: usize) -> bool {
        let seed = self.seeds[s].bytes;
        if text.get(j..after) != Some(seed) { return false; }
        let peer = self.seeds[s ^ 1].bytes;
        peer.is_empty() || supports_peer(s, peer, text, j..after)
    }
}

pub(super) fn ranges<const N: usize>(
    queries: [&[u8]; N], target: &[u8], k: usize, verify: &mut Verify<'_>,
) {
    let n = queries[0].len();
    let count = k + 1;
    let width = n / count;
    let indexes = queries.map(|q| Index::new(q, count, width));
    // Bound work on frequent seeds and projection collisions locally. Each
    // tile owns ends in (base, end] and includes all their possible starts.
    const TILE: usize = 64 * 1024;
    for base in (0..target.len()).step_by(TILE) {
        let end = target.len().min(base + TILE);
        let mut pending = [Pending::new(base); N];
        let mut pos = base.saturating_sub(n + k - 1);
        // Charge a small burst per query, then a minimum advance for
        // each fingerprint. Don't let a long sparse prefix buy unlimited
        // work in a repeat. The other query can keep using its seed mask.
        let mut paid_until = [0; N];
        let mut active = [true; N];
        'blocks: while pos + width <= end {
            let mut padded = [0; BLOCK];
            let rest = &target[pos..end];
            let block = rest.first_chunk().unwrap_or_else(|| {
                padded[..rest.len()].copy_from_slice(rest);
                &padded
            });
            let pairs = [0, 2, 4].map(|pos| keys(block, pos));
            for (i, index) in indexes.iter().enumerate() {
                let lanes = index.candidates(pairs, count);
                let mut bits = u128::from_le_bytes(lanes.to_array());
                if bits == 0 || !active[i] { continue; }
                while bits != 0 {
                    let bit = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let j = pos + bit / 8;
                    let s = bit % 8;
                    if paid_until[i] > j + 256 {
                        active[i] = false;
                        if !active.contains(&true) { break 'blocks; }
                        break;
                    }
                    paid_until[i] = paid_until[i].max(j) + 16;
                    let seed = index.seeds[s];
                    let after = j + seed.bytes.len();
                    if !index.supports(s, &target[..end], j, after) { continue; }
                    let (lo, hi) = super::end_bounds(j..after, n - seed.offset, k, end);
                    if !pending[i].push(j, lo, hi, &mut |a, b| verify(i, a, b)) { return; }
                }
            }
            pos += LANES;
        }
        for (i, ranges) in pending.iter().enumerate() {
            if !ranges.finish(active[i], end, &mut |a, b| verify(i, a, b)) { return; }
        }
    }
}
