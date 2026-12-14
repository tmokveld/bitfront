//! Scan disjoint short seeds at sixteen consecutive target starts at a time.

use super::{MIN_INDEX, Pending};
use crate::wavefront::matching_words;

type Verify<'a> = dyn FnMut(usize, usize, usize) -> bool + 'a;

// Three or four seeds per query, each 5..=8 bytes. Longer seeds already
// get a wide stride from the hash index; shorter ones admit too many hits.
pub(super) fn eligible(n: usize, m: usize, k: usize) -> bool {
    m >= MIN_INDEX && matches!((k, n), (2, 15..=23) | (3, 20..=31))
}

pub(super) fn ranges<const N: usize>(
    queries: [&[u8]; N], target: &[u8], k: usize, verify: &mut Verify<'_>,
) {
    match (N, k) {
        (1, 2) => scan::<3, 3>(&queries, target, verify),
        (1, 3) => scan::<4, 4>(&queries, target, verify),
        (2, 2) => scan::<6, 3>(&queries, target, verify),
        (2, 3) => scan::<8, 4>(&queries, target, verify),
        _ => unreachable!(),
    }
}

// This projection distinguishes A/C/G/T. For arbitrary bytes it is just
// a fingerprint: confirm the entire seed before consulting its neighbour.
#[inline(always)]
fn pack(s: &[u8]) -> u8 {
    ((s[0] & 6) >> 1) | ((s[1] & 6) << 1) | ((s[2] & 6) << 3) | ((s[3] & 6) << 5)
}

#[derive(Clone, Copy)]
struct Key {
    head: u8,
    tail: u8,
    mask: u8,
}

impl Key {
    fn new(bytes: &[u8]) -> Self {
        let mut tail = [0; 4];
        tail[..bytes.len() - 4].copy_from_slice(&bytes[4..]);
        Self { head: pack(bytes), tail: pack(&tail), mask: 255 >> (2 * (8 - bytes.len())) }
    }
}

const LANES: usize = 16;
const BLOCK: usize = LANES + 8 - 1;

// Fixed-width loops keep the loads, shifts and equality masks vectorizable
// without platform intrinsics. Spell out the eight constant bit positions:
// a nested seed loop inhibits vectorization for some seed counts.
#[inline(always)]
fn candidates<const S: usize>(block: &[u8; BLOCK], keys: &[Key; S]) -> [u8; LANES] {
    let mut lanes = [0; LANES];
    for i in 0..LANES {
        let head = pack(&block[i..]);
        let tail = pack(&block[i + 4..]);
        let bit = |s: usize| {
            let Some(key) = keys.get(s) else { return 0 };
            let hit = (head == key.head) & (tail & key.mask == key.tail);
            u8::from(hit) << s
        };
        lanes[i] = bit(0) | bit(1) | bit(2) | bit(3) | bit(4) | bit(5) | bit(6) | bit(7);
    }
    lanes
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

#[derive(Clone, Copy)]
struct Seed<'a> {
    offset: usize,
    bytes: &'a [u8],
}

fn scan<const S: usize, const COUNT: usize>(queries: &[&[u8]], target: &[u8], verify: &mut Verify<'_>) {
    let n = queries[0].len();
    let k = COUNT - 1;
    let width = n / COUNT;
    let extra = n % COUNT;
    let seeds: [Seed<'_>; S] = std::array::from_fn(|s| {
        let i = s % COUNT;
        let offset = i * width + i.min(extra);
        let len = width + usize::from(i < extra);
        Seed { offset, bytes: &queries[s / COUNT][offset..offset + len] }
    });
    let keys = seeds.map(|seed| Key::new(seed.bytes));
    // Bound work on frequent seeds and projection collisions locally. Each
    // tile owns ends in (base, end] and includes all their possible starts.
    const TILE: usize = 64 * 1024;
    for base in (0..target.len()).step_by(TILE) {
        let end = target.len().min(base + TILE);
        let mut pending = [Pending::new(base); 2];
        let mut pos = base.saturating_sub(n + k - 1);
        // Charge a small burst per query, then a minimum advance for
        // each fingerprint. Don't let a long sparse prefix buy unlimited
        // work in a repeat. The other query can keep using its seed mask.
        let mut paid_until = [0; 2];
        let query_bits = (u128::MAX / 255) * ((1 << COUNT) - 1);
        let mut active = (u128::MAX / 255) * ((1 << S) - 1);
        'blocks: while pos + width <= end {
            let mut padded = [0; BLOCK];
            let rest = &target[pos..end];
            let block = rest.first_chunk().unwrap_or_else(|| {
                padded[..rest.len()].copy_from_slice(rest);
                &padded
            });
            let lanes = candidates(block, &keys);
            let mut bits = u128::from_le_bytes(lanes) & active;
            while bits != 0 {
                let bit = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                let j = pos + bit / 8;
                let s = bit % 8;
                let i = s / COUNT;
                if paid_until[i] > j + 256 {
                    active &= !(query_bits << (i * COUNT));
                    if active == 0 { break 'blocks; }
                    bits &= active;
                    continue;
                }
                paid_until[i] = paid_until[i].max(j) + 16;
                let seed = seeds[s];
                let after = j + seed.bytes.len();
                if target[..end].get(j..after) != Some(seed.bytes) { continue; }
                // Three edits cannot damage both halves twice. In the
                // half with at most one edit, an intact seed must have
                // a partner within one anchored edit, including indels.
                if COUNT == 4 {
                    let neighbour = seeds[s ^ 1].bytes;
                    let feasible = if s.is_multiple_of(2) {
                        one_edit::<false>(neighbour, &target[after..end])
                    } else {
                        one_edit::<true>(neighbour, &target[..j])
                    };
                    if !feasible { continue; }
                }
                let center = j + n - seed.offset;
                let lo = center.saturating_sub(k).max(after);
                let hi = (center + k).min(end);
                if !pending[i].push(j, lo, hi, &mut |a, b| verify(i, a, b)) { return; }
            }
            pos += LANES;
        }
        for (i, ranges) in pending.iter().enumerate().take(queries.len()) {
            let complete = active & (query_bits << (i * COUNT)) != 0;
            if !ranges.finish(complete, end, &mut |a, b| verify(i, a, b)) { return; }
        }
    }
}
