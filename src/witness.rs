//! Global seed evidence shared by partitioning and the adaptive corridor.
//! Each scan has its own cost horizon. Only a complete scan can prove absence.

use crate::Error;
use std::ops::Range;

pub(crate) const SEED: usize = 8;
pub(crate) const GROUP: usize = 4;

// A closed hull, not a list of occurrences. Only its actual extrema can
// propose cuts. Clipping a hull is safe for exclusion, not for proposing.
pub(crate) struct Seed {
    pub(crate) next: u16, // One-based collision chain; zero terminates it.
    pub(crate) lo: i32,
    pub(crate) hi: i32,
}

// Split any competitor at seed boundaries, charging target-only steps once.
// For s whole seeds and cost <= k, A(j) = j - edits through j seeds rises by
// at most one and ends >= s-k. For each r=0..=s-k-GROUP take the last j with
// A(j)=r. Later values exceed r. Thus these distinct starts leave >= GROUP
// seeds and every subsequent nonempty prefix costs less than its seed count:
// first seed exact, next <= 1, next GROUP-1 together <= GROUP-1.
fn possible(q: &[u8], t: &[u8]) -> Result<bool, Error> {
    // One edit leaves one half of the next seed intact. The second half
    // may have shifted by one. Near the right edge just use exact prefix DP.
    if t.len() >= 9 && q[..4] != t[..4] && q[4..8] != t[3..7]
        && q[4..8] != t[4..8] && q[4..8] != t[5..9] {
        return Ok(false);
    }
    Ok(crate::prefix_distance_at_most(q, t, GROUP - 1)?.is_some())
}

pub(crate) fn bucket(word: &[u8], shift: u32) -> usize {
    let x = u64::from_le_bytes(*word.first_chunk().unwrap());
    (x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> shift) as usize
}

// Bits 1 and 2 distinguish A,C,G,T. Pack adjacent pairs into nibbles,
// then gather the four nibbles into a single 16-bit address. This is only
// a hash: verify literal bytes even when the query looks like DNA.
fn address(word: &[u8]) -> usize {
    let x = u64::from_le_bytes(*word.first_chunk().unwrap()) >> 1;
    let pairs = (x & 0x0003_0003_0003_0003) | ((x >> 6) & 0x000c_000c_000c_000c);
    (pairs.wrapping_mul(0x0001_0010_0100_1000) >> 48) as usize
}

// Every visited diagonal z costs at least |z| + |m-n-z| over a full script.
pub(crate) fn cone(n: usize, m: usize, limit: usize) -> (i32, i32) {
    debug_assert!(limit >= n.abs_diff(m));
    (-(((limit + n - m) / 2) as i32), ((limit + m - n) / 2) as i32)
}

pub(crate) struct Index {
    heads: Vec<u16>,
    rows: Vec<Seed>,
    visits: usize,
}

impl Index {
    fn new(count: usize, buckets: usize, visits: usize) -> Option<Self> {
        debug_assert!(count < u16::MAX as usize && buckets.is_power_of_two());
        let mut heads = Vec::new();
        let buckets = if count >= 4096 { 1 << 16 } else { buckets };
        heads.try_reserve_exact(buckets).ok()?;
        heads.resize(buckets, 0);
        let mut rows = Vec::new();
        rows.try_reserve_exact(count).ok()?;
        Some(Self { heads, rows, visits })
    }

    pub(crate) fn for_prices(strip: usize, visits: usize) -> Option<Self> {
        let count = strip / SEED;
        Self::new(count, 2 * count, visits)
    }

    // Partition proposals use the entire strip envelope. For pricing, index
    // all whole rows, but accept only witnesses inside each row's own cone.
    // The last GROUP-1 rows cannot start a witness. Count collision visits
    // even for them, and never expose an interrupted strip as evidence.
    fn scan<const PRICE: bool>(
        &mut self, q: &[u8], t: &[u8], range: Range<usize>, limit: usize,
    ) -> Result<Option<&[Seed]>, Error> {
        let (lo, hi) = cone(q.len(), t.len(), limit);
        let left = range.start.saturating_add_signed(lo as isize);
        let right = (range.end + hi as usize).min(t.len());
        let quota = self.visits.min((if PRICE { 4 } else { 2 }) * (right - left));
        let mut work = quota;
        let count = range.len() / SEED - if PRICE { 0 } else { GROUP - 1 };
        let shift = 64 - self.heads.len().ilog2();
        // Sampling only chooses the hash, never the comparison alphabet.
        let direct = shift == 48 && q[range.clone()].iter().take(64)
            .all(|v| matches!(v, b'A' | b'C' | b'G' | b'T'));
        let hash = |word: &[u8]| if direct { address(word) } else { bucket(word, shift) };
        self.heads.fill(0);
        self.rows.clear();
        for (i, word) in q[range.clone()].chunks_exact(SEED).take(count).enumerate() {
            let head = &mut self.heads[hash(word)];
            self.rows.push(Seed { next: *head, lo: i32::MAX, hi: i32::MIN });
            *head = i as u16 + 1;
        }
        for (offset, word) in t[left..right].windows(SEED).enumerate() {
            let j = left + offset;
            let mut link = self.heads[hash(word)];
            while link != 0 {
                if work == 0 {
                    self.visits -= quota;
                    return Ok(None);
                }
                work -= 1;
                let index = link as usize - 1;
                let seed = &mut self.rows[index];
                link = seed.next;
                let i = range.start + index * SEED;
                let z = j as i32 - i as i32;
                if PRICE && (i + GROUP * SEED > range.end || z < lo || z > hi) { continue; }
                if word != &q[i..i + SEED] || !possible(&q[i + SEED..i + SEED * GROUP], &t[j + SEED..])? {
                    continue;
                }
                seed.lo = seed.lo.min(z);
                seed.hi = seed.hi.max(z);
            }
        }
        self.visits -= quota - work;
        Ok((!PRICE || work != 0).then_some(&self.rows))
    }

    pub(crate) fn prices(
        &mut self, q: &[u8], t: &[u8], range: Range<usize>, limit: usize,
    ) -> Result<Option<&[Seed]>, Error> {
        self.scan::<true>(q, t, range, limit)
    }
}

pub(crate) fn witnesses(q: &[u8], t: &[u8], start: usize, end: usize, budget: usize) -> Option<Vec<Seed>> {
    let count = (end - start) / SEED + 1 - GROUP;
    let mut index = Index::new(count, (4 * count).next_power_of_two(), usize::MAX)?;
    index.scan::<false>(q, t, start..end, budget).ok()??;
    Some(index.rows)
}
