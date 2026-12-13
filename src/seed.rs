//! Find every occurrence of each disjoint query seed, in order per seed.
//! The caller decides which edits can disrupt seeds and how far they drift.

pub(crate) const MAX_SEEDS: usize = 256;
// One KiB of candidate storage. Denser or wider hits use the exact backend.
const MAX_REGIONS: usize = 64;

// Keep the *unexpanded* range of seed diagonals. A better score in one
// region can shrink the drift allowance for the others without a rescan.
#[derive(Clone, Copy, Default)]
pub(crate) struct Region {
    lo: i32,
    hi: i32,
    seeds: u64,
}

impl Region {
    pub(crate) fn support(self) -> usize {
        self.seeds.count_ones() as usize
    }

    // Affine indexes at most one mask's worth of seeds. Unit cost may
    // index more: ignore the untracked seeds in this lower bound only.
    pub(crate) fn missing(self, count: usize) -> usize {
        count.min(u64::BITS as usize) - self.support()
    }

    pub(crate) fn diagonal(self) -> i32 {
        self.lo
    }

    // A valid path has a nonnegative start and an end <= delta. Recheck
    // after tightening the budget: otherwise a clip can have no legal root.
    pub(crate) fn clip(self, drift: i32, delta: i32) -> Option<(i32, i32)> {
        let (lo, hi) = (self.lo - drift, self.hi.saturating_add(drift));
        (lo <= delta && hi >= 0).then_some((lo, hi))
    }
}

pub(crate) enum Scan<'a> {
    Exact(usize),
    Complete(&'a [Region]),
    Incomplete,
}

pub(crate) struct Regions {
    items: [Region; MAX_REGIONS],
}

impl Default for Regions {
    fn default() -> Self {
        Self { items: [Region::default(); MAX_REGIONS] }
    }
}

impl Regions {
    // All intact seeds of a qualifying path lie within `drift` of every
    // diagonal it visits. Thus their expanded intervals intersect, and
    // one merged interval covers the whole path, not just its endpoints.
    pub(crate) fn collect<const LEN: usize>(
        &mut self, query: &[u8], target: &[u8], count: usize, drift: i32, max_span: i32,
    ) -> Scan<'_> {
        let delta = target.len() as i32 - query.len() as i32;
        let last = delta.saturating_add(drift);
        let mut len = 0;
        let mut checked_prefix = false;
        let mut exact = None;
        let complete = scan::<LEN>(query, target, count, |q, j| {
            // Occurrences are ordered for each seed. Verify the first
            // prefix once; don't rescan long common prefixes on repeats.
            if q == 0 && !checked_prefix {
                checked_prefix = true;
                if target[j + LEN..].starts_with(&query[LEN..]) {
                    exact = Some(j + query.len());
                    return false;
                }
            }
            let k = j as i32 - q as i32;
            if k < -drift || k > last { return true; }
            let seeds = 1u64.checked_shl((q / LEN) as u32).unwrap_or(0);
            let mut hit = Region { lo: k, hi: k, seeds };
            // Seed order is not diagonal order. Insert from the right
            // (usually the last interval), merging either or both neighbors.
            let margin = 2 * drift;
            let mut left = len;
            while left > 0 && self.items[left - 1].hi >= k - margin { left -= 1; }
            let mut right = left;
            while right < len && self.items[right].lo <= k.saturating_add(margin) {
                let other = self.items[right];
                hit.lo = hit.lo.min(other.lo);
                hit.hi = hit.hi.max(other.hi);
                hit.seeds |= other.seeds;
                right += 1;
            }
            if hit.hi - hit.lo > max_span { return false; }
            if left + 1 != right {
                if left == right && len == MAX_REGIONS { return false; }
                self.items.copy_within(right..len, left + 1);
                len = len + 1 - (right - left);
            }
            self.items[left] = hit;
            true
        });
        if let Some(end) = exact { return Scan::Exact(end); }
        if !complete { return Scan::Incomplete; }
        let items = &mut self.items[..len];
        // Favor a tight incumbent. Every exact match has full support,
        // so the first exact hit is also the earliest one.
        if len > 1 { items.sort_unstable_by_key(|r| (r.seeds.count_zeros(), r.lo)); }
        Scan::Complete(items)
    }
}

// Return false on early termination, including excessive hash collisions.
// Only a complete scan can exclude placements elsewhere in the target.
fn scan<const LEN: usize>(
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
