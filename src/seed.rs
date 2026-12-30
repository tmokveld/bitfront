//! Find every occurrence of each disjoint query seed, in order per seed.
//! The caller decides which edits can disrupt seeds and how far they drift.

pub(crate) const MAX_SEEDS: usize = 256;
// One KiB of candidate storage. Denser or wider hits use the exact backend.
pub(crate) const MAX_REGIONS: usize = 64;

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
        &mut self, query: &[u8], target: &[u8], count: usize, drift: i32, max_span: i32, hits_left: usize,
    ) -> Scan<'_> {
        self.indexed(&Index::<LEN>::new(query, count), target, drift, max_span, hits_left, |_| true)
    }

    // The index may cover only the mandatory part of the query.
    // An exact middle can stop the scan only after the caller confirms
    // that its free flanks are legal at this placement.
    pub(crate) fn indexed<const LEN: usize>(
        &mut self, index: &Index<'_, LEN>, target: &[u8], drift: i32, max_span: i32,
        mut hits_left: usize, mut accept: impl FnMut(usize) -> bool,
    ) -> Scan<'_> {
        let query = index.query;
        let delta = target.len() as i32 - query.len() as i32;
        let last = delta.saturating_add(drift);
        let mut len = 0;
        let mut checked_prefix = false;
        let mut exact = None;
        let complete = index.scan(target, |_, seed, j| {
            let q = seed.start;
            // Occurrences are ordered for each seed. Verify the first
            // prefix once; don't rescan long common prefixes on repeats.
            if q == 0 && !checked_prefix {
                checked_prefix = true;
                if target[j + LEN..].starts_with(&query[LEN..]) && accept(j + query.len()) {
                    exact = Some(j + query.len());
                    return false;
                }
            }
            let k = j as i32 - q as i32;
            if k < -drift || k > last { return true; }
            // Many occurrences can merge into very few regions. Charge
            // them before insertion, not just when verifying the windows.
            if hits_left == 0 { return false; }
            hits_left -= 1;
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

const WORD: usize = size_of::<u64>();

// Eight-byte partitions sometimes break up a constant nine-byte seed
// that would otherwise trigger a burst of verifications in repetitive text.
pub(crate) fn prefer_nine(query: &[u8], count: usize) -> bool {
    let seeds = query.as_chunks::<9>().0;
    seeds.len() >= count && !seeds[..count].iter().any(|s| s[1..] == s[..8])
}

// The query index is independent of the target and its tile boundaries.
// Short queries need only a few links, even with a large bucket table.
pub(crate) struct Index<
    'a, const LEN: usize, const KEY: usize = WORD, const BUCKETS: usize = 1024,
    const LINKS: usize = { MAX_SEEDS * WORD },
> {
    pub(crate) query: &'a [u8],
    longer: usize,
    heads: [u16; BUCKETS],
    next: [u16; LINKS],
}

impl<'a, const LEN: usize, const KEY: usize, const BUCKETS: usize, const LINKS: usize>
    Index<'a, LEN, KEY, BUCKETS, LINKS>
{
    // Index all phases so at least one key in every intact seed lands
    // on a probe. A nine-byte seed permits four phases of a six-byte key.
    fn stride() -> usize { (LEN - KEY + 1).min(WORD) }

    // For short, common seeds distribute the spare bytes to the first
    // seeds. Every phase still fits in the shortest one. In particular,
    // 23 bytes at k=3 give 6+6+6+5 rather than four truncated seeds.
    pub(crate) fn bounds(&self, seed: usize) -> std::ops::Range<usize> {
        let start = seed * LEN;
        if LEN >= WORD { return start..start + LEN; }
        let start = start + seed.min(self.longer);
        start..start + LEN + usize::from(seed < self.longer)
    }

    fn bucket(bytes: &[u8]) -> usize {
        const { assert!(BUCKETS.is_power_of_two() && BUCKETS > 1 && matches!(KEY, 4 | 6 | WORD)); }
        let word = if KEY == WORD {
            u64::from_le_bytes(*bytes.first_chunk().unwrap())
        } else if KEY == 4 {
            u64::from(u32::from_le_bytes(*bytes.first_chunk().unwrap()))
        } else {
            // The last key can end exactly at the end of the target.
            let lo = u32::from_le_bytes(*bytes.first_chunk().unwrap());
            let hi = u16::from_le_bytes(*bytes[4..].first_chunk().unwrap());
            u64::from(lo) | (u64::from(hi) << 32)
        };
        (word.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> (64 - BUCKETS.ilog2())) as usize
    }

    #[inline]
    pub(crate) fn new(query: &'a [u8], count: usize) -> Self {
        // Zero terminates a chain, so the last one-based link must fit too.
        const { assert!(LINKS <= u16::MAX as usize); }
        let stride = Self::stride();
        debug_assert!(count * stride <= LINKS);
        let longer = if LEN < WORD { (query.len() - LEN * count).min(count) } else { 0 };
        let mut index = Self { query, longer, heads: [0; BUCKETS], next: [0; LINKS] };
        for i in 0..count {
            let seed = &query[index.bounds(i)];
            for phase in 0..stride {
                let head = &mut index.heads[Self::bucket(&seed[phase..])];
                let id = i * stride + phase;
                index.next[id] = *head;
                *head = (id + 1) as u16;
            }
        }
        index
    }

    // For a given seed each chain visits phases in reverse insertion order,
    // hence starts (probe - phase) in increasing order. Advancing by stride
    // puts every next start past that entire group, even across buckets.
    // Return false on early termination, including excessive hash collisions.
    // Only a complete scan can exclude placements elsewhere in the target.
    pub(crate) fn scan(
        &self, target: &[u8], mut visit: impl FnMut(usize, std::ops::Range<usize>, usize) -> bool,
    ) -> bool {
        let stride = Self::stride();
        let mut work = target.len();
        for (i, key) in target.windows(KEY).step_by(stride).enumerate() {
            let mut link = self.heads[Self::bucket(key)];
            while link != 0 {
                if work == 0 { return false; }
                work -= 1;
                let id = link as usize - 1;
                link = self.next[id];
                let q = self.bounds(id / stride);
                let Some(j) = (i * stride).checked_sub(id % stride) else { continue };
                if target.get(j..j + q.len()) == Some(&self.query[q.clone()]) && !visit(id / stride, q, j) {
                    return false;
                }
            }
        }
        true
    }
}

#[test]
fn a_declined_exact_middle_keeps_all_its_seed_hits() {
    let q: Vec<u8> = (0..32).collect();
    let mut t = [255; 200];
    for start in [7, 120] { t[start..start + q.len()].copy_from_slice(&q); }
    let index = Index::<16>::new(&q, 2);
    let mut regions = Regions::default();
    let mut attempts = Vec::new();
    let scan = regions.indexed(&index, &t, 1, 8, 4, |end| {
        attempts.push(end);
        false
    });
    assert_eq!(attempts, [39]);
    let Scan::Complete(hits) = scan else { panic!("both copies fit") };
    assert_eq!(hits.len(), 2);
    for (hit, k) in hits.iter().zip([7, 120]) {
        assert_eq!((hit.diagonal(), hit.support()), (k, 2));
    }
    assert!(matches!(regions.indexed(&index, &t, 1, 8, 0, |_| false), Scan::Incomplete));
    assert!(matches!(regions.indexed(&index, &t, 1, 8, 0, |_| true), Scan::Exact(39)));
}
