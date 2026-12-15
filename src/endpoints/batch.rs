//! Shared seed probes for many equal-width queries.

mod anchors;
mod neighborhood;
mod triads;

pub(crate) use anchors::AnchorLayout;
use super::packed::{digit, key, one_edit};
use crate::Error;
use neighborhood::Neighborhood;
use rust_edlib::{EqualityPair, ShortInfixBatch};
use std::ops::ControlFlow::{self, Continue};

/// Reusable infix search for equal-length byte strings of length 1 through 64.
/// Queries keep their input indices, including duplicates. A batch can be
/// shared across workers searching different targets.
pub struct InfixBatch<'a> {
    index: Index<Vec<&'a [u8]>>,
}

// Only exact probes need access to the searcher's oriented queries. Keep a
// flat copy for them to avoid self-references and remapping lanes per probe.
pub(crate) struct BatchIndex(Index<Vec<u8>>);

struct Index<Q> {
    profiles: ShortInfixBatch,
    filter: Option<Filter<Q>>,
    tiles: Tiles,
    count: usize,
    n: usize,
    k: usize,
}

enum Filter<Q> {
    Exact(Seeds<Q>),
    Neighborhood(Neighborhood),
    Triads(triads::Triads),
    Ambiguous(anchors::Anchors),
}

const MAX_TILE: usize = 4096;
const MAX_WINDOWS: usize = 512;

struct Tiles {
    bytes: usize,
    capacity: usize,
}

impl Tiles {
    fn new(mut expected: usize) -> Self {
        // Leave fourfold headroom for skew. Shorter tiles localize the
        // dense fallback once the fixed scratch budget would be exceeded.
        let mut bytes = MAX_TILE;
        while expected > MAX_WINDOWS / 4 && bytes > 512 {
            bytes /= 2;
            expected = expected.div_ceil(2);
        }
        let capacity = (4 * expected).clamp(128, MAX_WINDOWS).next_power_of_two();
        Self { bytes, capacity }
    }
}

// Sort by (lane, first, last). Even a full tile plus the maximum 127
// bytes of left context fits in u16, so 512 predictions take just 4 KiB.
#[derive(Clone, Copy, Default, Eq, Ord, PartialEq, PartialOrd)]
struct Window {
    id: u32,
    lo: u16,
    hi: u16,
}

struct Candidates<'a> {
    slots: &'a mut [Window],
    used: usize,
    work: usize,
    groups: usize,
    cost: usize,
    n: usize,
    k: usize,
    first: usize,
    last: usize,
}

fn packed_groups(count: usize, n: usize) -> usize {
    count.div_ceil(if n <= 32 { 16 } else { 8 })
}

impl Candidates<'_> {
    // One chain probe costs roughly one packed group column. Give a burst
    // one word of headroom, then tolerate four times the expected density
    // (as in Tiles). Don't spend a long tile's entire budget on a repeat
    // at its start. Check accumulated verifier costs at the next probe.
    #[inline]
    fn probe(&mut self, pos: usize) -> Option<()> {
        self.probe_chain((4 * pos + 64).min(self.last))
    }

    #[inline]
    fn probe_chain(&mut self, columns: usize) -> Option<()> {
        self.work += 1;
        (self.work <= self.groups * columns).then_some(())
    }

    #[inline]
    fn predict(&mut self, id: u32, start: usize, offset: usize, end: usize) -> Option<()> {
        let (lo, hi) = super::end_bounds(start..end, self.n - offset, self.k, self.last);
        let lo = lo.max(self.first);
        if lo <= hi {
            self.work += self.cost;
            *self.slots.get_mut(self.used)? = Window {
                id,
                lo: lo as u16,
                hi: hi as u16,
            };
            self.used += 1;
        }
        Some(())
    }
}

trait QueryBytes {
    fn query(&self, id: usize, n: usize) -> &[u8];
}

impl QueryBytes for Vec<&[u8]> {
    fn query(&self, id: usize, _: usize) -> &[u8] {
        self[id]
    }
}

impl QueryBytes for Vec<u8> {
    fn query(&self, id: usize, n: usize) -> &[u8] {
        let start = id * n;
        &self[start..start + n]
    }
}

impl<'a> InfixBatch<'a> {
    /// Prepare the queries with inclusive edit bound `k`. Returns `None` for
    /// an empty batch, unequal lengths, lengths outside `1..=64`, or if
    /// the query masks cannot be allocated.
    pub fn new(queries: &[&'a [u8]], k: usize) -> Option<Self> {
        let index = Index::new(queries, k, &[], true, || queries.to_vec())?;
        Some(Self { index })
    }

    /// Visit `(query_index, end, score)` for every qualifying exclusive target
    /// end, with the same minimum suffix scores as [`crate::infix_endpoints_at_most`].
    /// Ends strictly increase per query; streams may interleave. Returning
    /// `ControlFlow::Break(())` stops the entire search.
    ///
    /// # Errors
    /// Returns [`Error::InputTooLong`] if the search dimensions cannot be accommodated.
    pub fn endpoints(
        &self,
        target: &[u8],
        visit: impl FnMut(usize, usize, usize) -> ControlFlow<()>,
    ) -> Result<ControlFlow<()>, Error> {
        self.index.endpoints(target, visit)
    }
}

impl BatchIndex {
    pub(crate) fn new(
        queries: &[&[u8]], k: usize, pairs: &[EqualityPair], allow_seeds: bool,
    ) -> Option<Self> {
        Index::new(queries, k, pairs, allow_seeds, || queries.concat()).map(Self)
    }

    pub(crate) fn index_ambiguity(
        &mut self, queries: &[&[u8]], layout: AnchorLayout, mask: &[u8; 256], remaining: &mut usize,
    ) {
        if let Some(anchors) = anchors::Anchors::new(queries, layout, mask, remaining) {
            self.0.tiles = Tiles::new(anchors.estimated_windows(MAX_TILE));
            self.0.filter = Some(Filter::Ambiguous(anchors));
        }
    }

    pub(crate) fn has_seeds(&self) -> bool {
        self.0.filter.is_some()
    }

    pub(crate) fn profiles(&self) -> &ShortInfixBatch {
        &self.0.profiles
    }

    pub(crate) fn endpoints(
        &self,
        target: &[u8],
        visit: impl FnMut(usize, usize, usize) -> ControlFlow<()>,
    ) -> Result<ControlFlow<()>, Error> {
        self.0.endpoints(target, visit)
    }
}

impl<Q: QueryBytes> Index<Q> {
    fn new(
        queries: &[&[u8]], k: usize, pairs: &[EqualityPair], allow_seeds: bool, store: impl FnOnce() -> Q,
    ) -> Option<Self> {
        let profiles = ShortInfixBatch::with_equalities(queries, pairs)?;
        let n = queries[0].len();
        let k = k.min(n);
        let (filter, expected) = if !allow_seeds {
            (None, 0)
        } else if let Some(index) = Neighborhood::new(queries, n, k) {
            let expected = index.estimated_windows(MAX_TILE);
            (Some(Filter::Neighborhood(index)), expected)
        } else if let Some(index) = triads::Triads::new(queries, n, k) {
            let expected = index.estimated_windows(MAX_TILE);
            (Some(Filter::Triads(index)), expected)
        } else if let Some(seeds) = Seeds::new(queries, n, k, store) {
            // Each seed contributes one probe per phase. Sampling every
            // stride cancels those extra entries. Budget one prediction per
            // eight fingerprint hits after the anchored neighbor check.
            let probes = queries.len() * (k + 1);
            let expected = probes.saturating_mul(MAX_TILE).div_ceil(8 * seeds.heads.len());
            (Some(Filter::Exact(seeds)), expected)
        } else {
            (None, 0)
        };
        Some(Self {
            profiles,
            filter,
            tiles: Tiles::new(expected),
            count: queries.len(),
            n,
            k,
        })
    }

    fn endpoints(
        &self,
        target: &[u8],
        mut visit: impl FnMut(usize, usize, usize) -> ControlFlow<()>,
    ) -> Result<ControlFlow<()>, Error> {
        let (n, k) = (self.n, self.k);
        if target.len() < n - k {
            return Ok(Continue(()));
        }
        let Some(filter) = &self.filter else {
            return self.profiles.endpoints_at_most(target, k, visit).map_err(Error::from_edlib);
        };

        // Own ends (base, end]. Even the first of these can consume n+k
        // bytes. Decide whether to use lanes *before* emitting from a tile,
        // so a repeat never forces a replay or a per-query progress array.
        // For short exact keys we can report a confirmed end directly.
        // Leave room for a hit at every position of a single rolling scan.
        let bytes = if k == 0 && n <= 8 { self.tiles.capacity } else { self.tiles.bytes };
        let slots: &mut [Window] = match self.tiles.capacity {
            128 => &mut [Window::default(); 128],
            256 => &mut [Window::default(); 256],
            _ => &mut [Window::default(); MAX_WINDOWS],
        };
        for base in (0..target.len()).step_by(bytes) {
            let origin = (base + 1).saturating_sub(n + k);
            let tile = &target[origin..target.len().min(base + bytes)];
            let first = (base + 1 - origin).max(n - k);
            let mut out = Candidates {
                slots,
                used: 0,
                work: 0,
                // ShortInfixBatch packs 16 u32 or 8 u64 lanes per group.
                // More groups than slots cannot buy any more predictions.
                groups: packed_groups(self.count, n).min(MAX_WINDOWS),
                // A verifier reads n+k history and up to 2k drift. In probe
                // units allow two for setup and one per four scalar columns.
                cost: if k == 0 { 0 } else { 2 + (n + 3 * k).div_ceil(4) },
                n,
                k,
                first,
                last: tile.len(),
            };
            let complete = match filter {
                Filter::Exact(seeds) => seeds.collect(tile, &mut out),
                Filter::Ambiguous(index) => index.collect(tile, &mut out),
                Filter::Triads(index) => index.collect(tile, &mut out),
                Filter::Neighborhood(index) => index.collect(tile, &mut out),
            };
            if complete.is_none() {
                // A failed first tile says nothing about a sparse tail.
                // Only skip later probes if the same tile repeats to EOF.
                if base == 0 && target[tile.len()..] == target[..target.len() - tile.len()] {
                    return self.profiles.endpoints_at_most(target, k, visit).map_err(Error::from_edlib);
                }
                let flow = self.profiles.endpoints_at_most(tile, k, |i, end, score| {
                    if end < first {
                        Continue(())
                    } else {
                        visit(i, origin + end, score)
                    }
                }).map_err(Error::from_edlib)?;
                if flow.is_break() {
                    return Ok(flow);
                }
                continue;
            }

            let ranges = &mut out.slots[..out.used];
            if k == 0 {
                // One anchor per lane, already checked through both flanks.
                // Strided probes visit shifts in descending order, hence
                // starts in ascending order, exactly once per occurrence.
                for w in ranges {
                    let flow = visit(w.id as usize, origin + usize::from(w.lo), 0);
                    if flow.is_break() {
                        return Ok(flow);
                    }
                }
                continue;
            }
            // Different seeds predict ends out of order. Group by query and
            // merge whenever the next verifier would rescan the same history.
            ranges.sort_unstable();
            let mut ranges = ranges
                .iter()
                .map(|w| (w.id as usize, usize::from(w.lo), usize::from(w.hi)))
                .peekable();
            while let Some((i, lo, mut hi)) = ranges.next() {
                while let Some((_, _, last)) = ranges.next_if(|&(id, next, _)| id == i && next <= hi + n + k)
                {
                    hi = hi.max(last);
                }
                let start = lo.saturating_sub(n + k);
                let flow = self
                    .profiles
                    .query_endpoints_at_most(i, &tile[start..hi], k, |end, score| {
                        if start + end < lo {
                            Continue(())
                        } else {
                            visit(i, origin + start + end, score)
                        }
                    }).map_err(Error::from_edlib)?;
                if flow.is_break() {
                    return Ok(flow);
                }
            }
        }
        Ok(Continue(()))
    }
}

// Keep each collision chain self-contained. The two end words cover every
// byte of a 5..=8 byte seed, often rejecting a probe without touching its query.
struct Probe {
    next: u32,
    id: u32,
    first: [u8; 4],
    last: [u8; 4],
    from: u8,
    to: u8,
    neighbour: u8,
    shift: u8,
}

struct Seeds<Q> {
    queries: Q,
    probes: Vec<Probe>,
    heads: Vec<u32>,
    width: usize,
    stride: usize,
}

#[inline]
fn roll(word: usize, b: u8, mask: usize) -> usize {
    ((word << 2) | digit(b)) & mask
}

#[inline]
fn rolling_keys(tile: &[u8], width: usize, mask: usize) -> impl Iterator<Item = usize> + '_ {
    let (first, rest) = tile.split_at(width - 1);
    let mut word = key(first);
    rest.iter().map(move |&b| {
        word = roll(word, b, mask);
        word
    })
}

// The strided scan needs a fresh eight-digit key at every probe. Pack four
// digits per multiply: shift the fields at bits 0,8,16,24 by 30,20,10,0
// respectively. All other products fall outside the high byte.
#[inline]
fn key4(bytes: [u8; 4]) -> usize {
    let digits = (u32::from_le_bytes(bytes) >> 1) & 0x0303_0303;
    let gather = (1 << 30) | (1 << 20) | (1 << 10) | 1;
    (digits.wrapping_mul(gather) >> 24) as usize
}

impl<Q: QueryBytes> Seeds<Q> {
    fn new(queries: &[&[u8]], n: usize, k: usize, store: impl FnOnce() -> Q) -> Option<Self> {
        let count = k + 1;
        let share = n / count;
        if share < 5 {
            return None;
        }
        let width = share.min(8);
        let stride = share - width + 1;
        // Links are one-based. Use dense lanes if the index would not fit.
        let slots = queries.len().checked_mul(count * stride)?;
        u32::try_from(slots).ok()?;
        // A link can fit in u32 while the table exceeds isize::MAX bytes
        // on 32-bit targets. The dense profiles already suffice on their own.
        let mut probes = Vec::new();
        probes.try_reserve_exact(slots).ok()?;
        let mut heads = vec![0; 1 << (2 * width)];
        let cut = |i: usize| i * share + i.min(n % count);
        for (id, query) in queries.iter().enumerate() {
            for i in 0..count {
                let from = cut(i);
                let to = cut(i + 1);
                let neighbour = if i.is_multiple_of(2) {
                    cut((i + 2).min(count))
                } else {
                    cut(i - 1)
                };
                let seed = &query[from..to];
                // At least one key of any intact seed starts on a sampled
                // position, regardless of its phase in the current tile.
                for shift in 0..stride {
                    let hash = key(&seed[shift..shift + width]);
                    probes.push(Probe {
                        next: heads[hash],
                        id: id as u32,
                        first: *seed.first_chunk().unwrap(),
                        last: *seed.last_chunk().unwrap(),
                        from: from as u8,
                        to: to as u8,
                        neighbour: neighbour as u8,
                        shift: shift as u8,
                    });
                    heads[hash] = probes.len() as u32;
                }
            }
        }
        Some(Self {
            queries: store(),
            probes,
            heads,
            width,
            stride,
        })
    }

    // Return None to discard this tile's predictions and use dense lanes.
    fn collect(&self, tile: &[u8], out: &mut Candidates<'_>) -> Option<()> {
        let mut probe = |pos: usize, mut link: u32| {
            while link != 0 {
                out.probe(pos)?;
                let p = &self.probes[(link - 1) as usize];
                link = p.next;
                let Some(j) = pos.checked_sub(usize::from(p.shift)) else {
                    continue;
                };
                let (from, to) = (usize::from(p.from), usize::from(p.to));
                let after = j + to - from;
                let Some(seed) = tile.get(j..after) else { continue };
                if seed.last_chunk() != Some(&p.last) || seed.first_chunk() != Some(&p.first) {
                    continue;
                }
                let query = self.queries.query(p.id as usize, out.n);
                if seed.len() > 8 && seed[4..seed.len() - 4] != query[from + 4..to - 4] {
                    continue;
                }

                // Pair adjacent disjoint seeds. At 2r-1 edits one of r
                // pairs has <=1 edit, leaving an intact seed and a neighbour
                // within one anchored edit. At 2r edits the same holds or
                // the unpaired last seed (neighbour == to) is intact.
                let neighbour = usize::from(p.neighbour);
                if neighbour > to && !one_edit::<false>(&query[to..neighbour], &tile[after..]) {
                    continue;
                }
                if neighbour < from && !one_edit::<true>(&query[neighbour..from], &tile[..j]) {
                    continue;
                }
                out.predict(p.id, j, from, after)?;
            }
            Some(())
        };
        // Choose the key update once per tile. Most buckets are empty;
        // keep those positions out of the collision and verification loop.
        if self.stride == 1 {
            for (pos, hash) in rolling_keys(tile, self.width, self.heads.len() - 1).enumerate() {
                let link = self.heads[hash];
                if link != 0 { probe(pos, link)?; }
            }
        } else {
            for (pos, bytes) in tile.windows(8).enumerate().step_by(self.stride) {
                let hash = (key4(*bytes.first_chunk().unwrap()) << 8) | key4(*bytes.last_chunk().unwrap());
                let link = self.heads[hash];
                if link != 0 { probe(pos, link)?; }
            }
        }
        Some(())
    }
}
