use crate::dispatch::{self, Endpoint, Probe};
use crate::seed::{Index, Region, Regions, Scan};
use crate::wavefront::{self, inline_step, matching_words};
use crate::Error;

// Fixed scratch capacity, independent of the speculative score budget.
const MAX_STARTS: usize = 513;
const SEED: usize = 16;
pub(crate) const MIN_INDEX: usize = 256;
const TILE: usize = 64 * 1024;

// Unlike pairwise location, best-hit search must keep the earliest tied end.
// Each seed window visits diagonals in increasing order at a given score,
// and stream_tile compares (score, end) across windows. A dense scan must
// restart in end order, not through the pairwise locator.
pub(crate) fn best_endpoint(query: &[u8], target: &[u8], k: usize) -> Result<Option<Endpoint>, Error> {
    let (n, m) = (query.len(), target.len());
    if n.saturating_sub(m) > k { return Ok(None); }
    if m >= MIN_INDEX && k < n / SEED
        && k <= dispatch::infix_budget(n.min(m)) && wavefront::coordinates_fit(n, m)
    {
        match stream_tile(&Index::<SEED>::new(query, k + 1), target, k) {
            Probe::Hit(hit) => return Ok(Some(hit)),
            Probe::Exhausted { .. } => return Ok(None),
            Probe::Switch(_) => {}
        }
    }
    crate::endpoints::best_at_most(query, target, k)
}

pub(crate) fn search<T>(
    query: &[u8], target: &[u8], k: usize,
    hit: impl FnOnce(usize, usize) -> Result<Option<T>, Error>,
    myers: impl FnOnce(Option<Endpoint>) -> Result<Option<T>, Error>,
) -> Result<Option<T>, Error> {
    let (n, m) = (query.len(), target.len());
    let gap = n.saturating_sub(m);
    if gap > k { return Ok(None); }
    if n == 0 || m == 0 { return hit(n, 0); }
    // The backend uses linear substring search at zero, even when there
    // are only a few hundred possible starts with long common prefixes.
    if k == 0 { return myers(None); }
    let budget = dispatch::infix_budget(n.min(m));
    let limit = k.min(n).min(budget);
    if gap > limit || !wavefront::coordinates_fit(n, m) { return myers(None); }

    let slack = dispatch::infix_slack(budget).min(MAX_STARTS - 1);
    let result = if m - (n - limit) <= slack {
        window(query, target, limit, 0, true)
    } else if limit == k && k < n / SEED && (n > u64::BITS as usize || m >= MIN_INDEX) {
        streamed(&Index::<SEED>::new(query, k + 1), target, k)?
    } else if n <= u64::BITS as usize {
        // A speculative scan followed by one-word Myers rarely pays off.
        if k > 7 || m < n + 12 { return myers(None); }
        let count = k + 1;
        if m >= MIN_INDEX && n >= 8 * count {
            // The disjoint seeds cover the full cutoff, even when the
            // speculative wavefront budget for a short query is smaller.
            if crate::seed::prefer_nine(query, count) {
                short_stream::<9>(query, target, k)?
            } else {
                short_stream::<8>(query, target, k)?
            }
        } else if m >= MIN_INDEX && k <= 3 && n >= 5 * count {
            // Short seeds occur frequently. Merge their candidate intervals
            // and score each with a single word instead of one wavefront per hit.
            crate::endpoints::best_at_most(query, target, k)?
                .map_or(Probe::Exhausted { through: k }, Probe::Hit)
        } else if n >= 8 * count {
            short_seeds::<8>(query, target, k)
        } else if k <= 3 && n >= 6 * count {
            short_seeds::<6>(query, target, k)
        } else {
            return myers(None);
        }
    } else {
        seeded(query, target, k, limit, slack)
    };
    // A complete but speculative miss can still avoid a dense restart
    // with shorter paired seeds. Leave room for two verification windows
    // (each <= n + 3*k). Five-byte anchors rarely save work in score mode.
    if let Probe::Exhausted { through } = result
        && through < k && n <= m / 4
    {
        return match crate::endpoints::paired_retry(query, target, k)? {
            Probe::Hit(end) => myers(Some(end)),
            Probe::Exhausted { .. } => Ok(None),
            Probe::Switch(_) => myers(None),
        };
    }
    result.finish(k, |end| hit(end.score, end.consumed), |_| myers(None))
}

fn short_stream<const LEN: usize>(query: &[u8], target: &[u8], k: usize) -> Result<Probe<Endpoint>, Error> {
    // At most eight seeds with at most four phases each. Only long scans
    // amortize clearing the larger table to reduce hash collisions.
    if target.len() >= 16 * 1024 {
        streamed(&Index::<LEN, 6, 4096, 32>::new(query, k + 1), target, k)
    } else {
        streamed(&Index::<LEN, 6, 1024, 32>::new(query, k + 1), target, k)
    }
}

// With k+1 disjoint seeds at least one survives k edits, even with indels.
// Partition possible starts, not bytes: a match starting on the last byte
// of a tile can still consume query.len()+k bytes. Bound overlap work for
// unusually long queries by making the step at least as large as the overlap.
fn streamed<const LEN: usize, const KEY: usize, const BUCKETS: usize, const LINKS: usize>(
    index: &Index<'_, LEN, KEY, BUCKETS, LINKS>, target: &[u8], k: usize,
) -> Result<Probe<Endpoint>, Error> {
    let query = index.query;
    let overlap = query.len() + k - 1;
    let step = TILE.max(overlap);
    let mut best: Option<Endpoint> = None;
    for base in (0..target.len()).step_by(step) {
        let end = (base + step + overlap).min(target.len());
        let tile = &target[base..end];
        // Earlier tiles already own ties. A zero score returns immediately.
        let limit = best.as_ref().map_or(k, |hit| hit.score - 1);
        let found = match stream_tile(index, tile, limit) {
            Probe::Hit(hit) => Some(hit),
            Probe::Exhausted { .. } => None,
            Probe::Switch(_) if tile.len() == target.len() => return Ok(Probe::Switch(None)),
            // Only a dense tile needs Myers. Keep the endpoint in the same
            // coordinates as a wavefront hit until we add the tile offset.
            Probe::Switch(_) => rust_edlib::infix_locate_at_most(query, tile, limit).map_err(Error::from_edlib)?
                .map(|hit| Endpoint { score: hit.score, consumed: hit.target.end }),
        };
        if let Some(mut hit) = found {
            hit.consumed += base;
            if hit.score == 0 { return Ok(Probe::Hit(hit)); }
            best = Some(hit);
        }
        if end == target.len() { break; }
    }
    Ok(best.map_or(Probe::Exhausted { through: k }, Probe::Hit))
}

// Keep the index scan local to both the tiled and single-window hot paths.
#[inline(always)]
fn stream_tile<const LEN: usize, const KEY: usize, const BUCKETS: usize, const LINKS: usize>(
    index: &Index<'_, LEN, KEY, BUCKETS, LINKS>, target: &[u8], k: usize,
) -> Probe<Endpoint> {
    let query = index.query;
    let delta = target.len() as i32 - query.len() as i32;
    let mut covered = i32::MIN..=i32::MIN;
    let mut best: Option<Endpoint> = None;
    // Charge each distinct window in bytes of progress. Allow eight in a
    // burst, but never bank unused credit across a long empty prefix.
    let price = match k {
        // An exact prefix decoy can cost a full query comparison.
        0 => query.len() as u64,
        1..=3 => 128,
        _ => 512,
    };
    let mut paid_until = 0;
    let complete = index.scan(target, |_, seed, j| {
        let d = j as i32 - seed.start as i32;
        let limit = best.as_ref().map_or(k, |hit| hit.score);
        let drift = limit as i32;
        if covered.contains(&d) || d < -drift || d > delta + drift { return true; }
        if paid_until > j as u64 + 7 * price { return false; }
        paid_until = paid_until.max(j as u64) + price;
        // Nearby intact seeds of an indel-rich match land on different
        // diagonals. Verify their union once: any later limit is no larger.
        // Width <= 4 * limit + 1, including the extra free starts.
        let extra = if limit >= 8 && d.abs_diff(*covered.start()) <= limit as u32 { drift / 2 } else { 0 };
        covered = d - extra..=d + extra;
        match seed_window(query, target, d, limit, extra) {
            Probe::Hit(hit) => {
                let exact = hit.score == 0;
                if best.as_ref().is_none_or(|b| (hit.score, hit.consumed) < (b.score, b.consumed)) {
                    best = Some(hit);
                }
                // Any earlier exact match has a prefix seed already visited
                // or lies in this window, which checks starts left to right.
                !exact
            }
            Probe::Exhausted { .. } => true,
            Probe::Switch(_) => false,
        }
    });
    if !complete && !best.as_ref().is_some_and(|hit| hit.score == 0) {
        return Probe::Switch(None);
    }
    best.map_or(Probe::Exhausted { through: k }, Probe::Hit)
}

// An intact seed fixes a diagonal. Either endpoint can drift by at most
// k bytes. A poor candidate cannot force a restart of the entire search.
fn seed_window(query: &[u8], target: &[u8], d: i32, k: usize, extra: i32) -> Probe<Endpoint> {
    let lo = (d - k as i32 - extra).max(0) as usize;
    let hi = ((d + k as i32 + extra) as usize + query.len()).min(target.len());
    window(query, &target[lo..hi], k, lo, false)
}

fn seeded(query: &[u8], target: &[u8], k: usize, limit: usize, slack: usize) -> Probe<Endpoint> {
    // No other zero-cost placement can end earlier.
    if target.starts_with(query) {
        return Probe::Hit(Endpoint { score: 0, consumed: query.len() });
    }
    let mut regions = Regions::default();
    // The 16-byte stream didn't fit. With k + 1 disjoint seeds, at least
    // one survives any k edits. Merge nearby hits before verifying them.
    if limit == k && k < query.len() / 8 {
        let count = k + 1;
        let drift = k as i32;
        let span = (slack - 3 * k) as i32;
        // Allow one occurrence per seed on average. More implies repeats.
        let scan = match query.len() / count {
            14.. => regions.collect::<14>(query, target, count, drift, span, count),
            12.. => regions.collect::<12>(query, target, count, drift, span, count),
            10.. => regions.collect::<10>(query, target, count, drift, span, count),
            _ => regions.collect::<8>(query, target, count, drift, span, count),
        };
        match scan {
            Scan::Exact(consumed) => return Probe::Hit(Endpoint { score: 0, consumed }),
            Scan::Complete(items) if items.len() <= 8 => return windows(query, target, items, k, false),
            // Too many short-seed candidates. Try the more selective
            // 16-byte probe before paying for a full Myers pass.
            Scan::Incomplete | Scan::Complete(_) => {}
        }
    }

    // A reduced probe can prove a hit, but not a miss at the caller's cutoff.
    let count = (query.len() / SEED).min(limit + 1).min(crate::seed::MAX_SEEDS);
    let limit = count - 1;
    // Two drift margins plus the extra starts for a shorter alignment.
    let span = slack - 3 * limit;
    let candidates = match regions.collect::<SEED>(query, target, count, limit as i32, span as i32, usize::MAX) {
        Scan::Exact(consumed) => return Probe::Hit(Endpoint { score: 0, consumed }),
        Scan::Incomplete => return Probe::Switch(None),
        Scan::Complete(items) => items,
    };
    let Some(first) = candidates.first() else { return Probe::Exhausted { through: limit } };
    let missing = first.missing(count);
    let result = if missing > 0 && dispatch::skip_infix_window(count, first.support()) {
        // The best-supported region is missing at least `missing` disjoint
        // seeds, so a complete scan excludes all smaller distances.
        Probe::Exhausted { through: missing - 1 }
    } else {
        // Only a lone speculative window may abandon verification early.
        windows(query, target, candidates, limit, candidates.len() == 1)
    };
    if !matches!(result, Probe::Hit(_)) {
        // The seeds cannot exclude a better match elsewhere at larger
        // scores. Try a global lower bound before restarting Myers.
        let start = first.diagonal().max(0) as usize;
        if let Some(d) = substitution_proof(query, target, start) {
            return if d <= k {
                Probe::Hit(Endpoint { score: d, consumed: start + query.len() })
            } else {
                Probe::Exhausted { through: d - 1 }
            };
        }
    }
    result
}

// Compare all 16 overlapping starts together. A lane survives if every
// byte of at least one seed matches. Fixed-width loops allow vectorization.
#[inline(always)]
fn seed_mask<const LEN: usize>(block: &[u8], seeds: &[[u8; LEN]]) -> [u8; 16] {
    let mut mask = [0u8; 16];
    for seed in seeds {
        let mut diff = [0u8; 16];
        for j in 0..LEN {
            for i in 0..16 { diff[i] |= block[j + i] ^ seed[j]; }
        }
        for i in 0..16 { mask[i] |= u8::from(diff[i] == 0); }
    }
    mask
}

fn short_seeds<const LEN: usize>(query: &[u8], target: &[u8], k: usize) -> Probe<Endpoint> {
    if target.starts_with(query) {
        return Probe::Hit(Endpoint { score: 0, consumed: query.len() });
    }
    let seeds = &query.as_chunks::<LEN>().0[..k + 1];
    let starts = target.len() - LEN + 1;
    let delta = (target.len() - query.len()) as i32;
    let drift = k as i32;
    let mut best: Option<Endpoint> = None;
    let mut previous = i32::MIN;
    let mut checked = 0;
    // Wider windows cost more. Limit verification work in proportion to
    // bytes already scanned, restarting Myers on the entire target if dense.
    let bytes_per_window = if k <= 3 { 64 } else { 256 };
    for start in (0..starts).step_by(16) {
        // Back up the final load and discard starts already examined.
        let base = start.min(starts - 16);
        let mask = seed_mask(&target[base..base + LEN + 15], seeds);
        if mask == [0; 16] { continue; }
        let mut bits = u128::from_le_bytes(mask) >> (8 * (start - base));
        let budget = 3 + start / bytes_per_window;
        while bits != 0 {
            let j = start + bits.trailing_zeros() as usize / 8;
            bits &= bits - 1;
            for (s, seed) in seeds.iter().enumerate() {
                if target[j..j + LEN] != *seed { continue; }
                let d = j as i32 - (s * LEN) as i32;
                if d == previous || d < -drift || d > delta + drift { continue; }
                if checked >= budget { return Probe::Switch(None); }
                checked += 1;
                previous = d;

                match seed_window(query, target, d, k, 0) {
                    Probe::Hit(hit) if hit.score != 0 => {
                        if best.as_ref().is_none_or(|b| (hit.score, hit.consumed) < (b.score, b.consumed)) {
                            best = Some(hit);
                        }
                    }
                    Probe::Exhausted { .. } => {}
                    other => return other,
                }
            }
        }
    }
    best.map_or(Probe::Exhausted { through: k }, Probe::Hit)
}

fn windows(
    query: &[u8], target: &[u8], candidates: &[Region], limit: usize, allow_switch: bool,
) -> Probe<Endpoint> {
    let n = query.len() as i32;
    let delta = target.len() as i32 - n;
    let mut best: Option<Endpoint> = None;
    for &region in candidates {
        // Later intervals must strictly improve the score. Earlier ones
        // also win ties; a zero score already has the earliest exact end.
        let budget = best.as_ref().map_or(limit, |hit| {
            hit.score - usize::from(region.diagonal() > hit.consumed as i32 - n)
        });
        if region.missing(limit + 1) > budget { continue; }
        let Some((lo, hi)) = region.clip(budget as i32, delta) else { continue };
        let base = lo.max(0) as usize;
        let end = n.saturating_add(hi).min(target.len() as i32) as usize;
        match window(query, &target[base..end], budget, base, allow_switch) {
            Probe::Hit(hit) if hit.score != 0 => best = Some(hit),
            Probe::Exhausted { .. } => {}
            other => return other,
        }
    }
    best.map_or(Probe::Exhausted { through: limit }, Probe::Hit)
}

// Each occurrence of a query byte absent from the entire target requires
// its own edit, regardless of the chosen span. If substitutions on one
// seed's diagonal attain that lower bound, the diagonal is optimal.
fn substitution_proof(query: &[u8], target: &[u8], start: usize) -> Option<usize> {
    let core = target.get(start..start + query.len())?;
    let mut changed = [false; 256];
    let mut score = 0;
    for (&q, &t) in query.iter().zip(core) {
        if q != t {
            // On shared alphabets the first mismatch usually rules this
            // script out within a few bytes, without scanning the query.
            if score == 0 && core.contains(&q) { return None; }
            changed[q as usize] = true;
            score += 1;
        }
    }
    target.iter().all(|&t| !changed[t as usize]).then_some(score)
}

// At score s, a feasible diagonal z = target - query satisfies
// -s <= z <= m - n + limit - s. Both edges shift left by one at every
// edit. Unlike a pinned search, *all* diagonals in row zero are free starts.
//
// The full-target path caps m - n + limit at the available slack. For
// a region spanning r diagonals we add at most two drift margins to m,
// so the row needs at most r + 3*limit + 1 slots. Collection caps r at
// slack - 3*limit; streamed windows add at most one more limit (<=128).
fn window(query: &[u8], target: &[u8], limit: usize, base: usize, allow_switch: bool) -> Probe<Endpoint> {
    let width = target.len() - (query.len() - limit) + 1;
    let mut offsets = [0; MAX_STARTS];
    let row = &mut offsets[..width];
    for (start, slot) in row.iter_mut().enumerate() {
        let matched = matching_words::<false>(query, &target[start..]);
        *slot = (start + matched) as i32;
        if matched == query.len() {
            return Probe::Hit(Endpoint { score: 0, consumed: base + start + matched });
        }
    }
    for score in 1..=limit as i32 {
        if let Some(consumed) = inline_step::<false>(query, target, score, row) {
            return Probe::Hit(Endpoint { score: score as usize, consumed: base + consumed as usize });
        }
        if allow_switch && score < limit as i32 && dispatch::switch_infix(score, row) {
            return Probe::Switch(None);
        }
    }
    Probe::Exhausted { through: limit }
}
