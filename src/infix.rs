use crate::dispatch::{self, Endpoint, Probe};
use crate::wavefront::{self, inline_step, matching_words};
use crate::Error;

// Fixed scratch capacity, independent of the speculative score budget.
const MAX_STARTS: usize = 513;

pub(crate) fn search<T>(
    query: &[u8], target: &[u8], k: usize,
    hit: impl FnOnce(usize, usize) -> Result<Option<T>, Error>,
    myers: impl FnOnce() -> Result<Option<T>, Error>,
) -> Result<Option<T>, Error> {
    let (n, m) = (query.len(), target.len());
    let gap = n.saturating_sub(m);
    if gap > k { return Ok(None); }
    if n == 0 || m == 0 { return hit(n, 0); }
    // The backend uses linear substring search at zero, even when there
    // are only a few hundred possible starts with long common prefixes.
    if k == 0 { return myers(); }
    let budget = dispatch::infix_budget(n.min(m));
    let limit = k.min(n).min(budget);
    if gap > limit || !wavefront::coordinates_fit(n, m) { return myers(); }

    let slack = dispatch::infix_slack(budget).min(MAX_STARTS - 1);
    let result = if m - (n - limit) <= slack {
        window(query, target, limit, 0)
    } else {
        if n <= u64::BITS as usize { return myers(); }
        seeded(query, target, k, limit, slack)
    };
    result.finish(k, |end| hit(end.score, end.consumed), |_| myers())
}

// With s disjoint seeds, at most s-1 edits leave at least one intact,
// even with indels. Enclose all such hits, not just the most promising one.
fn seeded(query: &[u8], target: &[u8], k: usize, limit: usize, slack: usize) -> Probe<Endpoint> {
    const STRIDE: usize = size_of::<u64>();
    const SEED: usize = 2 * STRIDE;
    const MAX_SEEDS: usize = 256;
    const HASH_BITS: usize = 10;
    fn bucket(bytes: &[u8]) -> usize {
        let word = u64::from_le_bytes(*bytes.first_chunk().unwrap());
        (word.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> (64 - HASH_BITS)) as usize
    }

    // Every intact seed contains a full target word starting at a multiple
    // of eight. Index its eight possible phases so we scan one word per
    // eight target bytes. Chain collisions; dropping one could lose a hit.
    let count = (query.len() / SEED).min(limit + 1).min(MAX_SEEDS);
    let limit = count - 1;
    let mut heads = [0u16; 1 << HASH_BITS];
    let mut next = [0u16; MAX_SEEDS * STRIDE];
    for (i, seed) in query.chunks_exact(SEED).take(count).enumerate() {
        for phase in 0..STRIDE {
            let head = &mut heads[bucket(&seed[phase..])];
            let id = i * STRIDE + phase;
            next[id] = *head;
            *head = (id + 1) as u16;
        }
    }
    let shortest = query.len() - limit;
    let (mut lo, mut hi) = (target.len(), 0);
    let mut start = 0;
    let mut hits = 0;
    let mut checked_prefix = false;
    let mut work = target.len(); // Bound chain walks even on repetitive inputs.
    for (i, word) in target.chunks_exact(STRIDE).enumerate() {
        let mut link = heads[bucket(word)];
        while link != 0 {
            if work == 0 { return Probe::Switch(None); }
            work -= 1;
            let id = link as usize - 1;
            link = next[id];
            let q = id / STRIDE * SEED;
            let Some(j) = (i * STRIDE).checked_sub(id % STRIDE) else { continue };
            if target.get(j..j + SEED) != Some(&query[q..q + SEED]) { continue; }

            // Verify one prefix directly. On a repeat, Myers stops at the
            // first exact hit without rechecking every candidate in full.
            if q == 0 {
                if checked_prefix { return Probe::Switch(None); }
                checked_prefix = true;
                if target[j + SEED..].starts_with(&query[SEED..]) {
                    return Probe::Hit(Endpoint { score: 0, consumed: j + query.len() });
                }
            }
            // Drift by at most one per edit in either direction.
            let left = j.saturating_sub(q + limit);
            let right = target.len().min(j + (query.len() - q) + limit);
            if right - left < shortest { continue; }
            start = j.saturating_sub(q);
            hits += 1;
            lo = lo.min(left);
            hi = hi.max(right);
            if hi - lo > shortest + slack { return Probe::Switch(None); }
        }
    }
    if hi == 0 { return Probe::Exhausted { through: limit }; }
    let result = if limit < k && dispatch::skip_infix_window(count, hits) {
        Probe::Switch(None)
    } else {
        window(query, &target[lo..hi], limit, lo)
    };
    if limit < k && !matches!(result, Probe::Hit(_)) {
        // The seeds cannot exclude a better match outside this window at
        // larger scores. Try a global lower bound before restarting Myers.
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
fn window(query: &[u8], target: &[u8], limit: usize, base: usize) -> Probe<Endpoint> {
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
        if score < limit as i32 && dispatch::switch_infix(score, row) {
            return Probe::Switch(None);
        }
    }
    Probe::Exhausted { through: limit }
}
