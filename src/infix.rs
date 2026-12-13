use crate::dispatch::{self, Endpoint, Probe};
use crate::seed::{Region, Regions, Scan};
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
        window(query, target, limit, 0, true)
    } else {
        if n <= u64::BITS as usize { return myers(); }
        seeded(query, target, k, limit, slack)
    };
    result.finish(k, |end| hit(end.score, end.consumed), |_| myers())
}

// With s disjoint seeds, at most s-1 edits leave at least one intact,
// even with indels. Each missing seed costs at least one edit.
fn seeded(query: &[u8], target: &[u8], k: usize, limit: usize, slack: usize) -> Probe<Endpoint> {
    const SEED: usize = 16;
    let count = (query.len() / SEED).min(limit + 1).min(crate::seed::MAX_SEEDS);
    let limit = count - 1;
    // Two drift margins plus the extra starts for a shorter alignment.
    let span = slack - 3 * limit;
    let mut regions = Regions::default();
    let candidates = match regions.collect::<SEED>(query, target, count, limit as i32, span as i32) {
        Scan::Exact(consumed) => return Probe::Hit(Endpoint { score: 0, consumed }),
        Scan::Incomplete => return Probe::Switch(None),
        Scan::Complete(items) => items,
    };
    let Some(first) = candidates.first() else { return Probe::Exhausted { through: limit } };
    let result = if limit < k && dispatch::skip_infix_window(count, first.support()) {
        Probe::Switch(None)
    } else {
        windows(query, target, candidates, limit)
    };
    if limit < k && !matches!(result, Probe::Hit(_)) {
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

fn windows(query: &[u8], target: &[u8], candidates: &[Region], limit: usize) -> Probe<Endpoint> {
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
        // A single slow decoy shouldn't force a restart of all regions.
        match window(query, &target[base..end], budget, base, candidates.len() == 1) {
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
