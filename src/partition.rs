//! Speculative global cuts, certified without assuming that a seed lies on
//! an optimal path. Split any competing script at the same query positions.
//! To beat our script it must beat at least one piece, possibly at completely
//! different target coordinates. Rule this out separately for every piece.

use crate::witness::{GROUP, SEED, Seed, bucket, cone, witnesses};
use crate::{Alignment, alignment::push_run, dispatch::Probe};
use rust_edlib::GlobalProbe;

const MIN_SLACK: usize = 2048;
const MIN_LEN: usize = 64 * 1024;
const MAX_LEN: usize = 1 << 20;
const TILE: usize = 256;
const MAX_TILE: usize = 8192;
const _: () = {
    assert!(MIN_LEN / 4 >= MAX_TILE + TILE);
    assert!(MAX_LEN / 4 / SEED < u16::MAX as usize);
};

// Avoid doing most of the alignment before discovering a repetitive tail.
// Sample every sixteenth seed; a collision can only decline this probe.
fn repetitive(q: &[u8]) -> bool {
    let mut counts = [0u8; 1024];
    let shift = 64 - counts.len().ilog2();
    q.chunks_exact(16 * SEED).any(|word| {
        let count = &mut counts[bucket(word, shift)];
        *count += 1;
        *count == 32
    })
}

type Cut = (usize, usize);

// Prefer a cut inside a literal match. This proposes an upper bound only.
fn cut(q: &[u8], t: &[u8], seeds: &[Seed], (i, j): Cut, span: usize) -> Option<Cut> {
    if q.len() - i <= span + TILE { return Some((q.len(), t.len())); }
    let mut alternative = None;
    for (k, seed) in seeds.iter().enumerate().skip(span / SEED).take(TILE / SEED) {
        let x = i + k * SEED;
        if x + TILE > q.len() { break; }
        if seed.lo > seed.hi { continue; }
        let y = (x as i32 + seed.lo) as usize;
        if y < j + SEED { continue; }
        if q[x - SEED..x] == t[y - SEED..y] { return Some((x, y)); }
        // Regularly spaced edits can leave no 16-byte match anywhere.
        if q[x - 2..x] == t[y - 2..y] { alternative = Some((x, y)); }
    }
    alternative
}

// Each endpoint lies in at least seeds.len() - k distinct row hulls
// expanded by k. Clip before expansion, then take the Lth smallest left
// and Lth largest right. Ties count; holes only add false positives.
#[inline(never)]
fn supported(seeds: &[Seed], k: usize, (left, right): (i32, i32)) -> Option<(i32, i32)> {
    let need = seeds.len() - k;
    let mut rows = [(0, 0); (MAX_TILE + TILE) / SEED];
    let mut count = 0;
    for seed in seeds {
        let lo = seed.lo.max(left);
        let hi = seed.hi.min(right);
        if lo <= hi {
            rows[count] = (lo, hi);
            count += 1;
        }
    }
    if count < need { return None; }
    let rows = &mut rows[..count];
    let lo = rows.select_nth_unstable_by_key(need - 1, |r| r.0).1.0 - k as i32;
    let hi = rows.select_nth_unstable_by_key(count - need, |r| r.1).1.1 + k as i32;
    (lo <= hi).then_some((lo, hi))
}

// Exclude any cheaper placement, not just a cheaper alignment between cuts.
// A witness at diagonal z bounds BOTH endpoint diagonals by z +/- k, since
// changing diagonal costs at least one per step. No witness also suffices.
fn cheaper(q: &[u8], t: &[u8], seeds: &[Seed], i: usize, k: usize, n: usize) -> Option<bool> {
    debug_assert!(k + GROUP <= q.len() / SEED);
    let (mut lo, mut hi) = (i32::MAX, i32::MIN);
    for seed in seeds {
        lo = lo.min(seed.lo);
        hi = hi.max(seed.hi);
    }
    if lo > hi { return Some(false); }
    let mut start = i.saturating_add_signed(lo as isize - k as isize);
    let mut end = (i + q.len()).saturating_add_signed(hi as isize + k as isize).min(t.len());
    if end - start > 2 * q.len() {
        let budget = n.min(t.len()) / SEED;
        let Some((a, b)) = supported(seeds, k, cone(n, t.len(), budget)) else { return Some(false) };
        start = i.saturating_add_signed(a as isize);
        end = (i + q.len()).saturating_add_signed(b as isize).min(t.len());
        if end - start > 2 * q.len() { return None; }
    }
    Some(rust_edlib::infix_distance_at_most(q, &t[start..end], k).ok()?.is_some())
}

fn piece(q: &[u8], t: &[u8], seeds: &[Seed], (i, j): Cut, (x, y): Cut) -> Option<usize> {
    let (a, b) = (&q[i..x], &t[j..y]);
    let count = a.len() / SEED + 1 - GROUP;
    // The outer pieces have one pinned end and need no seed lower bound.
    let cap = if i == 0 || x == q.len() { a.len() / 4 } else { count };
    // Even the largest piece is below MIN_LEN, so cannot repartition.
    let d = crate::distance_at_most(a, b, cap).ok()??;
    if let Some(k) = d.checked_sub(1) {
        let better = if i == 0 {
            rust_edlib::prefix_distance_at_most(a, t, k).ok()?.is_some()
        } else if x == q.len() {
            rust_edlib::suffix_distance_at_most(a, t, k).ok()?.is_some()
        } else {
            cheaper(a, t, &seeds[..count], i, k, q.len())?
        };
        if better { return None; }
    }
    Some(d)
}

// A failed proof discards the entire candidate, including partial cuts.
// In particular, it is not evidence that the caller's cutoff was missed.
fn solve(q: &[u8], t: &[u8], limit: usize, mut cuts: Option<&mut Vec<(Cut, usize)>>) -> Option<usize> {
    let n = q.len().min(t.len());
    let budget = n / SEED;
    let gap = q.len().abs_diff(t.len());
    if n < MIN_LEN || q.len().max(t.len()) > MAX_LEN || gap > budget || limit.saturating_sub(gap) < MIN_SLACK {
        return None;
    }
    if repetitive(q) { return None; }
    let mut score = 0;
    let mut pos = (0, 0);
    let mut joins = 64usize;
    while pos.0 < q.len() {
        let start = pos.0;
        let end = (start + 2 * budget).min(q.len());
        let seeds = witnesses(q, t, start, end, budget)?;
        // Scores need no cut vector. Retain only the recent boundaries of
        // this strip, with their cumulative (not per-piece) costs.
        const LOOKBACK: usize = 8;
        let mut recent = [(pos, score); LOOKBACK];
        let mut saved = 0;
        // Leave room to retry a longer piece before rebuilding the index.
        while pos.0 < q.len() && (end == q.len() || pos.0 + MAX_TILE + TILE <= end) {
            let mut span = TILE;
            let obstruction = pos.0;
            let mut reopened = 0;
            loop {
                let window = &seeds[(pos.0 - start) / SEED..];
                let next = cut(q, t, window, pos, span);
                if let Some(next) = next {
                    if let Some(d) = piece(q, t, window, pos, next) {
                        if reopened != 0 { saved = 0; }
                        recent[saved % LOOKBACK] = (pos, score);
                        saved += 1;
                        score += d;
                        if score > budget { return None; }
                        if let Some(cuts) = &mut cuts {
                            cuts.try_reserve(1).ok()?;
                            cuts.push((next, d));
                        }
                        pos = next;
                        break;
                    }
                }
                if span < MAX_TILE && next.is_none_or(|p| p.0 < q.len()) {
                    span *= 2;
                    continue;
                }
                // Try the last boundary first. If several cuts landed on
                // one copy of a repeat, reprice them together. In either
                // case the replacement must pass the full proof and cross
                // the ORIGINAL obstruction by a tile or reach the sink.
                let back = if reopened == 0 { saved.min(1) } else { saved.min(LOOKBACK) };
                if back <= reopened { return None; }
                joins = joins.checked_sub(1)?;
                let (prior, cost) = recent[(saved - back) % LOOKBACK];
                span = (obstruction - prior.0 + TILE).next_power_of_two();
                if span > MAX_TILE { return None; }
                if let Some(cuts) = &mut cuts { cuts.truncate(cuts.len() - (back - reopened)); }
                score = cost;
                pos = prior;
                reopened = back;
            }
        }
    }
    Some(score)
}

// Sampling selects a complete solver. It need not characterize the
// remaining bytes and cannot exclude a placement or a score.
fn binary_prefix(q: &[u8]) -> bool {
    let sample = &q[..128];
    let x = sample[0];
    let Some(&y) = sample.iter().find(|&&v| v != x) else { return false };
    sample.iter().all(|&v| v == x || v == y)
}

// Sample once, at depth 512 or an earlier handoff. Noisy ends and rotations
// can look expensive at 64 but finish before 512. Compare projected squared
// distance (depth * length / reach)^2 to a linear preparation cost.
// At the full checkpoint, 32 diagonals per input byte can already
// fund the index. Earlier density estimates need more headroom.
pub(crate) fn sampled_score<'a>(
    q: &'a [u8], t: &'a [u8], limit: usize, depth: usize, switching: bool, reach: impl FnOnce() -> u64,
    probe: &mut Option<GlobalProbe<'a>>,
) -> Option<Probe<usize>> {
    const CHECK: usize = 512;
    if depth > CHECK || (depth < CHECK && !switching) || limit < MIN_SLACK { return None; }
    let scans = if depth == CHECK { 32 } else { 64 };
    if reach().pow(2) >= (depth * depth / scans) as u64 * q.len().max(t.len()) as u64 { return None; }
    let short = if q.len() <= t.len() { q } else { t };
    if short.len() >= MIN_LEN && t.len().max(q.len()) <= MAX_LEN
        && q.len().abs_diff(t.len()) <= short.len() / SEED
        && limit.saturating_sub(q.len().abs_diff(t.len())) >= MIN_SLACK
        && binary_prefix(short) && !repetitive(short)
    {
        // A single eight-byte seed carries at most eight bits here.
        // Let the backend index overlapping pairs. The explicit probe
        // keeps any diagonal result and skips a second wavefront.
        let solver = probe.get_or_insert_with(|| GlobalProbe::new(q, t));
        if let Ok(answer) = solver.distance_at_most(limit) {
            return Some(answer.map_or(Probe::Exhausted { through: limit }, Probe::Hit));
        }
    }
    score(q, t, limit).map(|d| if d <= limit { Probe::Hit(d) } else { Probe::Exhausted { through: limit } })
}

pub(crate) fn score(q: &[u8], t: &[u8], limit: usize) -> Option<usize> {
    solve(q, t, limit, None)
}

// The index is gone before any runs are allocated. Replay only certified
// hits, using each piece's exact distance as its inclusive bound.
fn replay(q: &[u8], t: &[u8], score: usize, cuts: Vec<(Cut, usize)>) -> Option<Alignment> {
    let mut runs = Vec::new();
    runs.try_reserve_exact(2 * score + 1).ok()?; // At most one more match run than edits.
    let (mut i, mut j) = (0, 0);
    for ((x, y), d) in cuts {
        let hit = crate::align_at_most(&q[i..x], &t[j..y], d).ok()??;
        for run in hit.runs { push_run(&mut runs, run.op, run.len).ok()?; }
        (i, j) = (x, y);
    }
    Some(Alignment { score, target: 0..t.len(), runs })
}

pub(crate) fn align(q: &[u8], t: &[u8], limit: usize) -> Probe<Alignment> {
    let mut cuts = Vec::new();
    let Some(d) = solve(q, t, limit, Some(&mut cuts)) else { return Probe::Switch(None); };
    if d > limit { return Probe::Exhausted { through: limit }; }
    replay(q, t, d, cuts).map_or(Probe::Switch(None), Probe::Hit)
}

#[cfg(test)]
mod support_tests;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn witness_windows_include_every_competitive_infix() {
        use crate::tests::oracle::scalar_infix;

        let mut state = 13u32;
        let mut draw = || {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            state as usize
        };
        for n in GROUP * SEED..=96 {
            let cap = n / SEED - GROUP;
            for edits in 0..=cap + 1 {
                let q: Vec<u8> = (0..n).map(|_| draw() as u8).collect();
                let mut t = q.clone();
                for _ in 0..edits {
                    let i = draw() % t.len();
                    match draw() % 3 {
                        0 => { t.remove(i); }
                        1 => t.insert(i, draw() as u8),
                        _ => t[i] ^= 1,
                    }
                }
                t.splice(..0, [0, 255, 128]);
                t.extend_from_slice(&[0, 99]);
                let d = scalar_infix(&q, &t);
                let seeds = witnesses(&q, &t, 0, n, 2 * n).unwrap();
                for k in 0..=cap {
                    assert_eq!(cheaper(&q, &t, &seeds, 0, k, n), Some(d <= k), "n={n}, d={d}, k={k}");
                }
            }
        }
    }

    #[test]
    fn cheaper_shifted_piece_at_the_witness_threshold() {
        // Of 32 seeds only the last four are intact. The cheaper placement
        // consumes 28 extra target bytes; its only witness is at the far end.
        let q: Vec<u8> = (0..=255).collect();
        let mut copy = Vec::new();
        for (i, word) in q.chunks_exact(SEED).enumerate() {
            copy.extend_from_slice(&word[..4]);
            if i < 28 { copy.push(0); }
            copy.extend_from_slice(&word[4..]);
        }
        let mut t = vec![255; 128];
        t.extend_from_slice(&copy);
        t.resize(512, 255);
        let a = [&[255; 128][..], &q, &[255; 128]].concat();
        for reversed in [false, true] {
            let mut a = a.clone();
            if reversed { a.reverse(); t.reverse(); }
            let seeds = witnesses(&a, &t, 128, 384, 128).unwrap();
            assert_eq!(cheaper(&a[128..384], &t, &seeds, 128, 28, a.len()), Some(true));
            assert_eq!(cheaper(&a[128..384], &t, &seeds, 128, 27, a.len()), Some(false));
        }
    }
}
