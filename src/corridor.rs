//! Exact global restart on long trimmed cores. A narrow pass supplies an
//! incumbent, never a proof. A second pass covers all possible first exits.
//! Refusal at any stage leaves the original backend restart intact.

mod compact;
mod evidence;
mod forward;
mod grid;
mod recover;
#[cfg(test)]
mod tests;

use crate::{Alignment, dispatch::Probe};
use evidence::Proof;
use forward::Search;
use grid::Profile;

const STEP: usize = 512;
const MAX_LEN: usize = 1 << 21;

// At most 4096 pieces and 16384 active 128-bit lanes. Charge both passes,
// all extensions and all refill retries, not just the final rectangles.
#[derive(Clone, Copy)]
struct Budget {
    words: usize,
    transitions: usize,
    history: usize,
    refill: usize,
    #[cfg(test)]
    audit: bool,
}

const BUDGET: Budget = Budget {
    words: 1 << 31, // 64-bit word updates, including padding
    transitions: 1 << 31,
    history: (80 << 20) / size_of::<grid::V>(),
    refill: 1 << 27,
    #[cfg(test)]
    audit: false,
};

fn alloc<T>(n: usize) -> Option<Vec<T>> {
    let mut v = Vec::new();
    v.try_reserve_exact(n).ok()?;
    Some(v)
}

// A provisional score above the limit need not be exact. Never expose
// that number as an optimum or spend time recovering a rejected path.
enum Answer {
    Miss,
    Score(usize),
    Path(Alignment),
}

fn solve(
    q: &[u8], t: &[u8], limit: usize, path: bool, mut proof: Proof, reverse: bool, mut budget: Budget,
) -> Option<Answer> {
    let (mut rq, mut rt);
    let (q, t) = if reverse {
        rq = alloc(q.len())?;
        rt = alloc(t.len())?;
        rq.extend(q.iter().rev().copied());
        rt.extend(t.iter().rev().copied());
        proof.mirror(q.len(), t.len());
        (&rq[..], &rt[..])
    } else {
        (q, t)
    };
    proof.build(q, t, &mut budget.transitions)?;
    if proof.lower() > limit {
        return Some(Answer::Miss);
    }
    proof.steer();
    let profile = Profile::new(t)?;
    let search = Search { q, t, profile: &profile, proof };
    let pilot = search.pass(None, None, &mut budget)?;
    let mut answer = finish(search, pilot, limit, path, budget)?;
    // Reversing both byte strings reverses the order of operations only.
    if reverse && let Answer::Path(hit) = &mut answer {
        hit.runs.reverse();
    }
    Some(answer)
}

fn finish(
    search: Search<'_>, pilot: usize, limit: usize, path: bool, mut budget: Budget,
) -> Option<Answer> {
    let (d, sites) = search.certify(pilot, limit, path, &mut budget)?;
    if d > limit {
        return Some(Answer::Miss);
    }
    if !path {
        return Some(Answer::Score(d));
    }
    drop(search.proof);
    let hit = recover::recover(search.q, search.t, search.profile, &sites, d, budget.refill)?;
    Some(Answer::Path(hit))
}

#[inline(never)]
fn attempt(q: &[u8], t: &[u8], limit: usize, path: bool) -> Option<Answer> {
    let shorter = q.len().min(t.len());
    let longer = q.len().max(t.len());
    let gap = longer - shorter;
    if shorter < 16 * 1024 || longer > MAX_LEN || limit.saturating_sub(gap) < 2048 {
        return None;
    }
    // Only this tier fits a complete target index with 16-bit links.
    if longer <= u16::MAX as usize {
        return compact::solve(q, t, limit, path, BUDGET);
    }
    if shorter < 64 * 1024 { return None; }
    let (proof, reverse) = evidence::guide(q, t)?;
    solve(q, t, limit, path, proof, reverse, BUDGET)
}

pub(crate) fn score(q: &[u8], t: &[u8], limit: usize) -> Probe<usize> {
    match attempt(q, t, limit, false) {
        Some(Answer::Score(d)) => Probe::Hit(d),
        Some(Answer::Miss) => Probe::Exhausted { through: limit },
        _ => Probe::Switch(None),
    }
}

pub(crate) fn align(q: &[u8], t: &[u8], limit: usize) -> Probe<Alignment> {
    match attempt(q, t, limit, true) {
        Some(Answer::Path(a)) => Probe::Hit(a),
        Some(Answer::Miss) => Probe::Exhausted { through: limit },
        _ => Probe::Switch(None),
    }
}
