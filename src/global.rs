//! Global scores on cores with both matching ends removed.

use crate::dispatch::{self, Probe};
use crate::wavefront::{Front, Shape, coordinates_fit, matching_words, meeting, trim};
use crate::Error;
use rust_edlib::GlobalProbe;
use std::ops::ControlFlow::Break;

/// Returns the minimum number of single-byte edits transforming `a` into `b`.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if the required Myers dimensions or buffer
/// sizes cannot be represented. Exceeding the wavefront budget is not an error.
///
/// ```
/// assert_eq!(bitfront::distance(b"ACGTAC", b"ACGATAC")?, 1);
/// assert_eq!(bitfront::distance(b"\x00\xff", b"\xff")?, 1);
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn distance(a: &[u8], b: &[u8]) -> Result<usize, Error> {
    let (a, b) = trim(a, b);
    hybrid(a, b)
}

fn hybrid(a: &[u8], b: &[u8]) -> Result<usize, Error> {
    let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    if short.is_empty() || long.len() == 1 {
        // After trimming, two remaining single bytes necessarily differ.
        return Ok(long.len());
    }
    if short.len() == 1 {
        return rust_edlib::distance(short, long).map_err(Error::from_edlib);
    }
    let k = dispatch::initial_budget(short.len());
    let gap = long.len() - short.len();
    if gap > k {
        // A hit at the length gap is exact; a miss rules out only gap-only scripts.
        if let Some(d) = rust_edlib::distance_at_most(short, long, gap).map_err(Error::from_edlib)? {
            return Ok(d);
        }
        // With at least as many insertions as query bytes, a few other edits
        // can still be cheaper to certify than a multiword Myers pass.
        if gap >= short.len() && short.len() > u64::BITS as usize {
            if let Some(extra) = near_subsequence(short, long) {
                return Ok(gap + extra);
            }
        }
    }
    if short.len() <= u64::BITS as usize {
        if gap <= 3 {
            if let Some(d) = within_three(short, long) {
                return Ok(d);
            }
        }
        return rust_edlib::distance(short, long).map_err(Error::from_edlib);
    }
    if gap > 2 * k && gap < short.len() && coordinates_fit(a.len(), b.len()) {
        if dispatch::backend_gap(short.len(), gap) {
            // Only a pair with some 48 bases per extra edit stays local.
            if short.len() < dispatch::LONG_GAP && let Some(d) = gap_probe(short, long, gap, 48) { return Ok(d); }
            if let Ok(d) = rust_edlib::distance(short, long) { return Ok(d); }
        }
        if let Some(d) = gap_probe(short, long, gap, 16) {
            return Ok(d);
        }
        if let Some(d) = crate::partition::score(a, b, usize::MAX) {
            return Ok(d);
        }
    }
    // If one doubling could cover the gap, the first checkpoint is still a
    // useful density sample even when it cannot yet reach the endpoint.
    let mut hint = None;
    let mut diagonal = None;
    if gap <= 2 * k && coordinates_fit(a.len(), b.len()) {
        match bidirectional(a, b, k, &mut diagonal) {
            Probe::Hit(d) => return Ok(d),
            Probe::Switch(h) => hint = h,
            Probe::Exhausted { .. } => unreachable!("an unbounded search cannot miss"),
        }
    }
    let probe = diagonal.unwrap_or_else(|| GlobalProbe::new(a, b));
    if let Some(k) = hint.filter(|_| short.len() >= dispatch::BACKEND_CORRIDOR) {
        // A hit is optimal. A miss or an error proves nothing here.
        if let Ok(Some(d)) = probe.distance_at_most(k) { return Ok(d); }
        hint = None;
    }
    probe.resume_distance(None, hint)
        .map(|d| d.expect("unbounded global score"))
        .map_err(Error::from_edlib)
}

/// Both ends mismatch after trimming. A script of two or three edits must
/// edit each end, with at most one edit between the two resulting match runs.
/// All three possibilities for an end fit in registers; no wavefront rows.
fn within_three(a: &[u8], b: &[u8]) -> Option<usize> {
    fn reaches<const REV: bool>(a: &[u8], b: &[u8], gap: i32) -> [usize; 3] {
        let (x, y) = if REV {
            (&a[..a.len() - 1], &b[..b.len() - 1])
        } else {
            (&a[1..], &b[1..])
        };
        // A deletion needs gap + 1 insertions; a substitution still needs
        // gap insertions. Don't extend edits that cannot fit in three steps.
        let del = if gap <= 1 { matching_words::<REV>(x, b) } else { 0 };
        let sub = if gap <= 2 { 1 + matching_words::<REV>(x, y) } else { 0 };
        [del, sub, 1 + matching_words::<REV>(a, y)]
    }
    let gap = (b.len() - a.len()) as i32;
    let [ld, ls, li] = reaches::<false>(a, b, gap);
    let [rd, rs, ri] = reaches::<true>(a, b, gap);
    // Maximum target bytes covered by two ends with net diagonal z.
    let span = |z| match z {
        -1 => (ld + rs).max(ls + rd),
        0 => (ld + ri).max(ls + rs).max(li + rd),
        1 => (ls + ri).max(li + rs),
        2 => li + ri,
        _ => 0,
    };
    let two = span(gap);
    if two >= b.len() {
        return Some(2);
    }
    // A middle substitution or insertion consumes a target byte; deletion does not.
    (two.max(span(gap - 1)) + 1 >= b.len() || span(gap + 1) >= b.len()).then_some(3)
}

/// With the mandatory gap subtracted, insertions are free, substitutions cost
/// one and deletions cost two. Keep the earliest target end for each budget:
/// an earlier end can always skip forward, so it dominates every later end.
fn near_subsequence(short: &[u8], long: &[u8]) -> Option<usize> {
    let miss = long.len() + 1;
    let mut ends = [0; 3];
    for &byte in short {
        let [p0, p1, p2] = ends;
        let sub = |p: usize| (p + 1).min(miss);
        let advance = |p: usize, alternative: usize| {
            // A match must finish strictly before the substitution or deletion
            // to improve it. With no alternative, search to the target end.
            let stop = alternative.saturating_sub(1);
            if p < stop {
                long[p..stop].iter().position(|&b| b == byte).map_or(alternative, |i| p + i + 1)
            } else {
                alternative
            }
        };
        ends = [advance(p0, miss), advance(p1, sub(p0)), advance(p2, sub(p1).min(p0))];
        if ends[2] == miss {
            return None;
        }
    }
    ends.iter().position(|&p| p != miss)
}

// At exhaustion only the endpoint diagonal survives. Its query progress
// estimates how much slack (edits beyond the mandatory gap) might suffice.
// A wider cone must start over: the narrow one discarded predecessors.
// Double at least, and cap width so all retries together cost O(short).
fn gap_probe(short: &[u8], long: &[u8], gap: usize, pace: usize) -> Option<usize> {
    let mut slack = dispatch::GAP_SLACK;
    let ceiling = gap.min(short.len() / gap);
    loop {
        let mut front = Front::new();
        match bounded(short, long, gap + slack, &mut None, &mut front) {
            Probe::Hit(d) => return Some(d),
            Probe::Switch(_) => return None,
            Probe::Exhausted { .. } => {}
        }
        let covered = (front.offsets()[0] as usize).saturating_sub(gap);
        if slack >= ceiling || covered < pace * slack { return None; }
        let estimate = (2 * slack as u64 * short.len() as u64 / covered as u64) as usize;
        slack = estimate.min(ceiling);
    }
}

// A long exact island reached from just one end can make the first
// density sample optimistic. At a later checkpoint, the fronts have
// already visited order score² diagonals. Charge at most one linear
// classification to that work, and keep even a failed probe for Myers.
fn paid_scan(length: usize, score: usize) -> bool {
    length >= 1024 && score >= dispatch::DENSITY_CHECK as usize
        && (score as u64).pow(2) >= length as u64
}

fn bidirectional<'a>(a: &'a [u8], b: &'a [u8], first: usize, diagonal: &mut Option<GlobalProbe<'a>>) -> Probe<usize> {
    let (mut f, mut r) = (Front::new(), Front::new());
    let (mut left, mut right) = (0, 0);
    let m = b.len() as i32;
    let end = m - a.len() as i32;
    let mut checkpoint = first / 2;
    let mut policy = dispatch::ScorePolicy::default();
    let upper = a.len().max(b.len());
    for score in 1..upper {
        let step = if score % 2 == 1 {
            f.expand::<false>(a, b, (score / 2 + 1) as i32, Some(&mut left))
        } else {
            r.expand::<true>(a, b, (score / 2) as i32, Some(&mut right))
        };
        if step.is_err() {
            return Probe::Switch(None); // Myers has independent scratch storage.
        }
        if left >= m - right && meeting(&f, &r, end, m).is_some() {
            return Probe::Hit(score);
        }
        if score == checkpoint {
            checkpoint *= 2;
            let reached = f.furthest() as u64 + r.furthest() as u64;
            if end == 0 && diagonal.is_none()
                && (dispatch::try_diagonal(upper, score, reached) || paid_scan(upper, score))
            {
                if let Some(d) = diagonal.insert(GlobalProbe::new(a, b)).diagonal_score() {
                    return Probe::Hit(d);
                }
            }
            let next = policy.inspect(a, b, score, reached);
            if let Some(result) = crate::partition::sampled_score(
                a, b, usize::MAX, score, next.is_break(), || reached, diagonal,
            ) {
                return result;
            }
            if let Break(hint) = next { return Probe::Switch(hint); }
        }
    }
    // Every smaller score failed; substitutions plus the length gap attain this bound.
    Probe::Hit(upper)
}

/// Returns the exact global edit distance if it is at most `k` (inclusive).
/// `Ok(None)` proves the distance exceeds `k`. At the length gap, checking
/// whether the shorter input is a subsequence decides both hits and misses.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if the required scoring coordinates or
/// buffers cannot be accommodated. This is not a bound miss.
///
/// ```
/// assert_eq!(bitfront::distance_at_most(b"ACGTAC", b"ACGATAC", 0)?, None);
/// assert_eq!(bitfront::distance_at_most(b"ACGTAC", b"ACGATAC", 1)?, Some(1));
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn distance_at_most(a: &[u8], b: &[u8], k: usize) -> Result<Option<usize>, Error> {
    let gap = a.len().abs_diff(b.len());
    if k < gap {
        return Ok(None);
    }
    if k == gap {
        return rust_edlib::distance_at_most(a, b, k).map_err(Error::from_edlib);
    }
    let (a, b) = trim(a, b);
    if k >= a.len().max(b.len()) {
        return hybrid(a, b).map(Some);
    }
    if !coordinates_fit(a.len(), b.len()) {
        return rust_edlib::distance_at_most(a, b, k).map_err(Error::from_edlib);
    }
    if dispatch::backend_cutoff(a.len().min(b.len()), gap, k)
        && let Ok(d) = rust_edlib::distance_at_most(a, b, k)
    {
        return Ok(d);
    }
    let mut diagonal = None;
    // Only the final handoff, never a speculative gap_probe trial.
    bounded(a, b, k, &mut diagonal, &mut Front::new()).finish(k, |d| Ok(Some(d)), |hint| {
        diagonal.unwrap_or_else(|| GlobalProbe::new(a, b))
            .resume_distance(Some(k), hint).map_err(Error::from_edlib)
    })
}

fn bounded<'a>(
    a: &'a [u8], b: &'a [u8], k: usize, diagonal: &mut Option<GlobalProbe<'a>>, front: &mut Front,
) -> Probe<usize> {
    let (n, m, limit) = (a.len() as i32, b.len() as i32, k as i32);
    let shape = Shape { n, m, limit };
    let end = m - n;
    let mut wide = dispatch::wide_cutoff(a.len(), b.len(), k);
    // Before this score, |z| <= score implies |z - end| <= limit - score.
    let full_through = (limit - end.abs()) / 2;
    let mut checkpoint = if wide { dispatch::EARLY_CHECK } else { dispatch::DENSITY_CHECK };
    for score in 1..=limit {
        let (lo, hi) = if score <= full_through {
            (-score.min(n), score.min(m))
        } else {
            shape.band::<false>(score)
        };
        if front.step::<false, false>(a, b, lo, hi, None).is_err() {
            return Probe::Switch(None);
        }
        if (lo..=hi).contains(&end) && front.offsets()[(end - lo) as usize] == m {
            return Probe::Hit(score as usize);
        }
        if score == checkpoint {
            if n == m && diagonal.is_none() && (score == dispatch::EARLY_CHECK
                || (score <= limit / 2 && paid_scan(a.len(), score as usize)))
            {
                let probe = GlobalProbe::new(a, b);
                if let Some(d) = probe.diagonal_score() {
                    return if d <= k { Probe::Hit(d) } else { Probe::Exhausted { through: k } };
                }
                *diagonal = Some(probe);
            }
            checkpoint = checkpoint.saturating_mul(2);
            let switch = checkpoint <= limit && dispatch::switch_bounded(a, b, k, score as u64, front.offsets(), &mut wide);
            if let Some(result) = crate::partition::sampled_score(
                a, b, k, score as usize, switch, || front.furthest() as u64, diagonal,
            ) {
                return result;
            }
            if switch { return Probe::Switch(None); }
        }
    }
    Probe::Exhausted { through: k }
}

#[cfg(test)]
mod tests {
    use super::{Probe, bidirectional, dispatch};

    #[test]
    fn global_gap_search_keeps_the_original_bound_in_both_orders() {
        let q: Vec<_> = (0..4096).map(|x| (x % 251) as u8).collect();
        for (gap, delegated) in [(128, false), (129, true), (512, true), (513, false)] {
            assert_eq!(dispatch::backend_gap(q.len(), gap), delegated);
            let mut t = q.clone();
            // The two ends and every inserted byte are absent from q.
            // The planted script attains this symbol-count lower bound.
            t[0] = 255;
            t[q.len() - 1] = 254;
            t.splice(3072..3072, std::iter::repeat_n(252, gap / 2));
            t.splice(1024..1024, std::iter::repeat_n(253, gap - gap / 2));
            let d = gap + 2;
            for (a, b) in [(&q, &t), (&t, &q)] {
                assert_eq!(super::distance(a, b), Ok(d));
                for k in [gap, d - 1, d, d + 1, usize::MAX] {
                    assert_eq!(super::distance_at_most(a, b, k), Ok((k >= d).then_some(d)));
                }
            }
        }
    }

    #[test]
    fn shorter_displaced_pairs_agree_with_the_backend() {
        assert!(!dispatch::backend_gap(767, 60) && dispatch::backend_gap(768, 60));
        // Few extra edits stay in the local cone, more go to the backend.
        assert!(!dispatch::backend_cutoff(1600, 180, 280) && dispatch::backend_cutoff(1600, 180, 281));
        for n in [768, 1600, 3000] {
            let q: Vec<u8> = (0..n).map(|i| (i * i % 251 % 4) as u8).collect();
            for every in [7, 40, 400] {
                let mut t = q.clone();
                t.drain(n / 3..n / 3 + n / 12);
                for x in t.iter_mut().step_by(every) { *x ^= 1; }
                let d = rust_edlib::distance(&q, &t).unwrap();
                for (a, b) in [(&q, &t), (&t, &q)] {
                    assert_eq!(super::distance(a, b), Ok(d));
                    for k in [d - 1, d, d + n / 10] {
                        assert_eq!(super::distance_at_most(a, b, k), Ok((k >= d).then_some(d)));
                    }
                }
            }
        }
    }

    #[test]
    fn bounded_displacement_has_one_probe_owner() {
        for n in [4096, 4097] {
            let gap = 257;
            let through = usize::div_ceil(n, 64);
            let q: Vec<u8> = (0..n).map(|i| (i % 127) as u8).collect();
            for (extra, backend) in [(8, true), (9, false), (through, false), (through + 1, true)] {
                let d = gap + extra;
                assert_eq!(dispatch::backend_cutoff(n, gap, d), backend);
                let mut t = q.clone();
                // Each 255 costs one edit. A planted script attains that many.
                t[..extra - 1].fill(255);
                t[n - 1] = 255;
                t.splice(n / 2..n / 2, std::iter::repeat_n(255, gap));
                for (a, b) in [(&q, &t), (&t, &q)] {
                    for k in d - 1..=d + 1 {
                        assert_eq!(super::distance_at_most(a, b, k), Ok((d <= k).then_some(d)));
                    }
                }
            }
        }
    }

    #[test]
    fn global_diagonal_after_a_one_sided_match() {
        let q = [0; 16384];
        let mut t = q;
        t[..320].fill(255);
        t[q.len() - 1] = 255;
        for (a, b) in [(&q, &t), (&t, &q)] {
            let mut proof = None;
            let first = dispatch::initial_budget(a.len());
            assert!(matches!(bidirectional(a, b, first, &mut proof), Probe::Hit(321)));
            assert_eq!(proof.and_then(|p| p.diagonal_score()), Some(321));
            for k in [320, 321, 384, usize::MAX] {
                assert_eq!(super::distance_at_most(a, b, k), Ok((k >= 321).then_some(321)));
            }
        }
        // A last conflicting byte invalidates the proof. Moving a zero
        // around the middle costs two gaps, just like substituting twice.
        let mut a = q;
        a[q.len() - 1] = 255;
        t[q.len() - 1] = 0;
        let mut proof = None;
        let result = bidirectional(&a, &t, dispatch::initial_budget(q.len()), &mut proof);
        assert!(proof.is_some_and(|p| p.diagonal_score().is_none()));
        assert!(matches!(result, Probe::Hit(321)));
        assert_eq!(super::distance_at_most(&a, &t, 320), Ok(None));
        assert_eq!(super::distance(&a, &t), Ok(321));
    }

    #[test]
    fn global_fronts_survive_one_interior_substitution() {
        // Neither end gets through its 33 substitutions in the first 32
        // edits. Sweep a further edit across both sides of a one-byte gap.
        // Each 255 costs an edit, so meeting at 68 is optimal.
        let q: Vec<_> = (0..1023).map(|i| (i % 251) as u8).collect();
        let mut t = q.clone();
        t[..33].fill(255);
        t[q.len() - 33..].fill(255);
        t.insert(q.len() / 2, 255);
        let first = dispatch::initial_budget(q.len());
        for i in 33..q.len() - 33 {
            let j = i + usize::from(i >= q.len() / 2);
            t[j] = 255;
            for (a, b) in [(&q, &t), (&t, &q)] {
                assert!(matches!(bidirectional(a, b, first, &mut None), Probe::Hit(68)), "edit at {i}");
            }
            t[j] = q[i];
        }
    }

    #[test]
    fn global_fronts_distinguish_spent_islands_from_a_matching_interior() {
        let island: Vec<_> = (0..400).map(|i| (i % 29) as u8).collect();
        let q = [&b"AC"[..], &island, &[b'G'; 220], &island, b"AC"].concat();
        let t = [&b"CA"[..], &island, &[b'T'; 220], &island, b"CA"].concat();
        let first = dispatch::initial_budget(q.len());
        // Extrapolating through the incompatible center keeps expanding
        // needlessly. The useful exact runs are already behind the fronts.
        assert!(matches!(bidirectional(&q, &t, first, &mut None), Probe::Switch(_)));

        let mut t = q.clone();
        let end = t.len() - 33;
        t[..33].fill(250);
        t[end..].fill(251);
        t[33..end].rotate_left(7);
        assert!(matches!(bidirectional(&q, &t, first, &mut None), Probe::Hit(d) if d <= 80));
    }
}
