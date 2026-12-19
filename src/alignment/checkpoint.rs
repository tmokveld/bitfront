//! Keep the cheap, narrow rows, then save periodic checkpoints. Once we
//! know an endpoint (or the meeting point of two fronts), only the cone
//! of diagonals leading to it needs replay. A one-sided search can spend
//! the full history budget on its single front.

use super::{Alignment, Error, Frame, HISTORY_BYTES, Op, Run, Scratch, push_run, trace_edit};
use crate::dispatch::{self, Probe, TracePolicy};
use crate::wavefront::{Front, Shape, UNREACHABLE, advance, meeting};
use std::ops::ControlFlow::Break;

const EARLY: usize = 32;
type Small = [i32; EARLY * (EARLY + 4)];
const SHORT: usize = 16;
const LONG: usize = 64;
const TRANSITION: usize = 256;
const fn tile_size(stride: usize) -> usize {
    stride * (2 * stride + 3) // One guard at either end.
}
const PER_END: usize = (HISTORY_BYTES - 2 * size_of::<Small>() - tile_size(LONG) * size_of::<i32>())
    / (2 * size_of::<i32>());
pub(super) const HISTORY_REACHES: usize = 2 * PER_END;

// Keep replay cheap for short traces. As the front widens, trade some
// extra recomputation along the winning path for fewer saved diagonals.
// The transition is a multiple of both strides, so replay needs no index.
const fn stride(depth: usize) -> usize {
    if depth < TRANSITION { SHORT } else { LONG }
}

// First depth whose checkpoint a full-width front cannot save. We can reach
// this depth on both ends: step() saves on departure, not on arrival.
const FULL_DEPTH: usize = {
    let mut room = PER_END;
    let mut d = EARLY;
    while 2 * d + 1 <= room {
        room -= 2 * d + 1;
        d += stride(d);
    }
    d
};
const HISTORY_SCORE: usize = 2 * FULL_DEPTH;

// Score d has at most 2*d+1 offsets and four guard slots. The first d
// guarded rows occupy d*(d+4) slots, even when a rectangle clips their ends.
fn small_start(d: usize) -> usize {
    d * (d + 4) + 2
}

struct History {
    small: Small,
    saved: usize, // Offsets saved for this end, not both ends together.
}

struct Trail<'a> {
    front: &'a mut Front,
    history: History,
    depth: i32,
    upper: i32,
}

// Save on departure: even when stopping on a checkpoint, the last
// saved depth is strictly below the endpoint.
fn save(saved: &mut Vec<i32>, front: &Front) -> bool {
    let row = front.offsets();
    let need = saved.len() + row.len();
    if !super::reserve_history(saved, need) { return false; }
    saved.extend_from_slice(row);
    true
}

impl<'a> Trail<'a> {
    fn new(front: &'a mut Front) -> Self {
        let history = History { small: [UNREACHABLE; EARLY * (EARLY + 4)], saved: 0 };
        Self { front, history, depth: 0, upper: 0 }
    }

    fn step<const REVERSE: bool>(&mut self, q: &[u8], t: &[u8], saved: &mut Vec<i32>) -> bool {
        let depth = self.depth as usize;
        if depth < EARLY {
            let row = self.front.offsets();
            let start = small_start(depth);
            self.history.small[start..start + row.len()].copy_from_slice(row);
        } else if depth.is_multiple_of(stride(depth)) {
            self.history.saved += self.front.offsets().len();
            if self.history.saved > PER_END || !save(saved, self.front) { return false; }
        }
        self.depth += 1;
        self.front.expand::<REVERSE>(q, t, self.depth, Some(&mut self.upper)).is_ok()
    }
}

// (i,j) is reachable at exactly `depth`, but need not be the furthest cell on
// its diagonal (in particular on the reverse side of the meeting point).
// Keep the replay tile off the stack of paths held entirely in dense rows.
#[inline(never)]
fn rewind<'a, const REVERSE: bool>(
    q: &[u8], t: &[u8], mut checkpoint: impl FnMut(usize) -> &'a [i32],
    levels: std::ops::Range<i32>, (mut i, mut j): (i32, i32),
    band: impl Fn(i32) -> (i32, i32), runs: &mut Vec<Run>,
) -> Result<(i32, i32), Error> {
    let mut depth = levels.end;
    while depth > levels.start {
        let step = stride((depth - 1) as usize) as i32;
        let base = (depth - 1) / step * step;
        // At r edits from (i,j), only diagonals within r of j-i can
        // contribute. All three parents lie in the preceding, wider cone;
        // extending matches never leaves the diagonal.
        let radius = depth - base;
        let center = j - i;
        let origin = center - radius - 1; // Local slot zero is a guard.
        // Do not clear the large tile for each short interval.
        let (mut small, mut large);
        let tile = if step == SHORT as i32 {
            small = [UNREACHABLE; tile_size(SHORT)];
            &mut small[..]
        } else {
            large = [UNREACHABLE; tile_size(LONG)];
            &mut large[..]
        };
        let pitch = 2 * step as usize + 3;
        let (left, right) = band(base);
        let width = (right - left + 1) as usize;
        let row = checkpoint(width);
        let (lo, hi) = (left.max(center - radius), right.min(center + radius));
        let start = (lo - origin) as usize;
        let width = (hi - lo + 1) as usize;
        tile[start..start + width].copy_from_slice(&row[(lo - left) as usize..=(hi - left) as usize]);
        for d in 1..radius {
            let s = base + d;
            let r = radius - d;
            let (left, right) = band(s);
            let (lo, hi) = ((center - r).max(left), (center + r).min(right));
            let start = (lo - origin) as usize;
            let end = (hi - origin + 1) as usize;
            let (earlier, here) = tile.split_at_mut(d as usize * pitch);
            let prev = &earlier[earlier.len() - pitch..];
            let _ = advance::<false, REVERSE>(q, t, lo, &prev[start - 1..end + 1],
                &mut here[start..end], None);
        }
        for row in tile[..radius as usize * pitch].rchunks_exact(pitch) {
            if i == 0 || j == 0 {
                debug_assert_eq!(depth, i + j);
                return Ok((i, j));
            }
            let z = (j - i - origin) as usize;
            trace_edit(runs, &mut i, &mut j, row[z - 1], row[z], row[z + 1])?;
            depth -= 1;
        }
    }
    Ok((i, j))
}

fn replay<const REVERSE: bool>(
    q: &[u8], t: &[u8], history: &History, saved: &[i32], mut depth: i32, point: (i32, i32), runs: &mut Vec<Run>,
) -> Result<(), Error> {
    let (n, m) = (q.len() as i32, t.len() as i32);
    let (mut i, mut j) = point;
    if depth > EARLY as i32 {
        // At each depth both ends have the same clipped width. They append
        // forward then reverse, but a meeting can leave the last forward
        // checkpoint unpaired. Index each end by its own saved count.
        let mut remaining = history.saved;
        let checkpoint = |width: usize| {
            remaining -= width;
            let start = 2 * remaining + if REVERSE { width } else { 0 };
            &saved[start..start + width]
        };
        (i, j) = rewind::<REVERSE>(q, t, checkpoint, EARLY as i32..depth, point,
            |s| (-s.min(n), s.min(m)), runs)?;
        depth = EARLY as i32;
    }
    while depth != 0 {
        if i == 0 || j == 0 {
            return push_run(runs, if i == 0 { Op::Delete } else { Op::Insert }, (i + j) as usize);
        }
        depth -= 1;
        let z = (small_start(depth as usize) as i32 + (j - i) + depth.min(n)) as usize;
        let row = &history.small;
        trace_edit(runs, &mut i, &mut j, row[z - 1], row[z], row[z + 1])?;
    }
    debug_assert_eq!((i, j), (0, 0));
    Ok(())
}

// At this depth an unconstrained trace has used about 64 KiB. Keep
// that dense prefix, appending checkpoints to the same allocation.
pub(super) const DENSE: i32 = 128;

// A projection can only trigger a restart. Charge the clipped widths:
// a narrow deletion strip can stay cheap for thousands of edits.
fn likely_to_spill(shape: Shape, front: &Front, score: i32, mut room: usize) -> bool {
    let reached = front.furthest().max(1) as u64;
    let forecast = (shape.n as u64 * score as u64 / reached).min(shape.limit as u64);
    let mut depth = score;
    while (depth as u64) < forecast {
        let (lo, hi) = shape.band::<true>(depth);
        let width = (hi - lo + 1) as usize;
        if width > room { return true; }
        room -= width;
        depth += stride(depth as usize) as i32;
    }
    false
}

pub(super) fn resume<const ANCHORED: bool, const REVERSE: bool>(
    q: &[u8], t: &[u8], shape: Shape, frame: Frame, front: &mut Front, saved: &mut Vec<i32>, reuse: bool,
) -> Result<Probe<Alignment>, Error> {
    let prefix = saved.len();
    let mut inspect = 2 * DENSE;
    let end = shape.m - shape.n;
    for score in DENSE + 1..=shape.limit {
        let depth = (score - 1) as usize;
        if depth.is_multiple_of(stride(depth)) && !save(saved, front) {
            return Ok(Probe::Switch(None));
        }
        let (lo, hi) = shape.band::<ANCHORED>(score);
        let Ok(reached) = front.step::<ANCHORED, REVERSE>(q, t, lo, hi, None) else {
            return Ok(Probe::Switch(None));
        };
        let h = if ANCHORED {
            reached
        } else {
            ((lo..=hi).contains(&end) && front.offsets()[(end - lo) as usize] == shape.m).then_some(shape.m)
        };
        if let Some(h) = h {
            if !reuse { front.release_spill(); }
            let runs = frame.trace_runs(score as usize, shape.n.min(h) as usize)?;
            return frame.finish::<REVERSE>(score as usize, h as usize, !REVERSE, runs, |runs| {
                let (dense, sparse) = saved.split_at(prefix);
                let mut remaining = sparse.len();
                let checkpoint = |width: usize| {
                    remaining -= width;
                    &sparse[remaining..remaining + width]
                };
                let (i, j) = rewind::<REVERSE>(q, t, checkpoint, DENSE..score, (shape.n, h),
                    |s| shape.band::<ANCHORED>(s), runs)?;
                super::trace::traceback::<ANCHORED>(dense, shape, DENSE, j, i, runs)
            }).map(Probe::Hit);
        }
        if ANCHORED && score == inspect && score < shape.limit {
            if dispatch::switch_anchor::<true, REVERSE>(q, t, shape.limit as usize, score, front.offsets())
                || (front.offsets().len() >= EARLY
                    && likely_to_spill(shape, front, score, HISTORY_REACHES - saved.len()))
            {
                return Ok(Probe::Switch(None));
            }
            inspect = inspect.saturating_mul(2);
        }
    }
    Ok(Probe::Exhausted { through: shape.limit as usize })
}

// A late, dense handoff can leave a substitution-only middle. If the
// diagonal accounts for the observed matches, test for a strictly cheaper
// script without allocating Myers traceback history. Only a proven miss
// at h - 1 makes the h substitutions optimal.
fn diagonal_trace(q: &[u8], t: &[u8], limit: usize, matched: usize, frame: Frame) -> Result<Probe<Alignment>, Error> {
    let h = q.iter().zip(t).filter(|(x, y)| x != y).count();
    if h > limit || q.len() - h < matched { return Ok(Probe::Switch(None)); }
    // Matching ends were trimmed, so h is positive.
    match rust_edlib::distance_at_most(q, t, h - 1) {
        Ok(Some(d)) => Ok(Probe::Switch(Some(d))),
        Err(_) => Ok(Probe::Switch(None)), // Only speculative storage failed.
        Ok(None) => frame.finish::<false>(h, t.len(), false, Vec::new(), |runs| {
            for (x, y) in q.iter().zip(t) {
                push_run(runs, if x == y { Op::Match } else { Op::Mismatch }, 1)?;
            }
            Ok(())
        }).map(Probe::Hit),
    }
}

pub(super) fn probe<'a>(
    q: &'a [u8], t: &'a [u8], limit: usize, wide: bool, frame: Frame, scratch: &mut Scratch,
    global: &mut Option<rust_edlib::GlobalProbe<'a>>,
) -> Result<Probe<Alignment>, Error> {
    let (n, m) = (q.len() as i32, t.len() as i32);
    let reuse = scratch.fronts.is_some();
    let release = |forward: &mut Front, reverse: &mut Front| {
        if !reuse {
            forward.release_spill();
            reverse.release_spill();
        }
    };
    let mut local;
    let [forward, reverse] = match super::cached_fronts::<2>(&mut scratch.fronts) {
        Some(fronts) => fronts,
        None => { local = [Front::new(), Front::new()]; &mut local }
    };
    let (mut f, mut r) = (Trail::new(forward), Trail::new(reverse));
    let saved = &mut scratch.history;
    saved.clear();
    let mut inspect = dispatch::DENSITY_CHECK as usize;
    let mut policy = TracePolicy::new(q.len(), t.len(), limit, HISTORY_SCORE, wide);
    for score in 1..=limit {
        let room = if score % 2 == 1 { f.step::<false>(q, t, saved) } else { r.step::<true>(q, t, saved) };
        if !room {
            return Ok(Probe::Switch(None));
        }
        if f.upper >= m - r.upper {
            if let Some((z, j)) = meeting(f.front, r.front, m - n, m) {
                let i = j - z;
                // Only saved rows feed replay. Workers keep their fronts,
                // but temporary ones need not overlap the result allocation.
                release(f.front, r.front);
                let mut runs = frame.trace_runs(score, q.len().min(t.len()))?;
                replay::<false>(q, t, &f.history, saved, f.depth, (i, j), &mut runs)?;
                push_run(&mut runs, Op::Match, frame.prefix)?;
                runs.reverse();
                replay::<true>(q, t, &r.history, saved, r.depth, (n - i, m - j), &mut runs)?;
                push_run(&mut runs, Op::Match, frame.suffix)?;
                return Ok(Probe::Hit(Alignment { score, target: 0..frame.target_len, runs }));
            }
        }
        if score == inspect && score < limit {
            let reached = f.front.furthest() as u64 + r.front.furthest() as u64;
            if !wide && n == m && dispatch::try_diagonal(t.len(), score, reached) {
                // Retain even an inconclusive proof for the final handoff.
                let proof = global.get_or_insert_with(|| rust_edlib::GlobalProbe::new(q, t));
                if proof.diagonal_score().is_some() {
                    release(f.front, r.front);
                    scratch.release_temporary_history();
                    let hit = frame.restore::<false>(Alignment::from_edlib(proof.align_runs(Some(limit)))?)?;
                    return Ok(hit.map_or(Probe::Exhausted { through: limit }, Probe::Hit));
                }
            }
            if let Break(hint) = policy.inspect(q, t, score, reached) {
                // At least half the input appears matched, but under four
                // bytes per edit: the verification band is at most 3*score.
                let matched = reached.saturating_sub(score as u64);
                if n == m && reached < dispatch::TRACE_BYTES_PER_EDIT * score as u64 && 2 * matched >= m as u64 {
                    release(f.front, r.front);
                    scratch.release_temporary_history();
                    return diagonal_trace(q, t, limit, matched as usize, frame);
                }
                return Ok(Probe::Switch(hint));
            }
            inspect = inspect.saturating_mul(2);
        }
    }
    Ok(Probe::Exhausted { through: limit })
}

#[cfg(test)]
mod tests {
    use super::{Frame, Probe, Scratch, probe};

    #[test]
    fn noisy_ends_do_not_evict_a_traceable_middle() {
        const N: usize = 10_001;
        let q: Vec<_> = (0..N).map(|i| (i % 251) as u8).collect();
        let mut scratch = Scratch::reusable();
        // One spacing overpredicts the history limit, the other the runtime cost.
        for (end, spacing, shift) in [(400, 5, 0), (400, 5, 7), (400, 8, 0), (400, 8, 7), (640, 4, 7)] {
            let mut t = q.clone();
            t[end..N - end].rotate_left(shift);
            for i in (0..end).step_by(spacing) {
                t[i] = 255;
                t[N - 1 - i] = 255;
            }
            for (q, t) in [(&q, &t), (&t, &q)] {
                let frame = Frame { prefix: 0, suffix: 0, target_len: t.len() };
                let result = probe(q, t, N, false, frame, &mut scratch, &mut None).unwrap();
                assert!(matches!(result, Probe::Hit(hit) if hit.score <= 2 * (end / spacing + shift)));
            }
        }
    }

    #[test]
    fn dense_ends_can_meet_just_past_the_first_checkpoint() {
        let middle: Vec<_> = (0..4096).map(|i| (i % 251) as u8).collect();
        let q = [&[252; 33][..], &middle, &[253; 33]].concat();
        let mut scratch = Scratch::reusable();
        for drift in [0, 7] {
            let t = [&vec![254; 33 + drift][..], &middle, &[255; 34]].concat();
            let frame = Frame { prefix: 0, suffix: 0, target_len: t.len() };
            let result = probe(&q, &t, t.len(), false, frame, &mut scratch, &mut None).unwrap();
            assert!(matches!(result, Probe::Hit(hit) if hit.score == 67 + drift));
        }
    }

    #[test]
    fn global_checkpoints_survive_one_interior_substitution() {
        use crate::tests::oracle::{Anchor, replay};

        // Independent shifts on either side of the core. A substitution
        // anywhere in the matching run should not evict both histories.
        let middle: Vec<_> = (0..1024).map(|i| (i % 251) as u8).collect();
        let q = [&[252; 33][..], &middle, &[253; 33]].concat();
        let mut t = [&[254; 38][..], &middle, &[255; 34]].concat();
        let frame = Frame { prefix: 0, suffix: 0, target_len: t.len() };
        let mut scratch = Scratch::reusable();
        for i in (0..middle.len()).step_by(23) {
            t[38 + i] = 255;
            let Probe::Hit(hit) = probe(&q, &t, t.len(), false, frame, &mut scratch, &mut None).unwrap() else {
                panic!("lost the trace with one edit at {i}");
            };
            // Each 254 or 255 in the target requires an edit.
            replay(Anchor::Global, &q, &t, &hit, 73);
            t[38 + i] = middle[i];
        }
    }

    #[test]
    fn exhausted_bound_is_a_miss_even_at_a_density_checkpoint() {
        let (q, t) = ([b'A'; 1024], [b'C'; 1024]);
        let frame = Frame { prefix: 0, suffix: 0, target_len: t.len() };
        let result = probe(&q, &t, 64, false, frame, &mut Scratch::default(), &mut None);
        assert!(matches!(result, Ok(Probe::Exhausted { through: 64 })));
    }
}
