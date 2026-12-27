use std::mem::size_of;

use crate::dispatch::{self, Probe};
use crate::wavefront::{Front, Shape, UNREACHABLE, advance, coordinates_fit};

use super::{Alignment, Error, Frame, HISTORY_BYTES, Op, Run, Scratch, checkpoint, push_run, trace_edit};

const GUARDS: usize = 4;
const INLINE_SCORE: i32 = 32;
// Rows 0..=s have at most (s+1)^2 live cells, plus four guards per row.
const INLINE_REACHES: usize = (INLINE_SCORE as usize + 1) * (INLINE_SCORE as usize + 1 + GUARDS);
// Even the widest dense trace fits the checkpoint allocation. Keeping its
// high-water capacity during the inline probe is within the same byte cap.
const _: () = {
    let rows = checkpoint::DENSE as usize + 1;
    assert!(rows * (rows + GUARDS) <= checkpoint::HISTORY_REACHES);
    assert!(INLINE_REACHES + checkpoint::HISTORY_REACHES <= HISTORY_BYTES / size_of::<i32>());
};

fn global_history_fits(limit: i32, gap: i32) -> bool {
    if limit <= INLINE_SCORE {
        return true;
    }
    let limit = limit as u64;
    let slack = limit - gap as u64;
    // The endpoint cone is bounded by min(2*s, 2*(limit-s), slack) + 1.
    // Start with its widest row everywhere. At each end subtract the
    // positive terms slack, slack-2, ...; their sum is taper*(slack+1-taper).
    let taper = slack.div_ceil(2);
    let slots = (limit + 1) * (slack + 1 + GUARDS as u64) - 2 * taper * (slack + 1 - taper);
    slots <= INLINE_REACHES as u64
}

pub(super) fn traceback<const ANCHORED: bool>(
    mut history: &[i32],
    shape: Shape,
    score: i32,
    mut h: i32,
    mut v: i32,
    runs: &mut Vec<Run>,
) -> Result<(), Error> {
    // Bounds depend only on the score, so no row headers are needed.
    for s in (0..score).rev() {
        if h == 0 || v == 0 {
            break;
        }
        let (lo, hi) = shape.band::<ANCHORED>(s);
        let (earlier, row) = history.split_at(history.len() - ((hi - lo) as usize + 1 + GUARDS));
        history = earlier;
        let index = (h - v - lo + 2) as usize;
        let [left, center, right] = row[index - 1..index + 2] else { unreachable!() };
        trace_edit(runs, &mut v, &mut h, left, center, right)?;
    }
    debug_assert!(h == 0 || v == 0);
    push_run(runs, Op::Insert, v as usize)?;
    push_run(runs, Op::Delete, h as usize)?;
    Ok(())
}

#[inline]
pub(super) fn probe<const ANCHORED: bool, const REVERSE: bool>(
    q: &[u8],
    t: &[u8],
    limit: usize,
    frame: Frame,
    scratch: &mut Scratch,
    reached: &mut usize,
) -> Result<Probe<Alignment>, Error> {
    if !coordinates_fit(q.len(), t.len()) {
        return Ok(Probe::Switch(None));
    }
    let mut shape = Shape { n: q.len() as i32, m: t.len() as i32, limit: limit as i32 };
    if !ANCHORED {
        // Global trimming preserves the length gap already checked by search.
        let gap = (shape.m - shape.n).abs();
        debug_assert!(gap <= shape.limit);
        if !global_history_fits(shape.limit, gap) {
            if gap > INLINE_SCORE && gap < shape.n.min(shape.m) {
                // Near the length bound, use the narrow cone directly. For
                // a looser cutoff, first try a few edits beyond a long gap.
                if shape.limit - gap > INLINE_SCORE {
                    shape.limit = gap + dispatch::GAP_SLACK as i32;
                }
                return wavefront::<false, false, true>(q, t, shape, frame, scratch, &mut 0);
            }
            // A reduced cone can certify a hit, never a miss at the original
            // cutoff. Skip the leaf entirely if its endpoint is out of reach.
            shape.limit = dispatch::EARLY_CHECK.min(INLINE_SCORE);
            if gap > shape.limit {
                return Ok(Probe::Switch(None));
            }
        }
    }
    wavefront::<ANCHORED, REVERSE, ANCHORED>(q, t, shape, frame, scratch, reached)
}

#[inline(never)]
fn wavefront<const ANCHORED: bool, const REVERSE: bool, const SPILL: bool>(
    q: &[u8], t: &[u8], shape: Shape, frame: Frame, scratch: &mut Scratch, furthest: &mut usize,
) -> Result<Probe<Alignment>, Error> {
    let end = shape.m - shape.n;
    let mut inline = [UNREACHABLE; INLINE_REACHES];
    let spill = &mut scratch.history;
    if SPILL { spill.clear(); }
    inline[2] = 0; // The first core bytes differ in traversal order.
    let (mut prev_start, mut prev_lo, mut start) = (0, 0, 1 + GUARDS);
    let mut inspect = dispatch::DENSITY_CHECK;
    let mut chunks = false;

    for score in 1..=shape.limit {
        let (lo, hi) = shape.band::<ANCHORED>(score);
        let width = (hi - lo) as usize + 1;
        let stop = start + width + GUARDS;
        let history = if !SPILL || stop <= INLINE_REACHES {
            &mut inline[..stop]
        } else {
            if !super::reserve_history(spill, stop.max(2 * INLINE_REACHES)) {
                return Ok(Probe::Switch(None));
            }
            if spill.is_empty() {
                spill.extend_from_slice(&inline[..start]);
            }
            spill.resize(stop, UNREACHABLE);
            &mut spill[..]
        };
        let (prev, curr) = history.split_at_mut(start);
        // A row boundary moves by at most one diagonal per edit. Two
        // sentinel cells on each side keep every three-way seed in bounds.
        let first = prev_start + (lo - prev_lo + 1) as usize;
        let source = &prev[first..first + width + 2];
        let row = &mut curr[2..2 + width];
        let reached = if ANCHORED && chunks {
            advance::<true, REVERSE, true>(q, t, lo, source, row, None)
        } else {
            advance::<ANCHORED, REVERSE, false>(q, t, lo, source, row, None)
        };
        let h = if ANCHORED {
            reached
        } else {
            ((lo..=hi).contains(&end) && row[(end - lo) as usize] == shape.m).then_some(shape.m)
        };
        if let Some(h) = h {
            let runs = frame.trace_runs(score as usize, shape.n.min(h) as usize)?;
            return frame.finish::<REVERSE>(score as usize, h as usize, !REVERSE, runs, |runs| {
                traceback::<ANCHORED>(prev, shape, score, h, shape.n, runs)
            }).map(Probe::Hit);
        }
        // Sample only once, after the first few narrow rows. Either
        // comparison loop stops at the same byte on every diagonal.
        if ANCHORED && score == 16 {
            chunks = crate::wavefront::long_runs(source, row);
        }
        if ANCHORED && score == inspect && score < shape.limit {
            if dispatch::switch_anchor::<true, REVERSE>(q, t, shape.limit as usize, score, row) {
                return Ok(Probe::Switch(None));
            }
            inspect *= 2;
        }
        if SPILL && score == checkpoint::DENSE && score < shape.limit {
            let reuse = scratch.fronts.is_some();
            let mut local;
            let front = match super::cached_fronts::<1>(&mut scratch.fronts) {
                Some([front]) => front,
                None => { local = Front::new(); &mut local }
            };
            if front.seed(lo, row).is_err() { return Ok(Probe::Switch(None)); }
            if spill.is_empty() {
                if !super::reserve_history(spill, start) {
                    return Ok(Probe::Switch(None));
                }
                spill.extend_from_slice(&inline[..start]);
            } else {
                spill.truncate(start);
            }
            return checkpoint::resume::<ANCHORED, REVERSE>(q, t, shape, frame, front, spill, reuse);
        }
        if !ANCHORED && score == shape.limit { *furthest = row.iter().copied().max().map_or(0, |h| h.max(0) as usize); }
        (prev_start, prev_lo, start) = (start, lo, stop);
    }
    Ok(Probe::Exhausted { through: shape.limit as usize })
}
