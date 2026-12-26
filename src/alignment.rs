use crate::dispatch::{self, Probe};
use crate::{Alignment, Error, Op, Run, flank, infix, wavefront};
use rust_edlib::{AlignmentMode, GlobalProbe};
use std::ops::Range;

mod checkpoint;
mod trace;

/// Aligns the entire query to the entire target. For a score alone, use [`crate::distance`].
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
pub fn align(query: &[u8], target: &[u8]) -> Result<Alignment, Error> {
    unbounded::<false, false>(query, target)
}

/// Returns a global alignment if its exact score is at most `k` (inclusive).
/// `Ok(None)` proves that the distance exceeds `k`.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
pub fn align_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<Alignment>, Error> {
    search::<false, false>(query, target, Some(k), &mut Scratch::default())
}

/// Aligns the entire query to an optimal target prefix, possibly empty. Trailing
/// target bytes are free. For a score alone, use [`crate::prefix_distance`].
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
///
/// ```
/// use bitfront::{Op, Run, prefix_align};
/// let hit = prefix_align(b"ACGT", b"ATCGTzz")?;
/// assert_eq!((hit.score, hit.target), (1, 0..5));
/// assert_eq!(hit.runs, [Run { op: Op::Match, len: 1 },
///                      Run { op: Op::Delete, len: 1 }, // target-only T
///                      Run { op: Op::Match, len: 3 }]);
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn prefix_align(query: &[u8], target: &[u8]) -> Result<Alignment, Error> {
    unbounded::<true, false>(query, target)
}

/// Returns a [`prefix_align`] hit at or below `k` (inclusive), or `None` if every prefix costs more.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
pub fn prefix_align_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<Alignment>, Error> {
    search::<true, false>(query, target, Some(k), &mut Scratch::default())
}

/// Aligns the entire query to an optimal target suffix, possibly empty. Both
/// range and runs are in forward coordinates; the leading target flank is free.
/// For a score alone, use [`crate::suffix_distance`].
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
pub fn suffix_align(query: &[u8], target: &[u8]) -> Result<Alignment, Error> {
    unbounded::<true, true>(query, target)
}

/// Returns a [`suffix_align`] hit at or below `k` (inclusive), or `None` if every suffix costs more.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
pub fn suffix_align_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<Alignment>, Error> {
    search::<true, true>(query, target, Some(k), &mut Scratch::default())
}

/// Aligns the entire query to an optimal target substring, possibly empty.
/// Both target flanks are free. The half-open range uses original target
/// coordinates; runs are coalesced and in forward order. Tied spans are not
/// canonical. For the score and range without runs, use [`crate::infix_locate`].
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
pub fn infix_align(query: &[u8], target: &[u8]) -> Result<Alignment, Error> {
    Ok(infix_path(query, target, None, &mut Scratch::default())?.expect("an unbounded alignment has a path"))
}

/// Returns an optimal [`infix_align`] path if its score is at most `k`
/// (inclusive), or `None` if every target substring costs more.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
///
/// ```
/// let hit = bitfront::infix_align_at_most(b"ab", b"_ax_ab_", 1)?.unwrap();
/// assert_eq!((hit.score, hit.target), (0, 4..6));
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn infix_align_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<Alignment>, Error> {
    infix_path(query, target, Some(k), &mut Scratch::default())
}

pub(crate) fn infix_path(
    query: &[u8], target: &[u8], cutoff: Option<usize>, scratch: &mut Scratch,
) -> Result<Option<Alignment>, Error> {
    // The empty substring always fits at the query length. Let Myers grow
    // a narrow band rather than asking it to start at the full width.
    let cutoff = cutoff.filter(|&k| k < query.len());
    // Fixing the winning end leaves exactly the suffixes of this prefix.
    // None can cost less than the infix optimum, and at least one attains
    // it. Any such suffix already has the original target coordinates.
    infix::search(query, target, cutoff.unwrap_or(query.len()), |score, end| {
        search::<true, true>(query, &target[..end], Some(score), scratch)
    }, |known| {
        // Keep the backend's longest-suffix and run tie breaks. An extra
        // edit avoids its gap-only global shortcut when the optimal end
        // consumes exactly query.len() - score bytes.
        let (text, mode, bound) = match known {
            Some(end) => (&target[..end.consumed], AlignmentMode::Suffix, Some(end.score + 1)),
            None => (target, AlignmentMode::Infix, cutoff),
        };
        Alignment::from_edlib(rust_edlib::align_runs(query, text, mode, bound, &[]))
    })
}

fn unbounded<const ANCHORED: bool, const REVERSE: bool>(query: &[u8], target: &[u8]) -> Result<Alignment, Error> {
    Ok(search::<ANCHORED, REVERSE>(query, target, None, &mut Scratch::default())?
        .expect("an unbounded alignment has a path"))
}

const HISTORY_BYTES: usize = 256 * 1024;

// Dense rows and checkpoints use the same allocation, even on a restart.
// Scalar calls leave fronts on the stack; a worker also retains their row
// buffers, but only after the first checkpoint search.
#[derive(Default)]
pub(crate) struct Scratch {
    history: Vec<i32>,
    fronts: Option<Vec<wavefront::Front>>,
}

impl Scratch {
    pub(crate) fn reusable() -> Self {
        Self { history: Vec::new(), fronts: Some(Vec::new()) }
    }

    // Do not keep one-shot checkpoint capacity live across a backend restart.
    fn release_temporary_history(&mut self) {
        if self.fronts.is_none() { self.history = Vec::new(); }
    }
}

fn cached_fronts<const N: usize>(cache: &mut Option<Vec<wavefront::Front>>) -> Option<&mut [wavefront::Front; N]> {
    let fronts = cache.as_mut()?;
    for front in fronts.iter_mut().take(N) {
        front.reset();
    }
    if fronts.len() < N {
        fronts.try_reserve_exact(N - fronts.len()).ok()?;
        fronts.resize_with(N, wavefront::Front::new);
    }
    fronts.first_chunk_mut()
}

// The budget counts allocated offsets, not just live ones. Both traces
// restart on allocation failure or exhaustion; neither proves a cutoff miss.
fn reserve_history(slots: &mut Vec<i32>, need: usize) -> bool {
    let limit = checkpoint::HISTORY_REACHES;
    if need > limit { return false; }
    if need <= slots.capacity() { return true; }
    let capacity = need.max(2 * slots.capacity()).min(limit);
    if slots.try_reserve_exact(capacity - slots.len()).is_err() { return false; }
    if slots.capacity() > limit {
        // An oversized reservation must not survive into the next probe.
        *slots = Vec::new();
        return false;
    }
    true
}

pub(crate) fn push_run(runs: &mut Vec<Run>, op: Op, len: usize) -> Result<(), Error> {
    if len != 0 {
        if let Some(last) = runs.last_mut().filter(|r| r.op == op) {
            last.len += len;
        } else {
            runs.try_reserve(1)?;
            runs.push(Run { op, len });
        }
    }
    Ok(())
}

/// Undo one edit at an exact-score cell with both coordinates positive.
/// Some optimal last edit ends no later than the largest seed, and matches
/// from there to j. If the seed overshoots j, clip its predecessor along
/// the diagonal: shorter prefixes cost no more, and a cost below s-1 would
/// contradict optimality. Thus scoring's clamped reaches suffice for trace.
#[inline]
fn trace_edit(
    runs: &mut Vec<Run>, i: &mut i32, j: &mut i32, left: i32, center: i32, right: i32,
) -> Result<(), Error> {
    let (sub, del) = (center + 1, left + 1);
    let best = sub.max(del).max(right);
    let matched = (*j - best).max(0);
    debug_assert!(matched <= (*i).min(*j));
    let op = if sub == best { Op::Mismatch } else if right == best { Op::Insert } else { Op::Delete };
    push_run(runs, Op::Match, matched as usize)?;
    push_run(runs, op, 1)?;
    *i -= matched + i32::from(op != Op::Delete);
    *j -= matched + i32::from(op != Op::Insert);
    Ok(())
}

// Both backends trace only the trimmed core. Keep its framing in original
// coordinates so a suffix's free prefix can never leak into a run or range.
#[derive(Clone, Copy)]
struct Frame {
    prefix: usize,
    suffix: usize,
    target_len: usize,
}

impl Frame {
    fn span<const REVERSE: bool>(self, used: usize) -> Range<usize> {
        let length = self.prefix + used + self.suffix;
        if REVERSE { self.target_len - length..self.target_len } else { 0..length }
    }

    fn trace_runs(self, score: usize, shorter_core: usize) -> Result<Vec<Run>, Error> {
        const MAX_INITIAL_RUNS: usize = 64;
        // d edits separate at most d+1 match runs. Likewise, m bytes of the
        // shorter aligned span separate at most m+1 runs of longer-side gaps.
        let separators = score.min(self.prefix + shorter_core + self.suffix).min(MAX_INITIAL_RUNS / 2);
        let mut runs = Vec::new();
        runs.try_reserve_exact((2 * separators + 1).min(MAX_INITIAL_RUNS))?;
        Ok(runs)
    }

    fn finish<const REVERSE: bool>(
        self, score: usize, used: usize, backwards: bool, mut runs: Vec<Run>,
        emit: impl FnOnce(&mut Vec<Run>) -> Result<(), Error>,
    ) -> Result<Alignment, Error> {
        let (first, last) = if backwards { (self.suffix, self.prefix) } else { (self.prefix, self.suffix) };
        push_run(&mut runs, Op::Match, first)?;
        emit(&mut runs)?;
        push_run(&mut runs, Op::Match, last)?;
        if backwards {
            runs.reverse();
        }
        Ok(Alignment { score, target: self.span::<REVERSE>(used), runs })
    }

    fn single<const REVERSE: bool>(self, op: Op, len: usize) -> Result<Alignment, Error> {
        // One edit run between trimmed matches needs no coalescing.
        let used = if op == Op::Insert { 0 } else { len };
        let mut runs = Vec::new();
        let count = usize::from(self.prefix != 0) + usize::from(len != 0) + usize::from(self.suffix != 0);
        runs.try_reserve_exact(count)?;
        if self.prefix != 0 { runs.push(Run { op: Op::Match, len: self.prefix }); }
        if len != 0 { runs.push(Run { op, len }); }
        if self.suffix != 0 { runs.push(Run { op: Op::Match, len: self.suffix }); }
        Ok(Alignment { score: len, target: self.span::<REVERSE>(used), runs })
    }

    fn restore<const REVERSE: bool>(self, hit: Option<Alignment>) -> Result<Option<Alignment>, Error> {
        let Some(mut hit) = hit else { return Ok(None) };
        // The backend span is in the trimmed window, not the original target.
        hit.target = self.span::<REVERSE>(hit.target.len());
        // Each trimmed end borders a mismatch in the core, so neither added
        // match run can adjoin another match. Keep the backend's vector.
        let runs = &mut hit.runs;
        let extra = usize::from(self.prefix != 0) + usize::from(self.suffix != 0);
        runs.try_reserve_exact(extra)?;
        if self.prefix != 0 {
            runs.insert(0, Run { op: Op::Match, len: self.prefix });
        }
        if self.suffix != 0 {
            runs.push(Run { op: Op::Match, len: self.suffix });
        }
        Ok(Some(hit))
    }
}

pub(crate) fn search<const ANCHORED: bool, const REVERSE: bool>(
    query: &[u8], target: &[u8], cutoff: Option<usize>, scratch: &mut Scratch,
) -> Result<Option<Alignment>, Error> {
    let k = cutoff.unwrap_or(usize::MAX);
    let gap = if ANCHORED { query.len().saturating_sub(target.len()) } else { query.len().abs_diff(target.len()) };
    if gap > k {
        return Ok(None);
    }
    let mut frame = Frame { prefix: 0, suffix: 0, target_len: target.len() };
    if !ANCHORED || k == 0 {
        let exact = if !ANCHORED { target == query } else if REVERSE { target.ends_with(query) } else { target.starts_with(query) };
        if exact { return Alignment::exact(frame.span::<REVERSE>(query.len())).map(Some); }
        if k == 0 { return Ok(None); }
    }
    if ANCHORED && k == gap {
        // At the positive length gap only the whole target is long enough.
        return Alignment::from_edlib(rust_edlib::align_runs(query, target, AlignmentMode::Global, Some(k), &[]));
    }
    let (query, target) = if ANCHORED {
        let (q, t) = flank::trimmed_window::<REVERSE>(query, target, k);
        let pinned = query.len() - q.len();
        if REVERSE { frame.suffix = pinned } else { frame.prefix = pinned }
        (q, t)
    } else {
        (frame.prefix, frame.suffix) = wavefront::matching_ends(query, target);
        (&query[frame.prefix..query.len() - frame.suffix], &target[frame.prefix..target.len() - frame.suffix])
    };
    // A depleted flank query has an empty window. Any other empty side costs
    // precisely the mandatory gap already checked above.
    let single = match (query.len(), target.len()) {
        (0, n) => Some((Op::Delete, n)),
        (n, 0) => Some((Op::Insert, n)),
        (1, 1) => Some((Op::Mismatch, 1)), // The pinned match was trimmed.
        _ => None,
    };
    if let Some((op, len)) = single {
        return frame.single::<REVERSE>(op, len).map(Some);
    }
    let upper = if ANCHORED { query.len() } else { query.len().max(target.len()) };
    let limit = k.min(upper);
    let mut reached = usize::MAX;
    let leaf = trace::probe::<ANCHORED, REVERSE>(query, target, limit, frame, scratch, &mut reached)?;
    leaf.finish(limit, |hit| Ok(Some(hit)), |_| {
        scratch.release_temporary_history();
        // Trimmed matches cost nothing. A bound covering every possible
        // core score is vacuous, even if it was restrictive before trimming.
        longer_path::<ANCHORED, REVERSE>(query, target, frame, limit, cutoff.filter(|&k| k < upper), reached, scratch)
    })
}

fn longer_path<const ANCHORED: bool, const REVERSE: bool>(
    query: &[u8], target: &[u8], frame: Frame, limit: usize, cutoff: Option<usize>,
    reached: usize, scratch: &mut Scratch,
) -> Result<Option<Alignment>, Error> {
    let (n, m) = (query.len(), target.len());
    let mut global = None;
    let native = if !ANCHORED && !dispatch::skip_checkpoints(n, m) && wavefront::coordinates_fit(n, m)
        && !dispatch::skip_fronts(query, target, limit, reached)
    {
        let wide = dispatch::wide_cutoff(n, m, limit);
        global = (wide && n == m).then(|| GlobalProbe::new(query, target));
        if let Some(probe) = global.as_ref().filter(|probe| probe.diagonal_score().is_some()) {
            return frame.restore::<REVERSE>(Alignment::from_edlib(probe.align_runs(Some(limit)))?);
        }
        checkpoint::probe(query, target, limit, wide, frame, scratch, &mut global)?
    } else {
        Probe::Switch(None)
    };
    native.finish(limit, |hit| Ok(Some(hit)), |hint| {
        scratch.release_temporary_history();
        if !ANCHORED {
            match crate::partition::align(query, target, limit) {
                Probe::Hit(hit) => return frame.restore::<REVERSE>(Some(hit)),
                Probe::Exhausted { through } if through >= limit => return Ok(None),
                _ => {}
            }
            let probe = global.unwrap_or_else(|| GlobalProbe::new(query, target));
            let hit = Alignment::from_edlib(probe.resume_runs(cutoff, hint))?;
            return frame.restore::<REVERSE>(hit);
        }
        let restart = |bound| {
            let mode = if REVERSE { AlignmentMode::Suffix } else { AlignmentMode::Prefix };
            Alignment::from_edlib(rust_edlib::align_runs(query, target, mode, bound, &[]))
        };
        // A hit at a tighter bound is optimal. On a miss the original
        // cutoff still applies; don't try two bands of nearly equal width.
        if let Some(k) = hint.filter(|&k| k <= limit / 2) {
            if let Some(hit) = restart(Some(k))? {
                return frame.restore::<REVERSE>(Some(hit));
            }
        }
        frame.restore::<REVERSE>(restart(cutoff)?)
    })
}
