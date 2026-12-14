//! Enumerate qualifying ends without collecting paths or rescanning a search tree.

use crate::dispatch::Endpoint;
use crate::infix::MIN_INDEX;
use crate::seed::{Index, MAX_SEEDS, prefer_nine};
use crate::Error;
use rust_edlib::InfixQuery;
use std::ops::ControlFlow::{self, Break, Continue};

mod batch;
mod packed;

pub use batch::InfixBatch;
pub(crate) use batch::BatchIndex;

/// Visits `(end, score)` in increasing order for every target end whose
/// minimum suffix distance from `query` is at most `k`. `end` is exclusive;
/// the score is the distance to the best suffix of `target[..end]`.
/// Overlaps and ties are included. End zero qualifies if `k >= query.len()`.
///
/// For just one best hit use [`crate::infix_locate_at_most`]. To recover
/// a path at a reported end use [`crate::suffix_align_at_most`] on its prefix.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if the search dimensions or buffers cannot be accommodated.
///
/// ```
/// let mut hits = Vec::new();
/// bitfront::infix_endpoints_at_most(b"abc", b"_abc_", 1, |end, score| hits.push((end, score)))?;
/// assert_eq!(hits, [(3, 1), (4, 0), (5, 1)]);
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn infix_endpoints_at_most(
    query: &[u8], target: &[u8], k: usize, mut visit: impl FnMut(usize, usize),
) -> Result<(), Error> {
    scan(query, target, k, |end, score| {
        visit(end, score);
        Continue(())
    })
}

/// Search two queries against the same target, sharing the seed scan when possible.
///
/// Calls `visit(query_index, end, score)` with the same results as two independent
/// [`infix_endpoints_at_most`] searches. Ends increase within each query; the
/// two streams may interleave. Supply both byte strings explicitly, for example
/// a pattern and its reverse complement.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if the search dimensions or buffers cannot be accommodated.
///
/// ```
/// let mut hits = [Vec::new(), Vec::new()];
/// bitfront::infix_pair_endpoints_at_most([b"ab", b"ba"], b"ababa", 0,
///     |i, end, score| hits[i].push((end, score)))?;
/// assert_eq!(hits, [vec![(2, 0), (4, 0)], vec![(3, 0), (5, 0)]]);
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn infix_pair_endpoints_at_most(
    queries: [&[u8]; 2], target: &[u8], k: usize, mut visit: impl FnMut(usize, usize, usize),
) -> Result<(), Error> {
    let n = queries[0].len();
    if n != queries[1].len() || !packed::eligible(n, target.len(), k) {
        for (i, query) in queries.into_iter().enumerate() {
            infix_endpoints_at_most(query, target, k, |end, score| visit(i, end, score))?;
        }
        return Ok(());
    }
    let profiles = [
        InfixQuery::new(queries[0]).map_err(Error::from_edlib)?,
        InfixQuery::new(queries[1]).map_err(Error::from_edlib)?,
    ];
    indexed(queries, profiles, target, k, |i, end, score| {
        visit(i, end, score);
        Continue(())
    })
}

// Ends arrive in order, so only a strictly lower score can improve the winner.
pub(crate) fn best_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<Endpoint>, Error> {
    if k == 0 {
        return Ok(memchr::memmem::find(target, query).map(|start| Endpoint {
            score: 0,
            consumed: start + query.len(),
        }));
    }
    let mut best: Option<Endpoint> = None;
    scan(query, target, k, |consumed, score| {
        if best.as_ref().is_none_or(|b| score < b.score) {
            best = Some(Endpoint { score, consumed });
        }
        if score == 0 { Break(()) } else { Continue(()) }
    })?;
    Ok(best)
}

type Verify<'a> = dyn FnMut(usize, usize) -> bool + 'a;

fn scan(
    query: &[u8], target: &[u8], k: usize, mut visit: impl FnMut(usize, usize) -> ControlFlow<()>,
) -> Result<(), Error> {
    let n = query.len();
    if n.saturating_sub(target.len()) > k { return Ok(()); }
    let mut prepared = InfixQuery::new(query).map_err(Error::from_edlib)?;
    if k >= n {
        return prepared.endpoints_at_most(target, k, visit).map(|_| ()).map_err(Error::from_edlib);
    }

    indexed([query], [prepared], target, k, |_, end, score| visit(end, score))
}

fn indexed<const N: usize>(
    queries: [&[u8]; N], mut profiles: [InfixQuery<'_>; N], target: &[u8], k: usize,
    mut visit: impl FnMut(usize, usize, usize) -> ControlFlow<()>,
) -> Result<(), Error> {
    // Each profile retains its scratch band. History may overlap between
    // candidate windows, but their owned ends never do.
    let n = queries[0].len();
    let mut flow = Ok(Continue(()));
    let mut verify = |i: usize, first: usize, last: usize| {
        let start = first.saturating_sub(n + k);
        flow = profiles[i].endpoints_at_most(&target[start..last], k, |end, score| {
            if start + end < first { Continue(()) } else { visit(i, start + end, score) }
        });
        matches!(flow, Ok(Continue(())))
    };
    if N == 2 || packed::eligible(n, target.len(), k) {
        packed::ranges(queries, target, k, &mut verify);
    } else {
        ranges(queries[0], target, k, &mut |first, last| verify(0, first, last));
    }
    flow.map(|_| ()).map_err(Error::from_edlib)
}

fn ranges(query: &[u8], target: &[u8], k: usize, verify: &mut Verify<'_>) {
    let count = k + 1;
    if target.len() < MIN_INDEX || count > MAX_SEEDS {
        verify(1, target.len());
        return;
    }
    match query.len() / count {
        16.. => filtered(&Index::<16>::new(query, count), target, k, verify),
        9..=15 if prefer_nine(query, count) => {
            filtered(&Index::<9, 6, 4096>::new(query, count), target, k, verify)
        }
        8..=15 => filtered(&Index::<8, 6, 4096>::new(query, count), target, k, verify),
        7 => filtered(&Index::<7, 4>::new(query, count), target, k, verify),
        6 => filtered(&Index::<6, 4>::new(query, count), target, k, verify),
        5 => filtered(&Index::<5, 4>::new(query, count), target, k, verify),
        _ => { verify(1, target.len()); }
    }
}

// `remaining` counts query bytes from the start of this seed through EOF.
// Each indel, even inside a one-edit spelling, shifts the predicted end
// by one at most. The end must also include the observed target bytes.
#[inline]
fn end_bounds(seed: std::ops::Range<usize>, remaining: usize, k: usize, last: usize) -> (usize, usize) {
    let center = seed.start + remaining;
    (center.saturating_sub(k).max(seed.end), center.saturating_add(k).min(last))
}

// Seeds can arrive out of diagonal order. Flush only when a seed starts
// at or past `last`. Even if a later seed starts earlier (another phase
// of the same probe), it must include a probed byte at or past `last`,
// so its exclusive end cannot belong to the flushed interval.
#[derive(Clone, Copy)]
struct Pending {
    first: usize,
    last: usize,
    through: usize,
}

impl Pending {
    fn new(through: usize) -> Self {
        Self { first: usize::MAX, last: 0, through }
    }

    fn push(&mut self, j: usize, lo: usize, hi: usize, verify: &mut Verify<'_>) -> bool {
        if lo > hi || hi <= self.through { return true; }
        if self.last != 0 && j >= self.last {
            if !verify(self.first, self.last) { return false; }
            self.through = self.last;
            self.first = lo;
        } else {
            self.first = self.first.min(lo.max(self.through + 1));
        }
        self.last = self.last.max(hi);
        true
    }

    fn finish(self, complete: bool, end: usize, verify: &mut Verify<'_>) -> bool {
        if !complete {
            // Collision budget exhausted. Never replay an already emitted end.
            self.through == end || verify(self.through + 1, end)
        } else {
            self.last == 0 || verify(self.first, self.last)
        }
    }
}

fn filtered<const LEN: usize, const KEY: usize, const BUCKETS: usize>(
    index: &Index<'_, LEN, KEY, BUCKETS>, target: &[u8], k: usize, verify: &mut Verify<'_>,
) {
    let n = index.query.len();
    let mut pending = Pending::new(0);
    let mut stopped = false;
    let complete = index.scan(target, |q, j| {
        let (lo, hi) = end_bounds(j..j + LEN, n - q, k, target.len());
        stopped = !pending.push(j, lo, hi, verify);
        !stopped
    });
    if !stopped { pending.finish(complete, target.len(), verify); }
}
