//! Enumerate qualifying ends without collecting paths or rescanning a search tree.

use crate::dispatch::{Endpoint, Probe};
use crate::infix::MIN_INDEX;
use crate::seed::{Index, MAX_SEEDS, prefer_nine};
use crate::Error;
use rust_edlib::InfixQuery;
use std::ops::ControlFlow::{self, Break, Continue};

mod batch;
mod packed;
mod short;
mod striped;
mod suffix;

pub use batch::InfixBatch;
pub(crate) use batch::{AnchorLayout, BatchIndex};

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
    plan(query.len(), target.len(), k).scan(query, target, k, |end, score| {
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
    indexed(Filter::Packed, queries, profiles, target, k, |i, end, score| {
        visit(i, end, score);
        Continue(())
    })
}

pub(crate) fn best_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<Endpoint>, Error> {
    plan(query.len(), target.len(), k).best(query, target, k)
}

type Verify<'a> = dyn FnMut(usize, usize) -> bool + 'a;

// Only filters can hand off verification windows. Dense scans own the
// entire result stream, including end zero at saturated cutoffs.
enum Plan {
    Exact,
    Short,
    Dense,
    Striped,
    Indexed(Filter),
}

enum Filter {
    Packed,
    Projected,
    Suffix(usize),
    Seeds(usize),
    Paired(usize),
}

fn plan(n: usize, m: usize, k: usize) -> Plan {
    if n == 0 { return Plan::Dense; }
    if k == 0 { return Plan::Exact; }
    if short::eligible(n, m, k) { return Plan::Short; }
    if packed::eligible(n, m, k) { return Plan::Indexed(Filter::Packed); }

    let k = k.min(n);
    let seed = n / (k + 1);
    let paired = n > 64 && k < MAX_SEEDS && paired_seed(n, m, k + 1, seed);
    // Six- and seven-byte seeds have a selective six-byte key only when
    // paired. Keep the cheap two-seed case and wider strides.
    if m >= suffix::MIN && seed < 8 && !(seed >= 6 && (k == 1 || paired)) {
        if suffix::eligible(n, k) { return Plan::Indexed(Filter::Projected); }
        let width = striped::width(n, k);
        if striped::eligible(width, m) {
            return if width == n { Plan::Striped } else { Plan::Indexed(Filter::Suffix(width)) };
        }
    }
    if m < MIN_INDEX || k >= MAX_SEEDS || seed < 5 { return Plan::Dense; }
    // At 64 five-byte seeds, four-byte probes average one matching
    // phase per two lookups even on uniform DNA. Avoid double work.
    if paired && seed == 5 && k >= 64 { return Plan::Dense; }
    Plan::Indexed(if paired { Filter::Paired(seed) } else { Filter::Seeds(seed) })
}

impl Plan {
    // Ends arrive in order, so only a strictly lower score improves the winner.
    fn best(self, query: &[u8], target: &[u8], k: usize) -> Result<Option<Endpoint>, Error> {
        if k == 0 {
            return Ok(memchr::memmem::find(target, query).map(|start| Endpoint {
                score: 0,
                consumed: start + query.len(),
            }));
        }
        let mut best: Option<Endpoint> = None;
        self.scan(query, target, k, |consumed, score| {
            if best.as_ref().is_none_or(|b| score < b.score) {
                best = Some(Endpoint { score, consumed });
            }
            if score == 0 { Break(()) } else { Continue(()) }
        })?;
        Ok(best)
    }

    fn scan(
        self, query: &[u8], target: &[u8], k: usize, mut visit: impl FnMut(usize, usize) -> ControlFlow<()>,
    ) -> Result<(), Error> {
        let n = query.len();
        if n.saturating_sub(target.len()) > k { return Ok(()); }
        let (filter, start) = match self {
            Self::Exact => {
                let Some(start) = short::exact(query, target, |j| visit(j + n, 0)) else {
                    return Ok(());
                };
                (Filter::Seeds(n), start)
            }
            Self::Short => return short::windows(query, target, k, visit),
            // On uniform text, deleting every nonmatching query byte
            // attains the lower bound imposed by the available copies.
            _ if target.len() >= suffix::MIN && target[1..] == target[..target.len() - 1] => {
                let copies = query.iter().filter(|&&b| b == target[0]).count();
                if n - copies <= k {
                    for end in n.saturating_sub(k)..=target.len() {
                        if visit(end, n - end.min(copies)).is_break() { break; }
                    }
                }
                return Ok(());
            }
            Self::Striped => {
                let _ = striped::scan(query, target, k, &mut visit);
                return Ok(());
            }
            Self::Dense => {
                return InfixQuery::new(query).map_err(Error::from_edlib)?
                    .endpoints_at_most(target, k, visit).map(|_| ()).map_err(Error::from_edlib);
            }
            Self::Indexed(filter) => (filter, 0),
        };
        let prepared = InfixQuery::new(query).map_err(Error::from_edlib)?;
        indexed(filter, [query], [prepared], &target[start..], k, |_, end, score| {
            visit(start + end, score)
        })
    }
}

// After an inconclusive wavefront probe, spend another pass only on
// selective paired seeds. Keep the geometry that justified the retry.
pub(crate) fn paired_retry(query: &[u8], target: &[u8], k: usize) -> Result<Probe<Endpoint>, Error> {
    let choice = plan(query.len(), target.len(), k);
    if !matches!(choice, Plan::Indexed(Filter::Paired(6..=9))) {
        return Ok(Probe::Switch(None));
    }
    Ok(choice.best(query, target, k)?.map_or(Probe::Exhausted { through: k }, Probe::Hit))
}

fn indexed<const N: usize>(
    filter: Filter, queries: [&[u8]; N], mut profiles: [InfixQuery<'_>; N], target: &[u8], k: usize,
    mut visit: impl FnMut(usize, usize, usize) -> ControlFlow<()>,
) -> Result<(), Error> {
    // Each profile retains its scratch band. History may overlap between
    // candidate windows, but their owned ends never do.
    let n = queries[0].len();
    let mut flow = Ok(Continue(()));
    let mut verify = |i: usize, first: usize, last: usize| {
        let start = first.saturating_sub(n + k);
        let text = &target[start..last];
        let mut report = |end, score| {
            if start + end < first { Continue(()) } else { visit(i, start + end, score) }
        };
        // A dense handoff may span a whole tile. Small windows are cheaper
        // to score with the existing profile than to restart all stripes.
        flow = if striped::eligible(n, text.len()) {
            Ok(striped::scan(queries[i], text, k, &mut report))
        } else {
            profiles[i].endpoints_at_most(text, k, report)
        };
        matches!(flow, Ok(Continue(())))
    };
    let query = queries[0];
    let mut one = |a, b| verify(0, a, b);
    match filter {
        Filter::Packed => packed::ranges(queries, target, k, &mut verify),
        Filter::Projected => suffix::ranges(query, target, k, &mut one),
        Filter::Suffix(width) => striped::ranges(query, target, k, width, &mut one),
        Filter::Seeds(width) => ranges(query, target, k, width, &mut one),
        Filter::Paired(9) => paired::<9, 6, 4096>(query, target, k, &mut one),
        Filter::Paired(8) => paired::<8, 6, 4096>(query, target, k, &mut one),
        Filter::Paired(7) => paired::<7, 6, 4096>(query, target, k, &mut one),
        Filter::Paired(6) => paired::<6, 6, 4096>(query, target, k, &mut one),
        Filter::Paired(5) => paired::<5, 4, 1024>(query, target, k, &mut one),
        Filter::Paired(_) => unreachable!(),
    }
    flow.map(|_| ()).map_err(Error::from_edlib)
}

// Only the packed filter shares target probes across two queries.
pub(crate) use packed::eligible as shares_probes;

// Allow for two profile restarts when switching between literal and IUPAC scoring.
pub(crate) fn literal_run(n: usize, m: usize, k: usize) -> Option<usize> {
    match plan(n, m, k) {
        Plan::Indexed(Filter::Packed) => Some(2 * MIN_INDEX),
        Plan::Indexed(Filter::Projected) => Some(suffix::MIN),
        Plan::Indexed(Filter::Suffix(width)) => Some(striped::minimum(width)),
        Plan::Striped => Some(striped::minimum(n)),
        _ => None,
    }
}

// Above nine bytes the ordinary wide-stride scan is already selective.
// Don't shorten a seed to complete the last pair: that can quadruple
// anchor frequency on DNA and require a narrower probe stride too.
fn paired_seed(n: usize, m: usize, count: usize, width: usize) -> bool {
    // Six- and seven-byte seeds switch from four-byte keys to six.
    // On DNA, expect count*m / 4^4 old hits. Clearing 3K extra heads
    // only pays once those hits average about one per 64 extra heads.
    (5..=9).contains(&width) && width == n / count.next_multiple_of(2)
        && (!matches!(width, 6 | 7) || count.saturating_mul(m) >= 3 * 1024 * 256 / 64)
}

fn ranges(query: &[u8], target: &[u8], k: usize, width: usize, verify: &mut Verify<'_>) {
    let count = k + 1;
    match width {
        16.. => filtered(&Index::<16>::new(query, count), target, k, verify),
        9..=15 if prefer_nine(query, count) => {
            filtered(&Index::<9, 6, 4096>::new(query, count), target, k, verify)
        }
        8..=15 => filtered(&Index::<8, 6, 4096>::new(query, count), target, k, verify),
        7 => filtered(&Index::<7, 4>::new(query, count), target, k, verify),
        6 => filtered(&Index::<6, 4>::new(query, count), target, k, verify),
        5 => filtered(&Index::<5, 4>::new(query, count), target, k, verify),
        _ => unreachable!(),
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

// A pair with 0 or 1 edits supplies 2 or 1 intact seeds, each with a
// partner within one anchored edit. Thus at least count - k seeds support
// any qualifying end, even if some pairs have two or more edits.
fn paired<const LEN: usize, const KEY: usize, const BUCKETS: usize>(
    query: &[u8], target: &[u8], k: usize, verify: &mut Verify<'_>,
) {
    let count = (query.len() / LEN).min(MAX_SEEDS) & !1;
    let index = Index::<LEN, KEY, BUCKETS>::new(query, count);
    let mut pending = Pending::new(0);
    let mut stopped = false;
    let mut paid_until = 0;
    let mut support = 0;
    let complete = index.scan(target, |id, seed, j| {
        let after = j + seed.len();
        let peer = &index.query[index.bounds(id ^ 1)];
        if !packed::supports_peer(id, peer, target, j..after) { return true; }
        // Allow eight in a burst, then at most one approval per four
        // bytes, the narrowest key. A repeat restarts only unreported ends.
        if paid_until > j + 32 { return false; }
        paid_until = paid_until.max(j) + 4;
        let (lo, hi) = end_bounds(j..after, query.len() - seed.start, k, target.len());
        // Every true supporting interval contains the same end. Don't
        // test the quorum until all possible anchors have passed it.
        // Keep an extra alignment span to merge overlapping verification.
        stopped = !pending.push(j.saturating_sub(query.len() + k), lo, hi, &mut |a, b| {
            std::mem::take(&mut support) < count - k || verify(a, b)
        });
        support += 1;
        !stopped
    });
    if !stopped && (!complete || support >= count - k) {
        pending.finish(complete, target.len(), verify);
    }
}

fn filtered<const LEN: usize, const KEY: usize, const BUCKETS: usize>(
    index: &Index<'_, LEN, KEY, BUCKETS>, target: &[u8], k: usize, verify: &mut Verify<'_>,
) {
    let n = index.query.len();
    let mut pending = Pending::new(0);
    let mut stopped = false;
    let complete = index.scan(target, |_, seed, j| {
        let (lo, hi) = end_bounds(j..j + LEN, n - seed.start, k, target.len());
        stopped = !pending.push(j, lo, hi, verify);
        !stopped
    });
    if !stopped { pending.finish(complete, target.len(), verify); }
}
