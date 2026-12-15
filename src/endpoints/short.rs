//! Enumerate overlapping starts in 16-byte groups, delaying the profile
//! until a short approximate search actually has a candidate to verify.

use super::{Error, InfixQuery, MIN_INDEX};
use std::ops::ControlFlow::{self, Break, Continue};
use wide::u8x16;

// A false candidate per vector is expensive on periodic text. For long
// queries even genuine overlaps can repeatedly compare a large prefix.
// Return the first unreported start if the remaining text can use the index.
pub(super) fn exact(
    query: &[u8], target: &[u8], mut found: impl FnMut(usize) -> ControlFlow<()>,
) -> Option<usize> {
    let n = query.len();
    if target.len() - n + 1 < 16 {
        for (j, window) in target.windows(n).enumerate() {
            if window == query && found(j).is_break() { break; }
        }
        return None;
    }
    let mut resume = None;
    let mut paid_until = 0;
    let mut next = 0;
    let mut consecutive = false;
    let _ = match n {
        1 => probe(query, target, [0], found),
        2 => probe(query, target, [0, 1], found),
        3 => probe(query, target, [0, 1, 2], found),
        4 => probe(query, target, [0, 1, 2, 3], found),
        _ => probe(query, target, probes(query), |j| {
            if j < paid_until && target.len() - next >= MIN_INDEX {
                resume = Some(next);
                return Break(());
            }
            // Two consecutive matches prove the query is a run. At the
            // next start the last probe already checks the only new byte.
            if n != 5 && !(consecutive && j == next) && !target[j..].starts_with(query) {
                paid_until = j + if n > MIN_INDEX { n } else { 16 };
                next = j;
                return Continue(());
            }
            consecutive = j != 0 && j == next;
            next = j + 1;
            if n > MIN_INDEX { paid_until = j + n; }
            found(j)
        }),
    };
    resume
}

// Five witnesses keep random DNA candidates rare (one per 1024 starts).
// If they are all alike, prefer a differing byte to reject homopolymer text.
fn probes(query: &[u8]) -> [usize; 5] {
    let last = query.len() - 1;
    let mut mid = last / 2;
    if query[1] == query[0] && query[last - 1] == query[0] && query[last] == query[0]
        && query[mid] == query[0]
    {
        mid = query.iter().position(|&b| b != query[0]).unwrap_or(mid);
    }
    [0, 1, mid, last - 1, last]
}

// Adjacent lanes own adjacent starts, not disjoint matches. The last
// partial block backs up within the text and masks already reported lanes.
fn probe<const N: usize>(
    query: &[u8], target: &[u8], offsets: [usize; N], mut found: impl FnMut(usize) -> ControlFlow<()>,
) -> ControlFlow<()> {
    let starts = target.len() - query.len() + 1;
    // Exact searches handle shorter tails directly; eligible approximate
    // searches have at least four vectors of possible seed starts.
    debug_assert!(starts >= 16);
    let values = offsets.map(|i| u8x16::splat(query[i]));
    for start in (0..starts).step_by(16) {
        let base = start.min(starts - 16);
        let mut mask = u8x16::splat(255);
        for i in 0..N {
            let block = target[base + offsets[i]..].first_chunk().unwrap();
            mask &= u8x16::from_array(*block).simd_eq(values[i]);
        }
        if mask.none() { continue; }
        let mut bits = mask.to_bitmask() >> (start - base);
        while bits != 0 {
            let j = start + bits.trailing_zeros() as usize;
            bits &= bits - 1;
            found(j)?;
        }
    }
    Continue(())
}

// Each bit covers eight possible start diagonals. Below four vectors of
// possible starts there is little scoring work to save. On indexed texts,
// compete only with long, selective seeds and cap the total probe work:
// a fourth full pass over the bitset's span costs more than the index.
const BIN: usize = 8;
const MAX_SHORT: usize = BIN * u64::BITS as usize;

pub(super) fn eligible(n: usize, m: usize, k: usize) -> bool {
    if !(1..=3).contains(&k) || m > MAX_SHORT || m + k < n + 63 { return false; }
    let count = k + 1;
    if m < MIN_INDEX { n >= 5 * count } else { n >= 8 * count && m * count <= 3 * MAX_SHORT }
}

// One of k+1 disjoint seeds survives. A seed at pos and query offset q
// puts both the start and end within k of the diagonal pos-q. Group these
// diagonals before preparing equality masks, skipping setup on a seed miss.
pub(super) fn windows(
    query: &[u8], target: &[u8], k: usize, mut visit: impl FnMut(usize, usize) -> ControlFlow<()>,
) -> Result<(), Error> {
    let (n, m) = (query.len(), target.len());
    let width = n / (k + 1);
    let mut starts = 0u64;
    for i in 0..=k {
        let offset = i * width;
        let seed = &query[offset..offset + width];
        let lo = offset.saturating_sub(k);
        let hi = m - (n - offset - width).saturating_sub(k);
        let mut paid_until = 0;
        let dense = probe(seed, &target[lo..hi], probes(seed), |j| {
            if paid_until > j + 16 { return Break(()); }
            paid_until = paid_until.max(j) + 16;
            if width == 5 || target[lo + j..].starts_with(seed) {
                starts |= 1 << ((lo + j).saturating_sub(offset) / BIN);
            }
            Continue(())
        });
        if dense.is_break() {
            return InfixQuery::new(query).map_err(Error::from_edlib)?
                .endpoints_at_most(target, k, visit).map(|_| ()).map_err(Error::from_edlib);
        }
    }
    if starts == 0 { return Ok(()); }
    let mut prepared = InfixQuery::new(query).map_err(Error::from_edlib)?;
    // Merge intersecting text windows so no end can be visited twice.
    while starts != 0 {
        let first = starts.trailing_zeros() as usize * BIN;
        let start = first.saturating_sub(k);
        let mut end = (first + BIN - 1 + n + k).min(m);
        starts &= starts - 1;
        while starts != 0 {
            let next = starts.trailing_zeros() as usize * BIN;
            if next > end + k { break; }
            end = (next + BIN - 1 + n + k).min(m);
            starts &= starts - 1;
        }
        let flow = prepared.endpoints_at_most(&target[start..end], k, |j, d| visit(start + j, d))
            .map_err(Error::from_edlib)?;
        if flow.is_break() { break; }
    }
    Ok(())
}
