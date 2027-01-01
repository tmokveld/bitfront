use super::{Overhang, overhang};
use crate::{
    Alignment, Error,
    endpoints::{AnchorLayout, BatchIndex, literal_run},
    infix_endpoints_at_most, infix_pair_endpoints_at_most, suffix_align_at_most,
};
use rust_edlib::{AlignmentMode, EqualityPair, InfixQuery, ShortOverhang, align_runs};
use std::ops::{
    ControlFlow::{self, Break, Continue},
    Range,
};
use std::sync::LazyLock;

/// The equality relation for pattern and target bytes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Alphabet {
    /// Intersect the base sets on both sides, including U as T.
    Iupac,
    /// Require A/C/G/T patterns and compare literally.
    Dna,
    /// Compare arbitrary bytes literally.
    Literal,
}

// The index is the set of bases in the code (A=1, C=2, G=4, T=8).
// Overlap is symmetric, but not transitive: A matches R, R matches G,
// and A must still differ from G. U and T denote the same base.
const CODES: &[u8; 16] = b"-ACMGRSVTWYHKDBN";
pub(super) const MASK: [u8; 256] = {
    let mut map = [0; 256];
    let mut i = 1;
    while i < CODES.len() {
        map[CODES[i] as usize] = i as u8;
        i += 1;
    }
    map[b'U' as usize] = 8;
    map
};

static PAIRS: LazyLock<Vec<EqualityPair>> = LazyLock::new(|| {
    let mut pairs = Vec::new();
    for &a in CODES[1..].iter().chain([&b'U']) {
        for &b in &CODES[1..] {
            if (a == b'U' || a < b) && MASK[a as usize] & MASK[b as usize] != 0 {
                pairs.push(EqualityPair::new(a, b));
            }
        }
    }
    pairs
});

/// Complement an uppercase IUPAC byte, returning `None` for other bytes.
pub const fn complement(byte: u8) -> Option<u8> {
    let mask = MASK[byte as usize];
    if mask == 0 {
        None
    } else {
        Some(CODES[(mask.reverse_bits() >> 4) as usize])
    }
}

impl Alphabet {
    pub(super) fn valid(self, query: &[u8]) -> bool {
        match self {
            Self::Iupac => query.iter().all(|&b| MASK[b as usize] != 0),
            Self::Dna => canonical(query),
            Self::Literal => true,
        }
    }
}

pub(super) fn base(b: u8) -> bool {
    (b == b'A') | (b == b'C') | (b == b'G') | (b == b'T')
}

// Reduce whole blocks so LLVM can compare bases in parallel. Unambiguous
// windows can use Bitfront's literal seeds without missing any matches.
pub fn canonical(bytes: &[u8]) -> bool {
    let (blocks, tail) = bytes.as_chunks::<64>();
    for block in blocks {
        let mut valid = true;
        for &b in block {
            valid &= base(b);
        }
        if !valid {
            return false;
        }
    }
    tail.iter().all(|&b| base(b))
}

pub struct Target<'a> {
    pub text: &'a [u8],
    pub clean: &'a [Range<usize>],
    pub max_n: Option<f32>,
}

impl Target<'_> {
    #[inline]
    pub fn equal(&self, a: u8, b: u8) -> bool {
        a == b || (self.max_n.is_some() && MASK[a as usize] & MASK[b as usize] != 0)
    }

    pub fn permits(&self, span: Range<usize>) -> bool {
        !span.is_empty()
            && self.max_n.is_none_or(|limit| {
                limit == 1.0 || n_count(&self.text[span.clone()]) as f32 / span.len() as f32 <= limit
            })
    }

    // Clean spans are sorted and disjoint. Seek directly to a chunk's first
    // intersecting span, then check only the gaps (also for whole-record best).
    fn canonical(&self, mut range: Range<usize>) -> bool {
        let first = self.clean.partition_point(|span| span.end <= range.start);
        for span in &self.clean[first..] {
            if span.start >= range.end {
                break;
            }
            if range.start < span.start && !canonical(&self.text[range.start..span.start]) {
                return false;
            }
            if span.end >= range.end {
                return true;
            }
            range.start = span.end;
        }
        canonical(&self.text[range])
    }

    pub fn iupac(&self, query: &[u8], range: Range<usize>) -> Option<f32> {
        self.max_n.filter(|_| !canonical(query) || !self.canonical(range))
    }

    pub fn traceback(&self, query: &[u8], end: usize, score: usize) -> Result<Alignment, Error> {
        // A verified zero-cost end fixes the span and the entire path,
        // even when the matching bytes are different IUPAC symbols.
        if score == 0 {
            return Alignment::exact(end - query.len()..end);
        }
        let start = end.saturating_sub(query.len() + score);
        let iupac = self.iupac(query, start..end).is_some();
        traceback(query, self.text, start..end, score, iupac)
    }

    pub fn scan(
        &self,
        query: &[u8],
        reverse: Option<&[u8]>,
        range: Range<usize>,
        k: usize,
        mut visit: impl FnMut(usize, usize, usize),
    ) -> Result<(), Error> {
        // The two strands share the same window, including its left overlap.
        let text = &self.text[range.clone()];
        let limit = self.iupac(query, range);
        let Some(min_run) = limit
            .and_then(|_| literal_run(query.len(), text.len(), k))
            .filter(|_| canonical(query))
        else {
            return scan_part(query, reverse, text, k, limit, visit);
        };

        // A single N need not force a whole chunk through IUPAC scoring.
        let overlap = query.len() + k - 1;
        let _ = seed_windows(text, 0..text.len(), overlap, min_run, |owned, literal| {
            let start = owned.start.saturating_sub(overlap);
            let limit = if literal { None } else { limit };
            scan_part(query, reverse, &text[start..owned.end], k, limit, |strand, end, score| {
                if start + end > owned.start { visit(strand, start + end, score); }
            })?;
            Ok(Continue(()))
        })?;
        Ok(())
    }
}

fn scan_part(
    query: &[u8],
    reverse: Option<&[u8]>,
    text: &[u8],
    k: usize,
    limit: Option<f32>,
    mut visit: impl FnMut(usize, usize, usize),
) -> Result<(), Error> {
    let Some(limit) = limit else {
        return match reverse {
            Some(rc) => infix_pair_endpoints_at_most([query, rc], text, k, visit),
            None => infix_endpoints_at_most(query, text, k, |end, score| visit(0, end, score)),
        };
    };
    if limit < 1.0 && text.first() == Some(&b'N') && n_count(text) == text.len() {
        return Ok(());
    }
    let filter = (limit < 1.0 && memchr::memchr(b'N', text).is_some()).then_some(limit);
    for (strand, q) in std::iter::once(query).chain(reverse).enumerate() {
        scan_iupac(q, text, k, filter, |end, score| visit(strand, end, score))?;
    }
    Ok(())
}

pub(super) enum SeedPolicy {
    Literal,
    Dense,
    Anchors(AnchorLayout),
}

// A panel contains one width and one equality policy. Concrete anchor
// spellings are necessary witnesses only on canonical target windows.
pub struct Panel {
    index: BatchIndex,
    edge: Option<(Overhang, ShortOverhang)>,
    k: usize,
    width: usize,
}

impl Panel {
    pub fn new(
        queries: &[&[u8]], k: usize, iupac: bool, overhang: Option<Overhang>,
        policy: SeedPolicy, remaining: &mut usize,
    ) -> Option<Self> {
        // On canonical bases the IUPAC masks already implement literal
        // equality. Reuse them for seed verification and both clipped edges.
        let pairs = if iupac { PAIRS.as_slice() } else { &[] };
        let mut index = BatchIndex::new(queries, k, pairs, matches!(policy, SeedPolicy::Literal))?;
        if let SeedPolicy::Anchors(layout) = policy {
            index.index_ambiguity(queries, layout, &MASK, remaining);
        }
        let width = queries[0].len();
        let edge = match overhang {
            Some(o) => Some((o, ShortOverhang::new(width, o.cost, o.max)?)),
            None => None,
        };
        Some(Self {
            index,
            edge,
            k,
            width,
        })
    }

    pub(super) fn has_seeds(&self) -> bool {
        self.index.has_seeds()
    }

    pub fn scan<'a>(
        &self,
        target: &Target<'_>,
        mut owned: Range<usize>,
        query: impl Fn(usize) -> &'a [u8],
        mut visit: impl FnMut(usize, usize, usize) -> ControlFlow<()>,
    ) -> Result<ControlFlow<()>, Error> {
        let Some((policy, edge)) = &self.edge else {
            return self.interior(target, owned, query, visit);
        };
        // A discounted start can reach only the first m+k real ends. Those
        // columns and the virtual ends belong to the outermost chunks only.
        // The middle still uses the shared seed scan, with full left context.
        let boundary = self.width + self.k;
        let last = owned.end == target.text.len();
        let scan_edge = |right: bool, report: &mut dyn FnMut(usize, usize, usize) -> ControlFlow<()>| {
            let profiles = self.index.profiles();
            let n = target.text.len();
            let window = if right {
                &target.text[n.saturating_sub(boundary)..]
            } else {
                &target.text[..n.min(boundary)]
            };
            let filter =
                target.max_n.is_some_and(|limit| limit < 1.0) && memchr::memchr(b'N', window).is_some();
            if filter && n_count(window) == window.len() {
                return Ok(Continue(()));
            }
            let mut error = None;
            let accept = |index, end: usize, score| {
                // A discounted hit can consume fewer than m-score bytes, so use
                // the same tie-broken start as traceback when the N limit matters.
                if filter {
                    let real = end.min(n);
                    let used = self.width - (end - real);
                    let start = real.saturating_sub(used + score);
                    if memchr::memchr(b'N', &target.text[start..real]).is_some() {
                        match overhang::traceback(query(index), target, end, score, *policy) {
                            Ok((_, hit)) => {
                                if !target.permits(hit.target) {
                                    return Continue(());
                                }
                            }
                            Err(e) => {
                                error = Some(e);
                                return Break(());
                            }
                        }
                    }
                }
                report(index, end, score)
            };
            let flow = if right {
                profiles.overhang_suffix_at_most(target.text, self.k, edge, accept)
            } else {
                profiles.overhang_prefix_at_most(target.text, self.k, edge, accept)
            }
            .map_err(Error::from_edlib)?;
            error.map_or(Ok(flow), Err)
        };
        if owned.start == 0 {
            debug_assert!(owned.end >= boundary || last);
            let flow = scan_edge(false, &mut visit)?;
            if flow.is_break() {
                return Ok(flow);
            }
            owned.start = boundary;
        }
        if owned.start < owned.end {
            let flow = self.interior(target, owned, &query, &mut visit)?;
            if flow.is_break() {
                return Ok(flow);
            }
        }
        if last {
            return scan_edge(true, &mut visit);
        }
        Ok(Continue(()))
    }

    fn interior<'a>(
        &self,
        target: &Target<'_>,
        owned: Range<usize>,
        query: impl Fn(usize) -> &'a [u8],
        mut visit: impl FnMut(usize, usize, usize) -> ControlFlow<()>,
    ) -> Result<ControlFlow<()>, Error> {
        let m = self.width;
        if owned.end < m - self.k {
            return Ok(Continue(()));
        }
        let overlap = m + self.k - 1;
        let base = owned.start.saturating_sub(overlap);
        let window = base..owned.end;
        let text = &target.text[window.clone()];
        let seeds = self.has_seeds();
        // Whole literal windows need only the chunk's ownership check,
        // not a second set of region offsets on every reported end.
        let Some(limit) = target.max_n.filter(|_| !seeds || !target.canonical(window)) else {
            return self.index.endpoints(text, |i, end, score| {
                if base + end > owned.start { visit(i, base + end, score) } else { Continue(()) }
            });
        };
        if limit < 1.0 && text.first() == Some(&b'N') && n_count(text) == text.len() {
            return Ok(Continue(()));
        }
        let filter = limit < 1.0 && memchr::memchr(b'N', text).is_some();
        let mut scan = |ends: Range<usize>, literal: bool| {
            let start = ends.start.saturating_sub(overlap);
            let first = ends.start.max(owned.start - base);
            let part = &text[start..ends.end];
            if literal {
                return self.index.endpoints(part, |i, offset, score| {
                    let end = start + offset;
                    if end > first { visit(i, base + end, score) } else { Continue(()) }
                });
            }
            let mut error = None;
            let flow = self.index.profiles().endpoints_at_most(part, self.k, |i, offset, score| {
                let end = start + offset;
                if end <= first {
                    return Continue(());
                }
                if filter {
                    match passes(query(i), text, end, score, limit) {
                        Ok(false) => return Continue(()),
                        Ok(true) => {}
                        Err(e) => {
                            error = Some(e);
                            return Break(());
                        }
                    }
                }
                visit(i, base + end, score)
            }).map_err(Error::from_edlib)?;
            error.map_or(Ok(flow), Err)
        };
        regions(text, overlap, filter, |start, stop| {
            if seeds {
                seed_windows(text, start..stop, overlap, 0, &mut scan)
            } else {
                scan(start..stop, false)
            }
        })
    }
}

// A noncanonical byte can affect only the next m+k exclusive ends.
// Keep those ends on the dense IUPAC scan, and seed the intervening runs
// only when they save more columns than restarting the dense scan costs.
// As for text chunks, a..b owns (a,b] and reads `overlap` bytes to its left.
fn seed_windows(
    text: &[u8],
    range: Range<usize>,
    overlap: usize,
    min_run: usize,
    mut scan: impl FnMut(Range<usize>, bool) -> Result<ControlFlow<()>, Error>,
) -> Result<ControlFlow<()>, Error> {
    let mut through = range.start;
    let mut left = range.start;
    while left < range.end {
        let first = if left == 0 { 0 } else { left + overlap };
        if first >= range.end || range.end - left < min_run {
            break;
        }
        // Search the minimum useful run backwards. On dense ambiguity
        // one bad base near its right edge rules out most of the run.
        let probe = (first + overlap + 1).max(left + min_run).min(range.end);
        if let Some(i) = text[left..probe].iter().rposition(|&b| !base(b)) {
            left += i + 1;
            continue;
        }
        let mut right = probe;
        while right + 64 <= range.end && canonical(&text[right..right + 64]) {
            right += 64;
        }
        let right = text[right..range.end].iter().position(|&b| !base(b))
            .map_or(range.end, |i| right + i);
        if first > through && scan(through..first, false)?.is_break() {
            return Ok(Break(()));
        }
        if scan(first..right, true)?.is_break() {
            return Ok(Break(()));
        }
        through = right;
        left = right + 1;
    }
    if through < range.end {
        return scan(through..range.end, false);
    }
    Ok(Continue(()))
}

fn traceback(
    query: &[u8],
    text: &[u8],
    range: Range<usize>,
    score: usize,
    iupac: bool,
) -> Result<Alignment, Error> {
    let window = &text[range.clone()];
    let hit = if iupac {
        Alignment::from_edlib(align_runs(query, window, AlignmentMode::Suffix, Some(score), &PAIRS))?
    } else {
        suffix_align_at_most(query, window, score)?
    };
    let mut hit = hit.expect("score came from this endpoint");
    hit.target = range.start + hit.target.start..range.end;
    Ok(hit)
}

fn n_count(bytes: &[u8]) -> usize {
    memchr::memchr_iter(b'N', bytes).count()
}

// At score d the match consumes between m-d and m+d bases. Most ends can
// be accepted or rejected without recovering their exact start. Only trace
// ambiguous lengths when the choice of start could affect the threshold.
fn passes(query: &[u8], text: &[u8], end: usize, score: usize, limit: f32) -> Result<bool, Error> {
    let min_len = query.len() - score;
    let max_len = (query.len() + score).min(end);
    let ns = n_count(&text[end - max_len..end]);
    if ns as f32 / min_len as f32 <= limit {
        return Ok(true);
    }
    if min_len == max_len || n_count(&text[end - min_len..end]) as f32 / max_len as f32 > limit {
        return Ok(false);
    }
    // The window necessarily contains an N, so it needs IUPAC traceback.
    let hit = traceback(query, text, end - max_len..end, score, true)?;
    let span = &text[hit.target];
    Ok(n_count(span) as f32 / span.len() as f32 <= limit)
}

// Shift-And: bit i represents a prefix of length i+1 ending here. Build the
// four singleton rows first, then union them for ambiguous target bases.
fn exact_iupac(
    query: &[u8], text: &[u8], filter: Option<f32>, mut visit: impl FnMut(usize, usize),
) -> Result<(), Error> {
    let mut rows = [0u64; 16];
    for (i, &b) in query.iter().enumerate() {
        let mut bits = MASK[b as usize];
        while bits != 0 {
            let low = bits & bits.wrapping_neg();
            rows[low as usize] |= 1 << i;
            bits ^= low;
        }
    }
    for i in 1usize..16 {
        let rest = i & (i - 1);
        rows[i] = rows[rest] | rows[i ^ rest];
    }
    let high = 1u64 << (query.len() - 1);
    let _ = regions(text, query.len() - 1, filter.is_some(), |start, stop| {
        let mut state = 0u64;
        for (i, &b) in text[start..stop].iter().enumerate() {
            state = ((state << 1) | 1) & rows[MASK[b as usize] as usize];
            if state & high != 0 {
                let end = start + i + 1;
                if filter.is_none_or(|limit| {
                    n_count(&text[end - query.len()..end]) as f32 / query.len() as f32 <= limit
                }) {
                    visit(end, 0);
                }
            }
        }
        Ok(Continue(()))
    })?;
    Ok(())
}

fn scan_iupac(
    query: &[u8],
    text: &[u8],
    k: usize,
    filter: Option<f32>,
    mut visit: impl FnMut(usize, usize),
) -> Result<(), Error> {
    if k == 0 && query.len() <= 64 {
        return exact_iupac(query, text, filter, visit);
    }
    let mut prepared = InfixQuery::with_equalities(query, &PAIRS).map_err(Error::from_edlib)?;
    let _ = regions(text, query.len() + k - 1, filter.is_some(), |start, stop| {
        let mut result = Ok(Continue(()));
        let _ = prepared.endpoints_at_most(&text[start..stop], k, |offset, score| {
            let end = start + offset;
            if let Some(limit) = filter {
                match passes(query, text, end, score, limit) {
                    Ok(true) => {}
                    Ok(false) => return Continue(()),
                    Err(e) => {
                        result = Err(e);
                        return std::ops::ControlFlow::Break(());
                    }
                }
            }
            visit(end, score);
            Continue(())
        }).map_err(Error::from_edlib)?;
        result
    })?;
    Ok(())
}

fn regions(
    text: &[u8],
    overlap: usize,
    filter: bool,
    mut region: impl FnMut(usize, usize) -> Result<ControlFlow<()>, Error>,
) -> Result<ControlFlow<()>, Error> {
    // An accepted span consumes at most m+k bases and, when filtering,
    // needs at least one non-N. Retain that much context on both sides
    // of a long N run, without scoring its all-wildcard interior.
    let mut start = 0;
    // Check before doubling: even when m and k each fit in a slice length,
    // twice their sum need not fit in usize.
    if filter && text.len() >= 64 && overlap <= (text.len() - 64) / 2 {
        let gap = memchr::memmem::Finder::new(&[b'N'; 64]);
        let mut cursor = 0;
        while let Some(offset) = gap.find(&text[cursor..]) {
            let left = cursor + offset;
            cursor = left + 64;
            cursor += text[cursor..].iter().take_while(|&&b| b == b'N').count();
            if cursor - left > 2 * overlap {
                if left > start && region(start, left + overlap)?.is_break() {
                    return Ok(Break(()));
                }
                if cursor == text.len() {
                    return Ok(Continue(()));
                }
                start = cursor - overlap;
            }
        }
    }
    region(start, text.len())
}
