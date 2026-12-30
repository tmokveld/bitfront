//! Single-state specialization of Li et al., doi:10.64898/2026.11.23.768503,
//! Eqs. 6–10. A start at (i,j) costs i+j, an edit costs 3 and a match is free.
//! At penalty s, ending at (v,h) gives similarity v+h-s: clipping both tails
//! completes the penalty to n+m minus that similarity. On diagonal z=h-v,
//! maximizing similarity is exactly maximizing reach. Store the former so a
//! mismatch subtracts one, a gap subtracts two and a match adds two.

use super::{Hit, Scoring};
use crate::Error;
use crate::wavefront::{Shape, matching_ends, matching_words, word_at};

// Most live diagonals stop within one word. Avoid constructing both
// iterators (including their tails) until a full word actually matches.
#[inline(always)]
pub(super) fn extend(q: &[u8], t: &[u8], i: usize, j: usize) -> usize {
    if let (Some(a), Some(b)) = (word_at::<false>(q, i as i32), word_at::<false>(t, j as i32)) {
        if a != b { return (a ^ b).trailing_zeros() as usize / 8; }
        return 8 + matching_words::<false>(&q[i + 8..], &t[j + 8..]);
    }
    matching_words::<false>(&q[i..], &t[j..])
}

// T is () for scores or two i32 coordinates for locations. Zero is also
// the missing sentinel: any edit from a zero score loses to a fresh start.
#[derive(Clone, Copy, Default)]
struct Cell<T> {
    score: i32,
    start: T,
}

const INLINE: usize = 49;
// Between s-3 and s the active band expands by at most three diagonals
// on each side. An indel can read one more. Tightening only shrinks it.
const PAD: usize = 4;

// Only the spill allocations belong to a worker. Each probe starts with
// zeroed inline predecessors, even if the previous probe stopped mid-row.
#[derive(Default)]
pub(super) struct Spills<T>([Vec<Cell<T>>; 4]);

struct Row<'a, T> {
    lo: i32,
    inline: [Cell<T>; INLINE + 2 * PAD],
    spill: &'a mut Vec<Cell<T>>,
}

impl<'a, T: Copy + Default> Row<'a, T> {
    fn new(spill: &'a mut Vec<Cell<T>>) -> Self {
        spill.clear();
        Self { lo: 0, inline: [Cell::default(); INLINE + 2 * PAD], spill }
    }

    fn predecessors(&self, lo: i32, width: usize) -> &[Cell<T>] {
        let first = (i64::from(lo) - i64::from(self.lo) + PAD as i64 - 1) as usize;
        let cells = if self.spill.is_empty() { &self.inline[..] } else { &self.spill[..] };
        &cells[first..first + width + 2]
    }

    fn begin(&mut self, lo: i32, width: usize) -> Result<&mut [Cell<T>], Error> {
        self.lo = lo;
        let cells = if width <= INLINE && self.spill.is_empty() {
            &mut self.inline[..]
        } else {
            let len = width + 2 * PAD;
            if len > self.spill.len() {
                self.spill.try_reserve(len - self.spill.len())?;
                self.spill.resize(len, Cell::default());
            }
            &mut self.spill[..]
        };
        // All live cells are overwritten. Only the right guards can alias
        // old live cells when reusing a previously wider row.
        let (row, right) = cells[PAD..].split_at_mut(width);
        right[..PAD].fill(Cell::default());
        Ok(row)
    }
}

pub(super) enum Probe<T> {
    Done(Option<Hit<T>>),
    // A witnessed lower bound, not a predicted score or a chosen span.
    Switch(usize),
}

pub(super) fn probe<T: Copy + Default>(
    query: &[u8], target: &[u8], minimum: usize, spills: Option<&mut Spills<T>>, origin: impl Fn(i32, i32) -> T,
) -> Result<Probe<T>, Error> {
    use Probe::{Done, Switch};
    let (n, m) = (query.len(), target.len());
    let maximum = 2 * n.min(m);
    if minimum > maximum { return Ok(Done(None)); }
    if maximum == 0 { return Ok(Done(Some(Hit::default()))); }

    let total = (n + m) as i32;
    let exact = |i: usize, j: usize, len: usize| Hit {
        score: (2 * len) as i32, start: origin(i as i32, j as i32),
        query_end: (i + len) as i32, target_end: (j + len) as i32,
    };
    if n == m && query == target { return Ok(Done(Some(exact(0, 0, n)))); }
    if n.abs_diff(m) <= 1 {
        // A single global edit costs three. Only a pure match with at
        // most two clipped bytes can improve it. Check both shifts even
        // for an interior edit: a repeated run may hide a free flank.
        let len = n.max(m) - 1;
        let (prefix, suffix) = matching_ends(query, target);
        if prefix + suffix == len {
            let hit = if prefix == len {
                exact(0, 0, len)
            } else if suffix == len {
                exact(n - len, m - len, len)
            } else if n >= m && query[1..] == target[..len] {
                exact(1, 0, len)
            } else if m >= n && query[..len] == target[1..] {
                exact(0, 1, len)
            } else {
                Hit { score: total - 3, start: origin(0, 0), query_end: n as i32, target_end: m as i32 }
            };
            return Ok(Done((hit.score >= minimum as i32).then_some(hit)));
        }
    } else if minimum == maximum || n.abs_diff(m) >= n.min(m) {
        // Only exact containment attains the ceiling. Also check it for
        // a large length gap, where reaching a late start can be expensive.
        let (short, long) = if n <= m { (query, target) } else { (target, query) };
        if let Some(offset) = memchr::memmem::find(long, short) {
            let (i, j) = if n <= m { (0, offset) } else { (offset, 0) };
            return Ok(Done(Some(exact(i, j, short.len()))));
        }
    }
    if minimum == maximum { return Ok(Done(None)); }
    if n.max(m) / 4 >= n.min(m) && let Some(w) = Scoring::FIXED.window(query, target, minimum)
        && w.spans().len() <= 1
    {
        let Some((span, _)) = w.spans().next() else { return Ok(Done(None)) };
        let (x, y) = if n < m { (0..n, span) } else { (span, 0..m) };
        // A switch on the cropped probe leaves the complete request to
        // the existing search. Record both starts to translate a hit.
        fn origin_pair(i: i32, j: i32) -> (i32, i32) { (i, j) }
        let crop = probe(&query[x.clone()], &target[y.clone()], w.minimum, None, origin_pair);
        match crop {
            Ok(Done(Some(hit))) => {
                let (x, y) = (x.start as i32, y.start as i32);
                return Ok(Done(Some(Hit {
                    score: hit.score, start: origin(hit.start.0 + x, hit.start.1 + y),
                    query_end: hit.query_end + x, target_end: hit.target_end + y,
                })));
            }
            Ok(Done(None)) if minimum == w.minimum => return Ok(Done(None)),
            _ => {}
        }
    }
    // |z| <= s and s + |m-n-z| <= limit, since even clipping costs one
    // per diagonal. Intersect before allocating: width is at most 2*min(n,m).
    // Keep threshold ties until we have a witness; the empty hit is known.
    let mut shape = Shape { n: n as i32, m: m as i32, limit: total - minimum.max(1) as i32 };
    // For comparable lengths, wavefront work grows as penalty², while
    // banded SIMD costs about short * (penalty + strip overhead). Model
    // their crossover by a linear term plus a square-root startup term.
    // These estimates only choose a backend, never exclude an alignment.
    let short = n.min(m) as i32;
    let gap = n.abs_diff(m) as i32;
    let budget = (short / 16 + 2 * short.isqrt()).max(24);
    let sample = (short.isqrt() / 2 + short / 128).max(8);
    let mut checkpoint = sample;
    let mut previous = 0;
    // A large mandatory gap skips the probe unless the threshold limits
    // every row to a sliver of the shorter input.
    if gap >= budget && shape.limit - gap > short / 32 { return Ok(Switch(minimum)); }
    // Exact and single-edit pairs have already returned. Bound the
    // remaining search before initializing the rolling rows.
    let floor = minimum.max(Scoring::FIXED.witness(query, target));
    shape.limit = shape.limit.min(total - floor as i32);
    let mut local;
    let spills = match spills {
        Some(spills) => spills,
        None => { local = Spills::default(); &mut local }
    };
    let mut rows = spills.0.each_mut().map(Row::new);
    let mut best = Hit::default();
    let mut s = 0;
    while s <= shape.limit {
        let (lo, hi) = shape.band::<false>(s);
        let width = (hi - lo + 1) as usize;
        if s == checkpoint {
            // Extrapolate the better of overall and recent progress.
            // Regular checkpoints double, so the last interval covers
            // half the penalty. A prediction never sets a bound.
            let mut progress = i64::from(best.score);
            if s >= 2 * sample { progress = progress.max(2 * i64::from(best.score - previous)); }
            if shape.limit > budget && hi - lo > short / 32
                && i64::from(s) * i64::from(total - budget) > i64::from(budget) * progress
            {
                // A short first sample can miss a match behind three
                // edits. If progress is promising, try layer 9 before
                // switching, without paying for a full second interval.
                if s > 9 || best.score < 3 * s { return Ok(Switch(floor.max(best.score as usize))); }
                previous = best.score;
                checkpoint = 10;
            } else if s > sample && s < 2 * sample {
                // An extra look at layer 9 doesn't shift the next
                // regular checkpoint or its progress interval.
                checkpoint = 2 * sample;
            } else {
                previous = best.score;
                checkpoint = checkpoint.saturating_mul(2);
            }
        }
        // The next slot modulo four holds s-3 (initially all zeroes).
        let slot = s as usize % 4;
        let [dest, prev] = rows.get_disjoint_mut([slot, (slot + 1) % 4]).unwrap();
        let source = prev.predecessors(lo, width);
        let row = dest.begin(lo, width)?;
        for ((z, cell), p) in (lo..).zip(row).zip(source.windows(3)) {
            let gap = if p[0].score > p[2].score { p[0] } else { p[2] };
            let mut next = if gap.score - 2 > p[1].score - 1 {
                Cell { score: gap.score - 2, ..gap }
            } else {
                Cell { score: p[1].score - 1, ..p[1] }
            };
            // A negative prefix is dominated by restarting at its endpoint
            // for less penalty. A fresh start on v+h=s requires matching
            // parity; that restriction does not apply to positive reaches.
            if next.score <= 0 && (s ^ z) & 1 != 0 {
                *cell = Cell::default();
                continue;
            }
            let sum = s + next.score.max(0);
            let h = ((i64::from(sum) + i64::from(z)) >> 1) as i32;
            let v = sum - h;
            if next.score <= 0 { next = Cell { score: 0, start: origin(v, h) }; }
            let matched = extend(query, target, v as usize, h as usize) as i32;
            next.score += 2 * matched;
            *cell = next;
            if next.score > best.score {
                best = Hit { score: next.score, start: next.start, query_end: v + matched, target_end: h + matched };
                if best.score == maximum as i32 { return Ok(Done(Some(best))); }
                // A reach on an edge finishes for |m-n-z| more. No edit
                // from it can pass the tightened band in a subsequent row.
                shape.limit = shape.limit.min(total - best.score - 1);
            }
        }
        s += 1;
    }
    Ok(Done((best.score >= minimum as i32).then_some(best)))
}
