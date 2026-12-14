//! Single-state specialization of Li et al., doi:10.64898/2026.11.23.768503,
//! Eqs. 6–10. A start at (i,j) costs i+j, an edit costs 3 and a match is free.
//! At penalty s, ending at (v,h) gives similarity v+h-s: clipping both tails
//! completes the penalty to n+m minus that similarity. On diagonal z=h-v,
//! maximizing similarity is exactly maximizing reach. Store the former so a
//! mismatch subtracts one, a gap subtracts two and a match adds two.

use super::Hit;
use crate::Error;
use crate::wavefront::{Shape, coordinates_fit, matching_words};

// T is () for scores or two i32 coordinates for locations. Zero is also
// the missing sentinel: any edit from a zero score loses to a fresh start.
#[derive(Clone, Copy, Default)]
struct Cell<T> {
    score: i32,
    start: T,
}

const INLINE: usize = 33;
// Between s-3 and s the active band expands by at most three diagonals
// on each side. An indel can read one more. Tightening only shrinks it.
const PAD: usize = 4;

struct Row<T> {
    lo: i32,
    inline: [Cell<T>; INLINE + 2 * PAD],
    spill: Vec<Cell<T>>,
}

impl<T: Copy + Default> Row<T> {
    fn new() -> Self {
        Self { lo: 0, inline: [Cell::default(); INLINE + 2 * PAD], spill: Vec::new() }
    }

    fn predecessors(&self, lo: i32, width: usize) -> &[Cell<T>] {
        let first = (i64::from(lo) - i64::from(self.lo) + PAD as i64 - 1) as usize;
        let cells = if self.spill.is_empty() { &self.inline[..] } else { &self.spill };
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
    query: &[u8], target: &[u8], minimum: usize, origin: impl Fn(i32, i32) -> T,
) -> Result<Probe<T>, Error> {
    use Probe::{Done, Switch};
    let (n, m) = (query.len(), target.len());
    if !coordinates_fit(n, m) { return Err(Error::InputTooLong); }
    let maximum = 2 * n.min(m);
    if minimum > maximum { return Ok(Done(None)); }
    if maximum == 0 { return Ok(Done(Some(Hit::default()))); }

    // Only exact containment attains the ceiling. Check it up front for a
    // large length gap, where reaching a late exact start can be expensive.
    if n == m || minimum == maximum || n.abs_diff(m) >= n.min(m) {
        let (short, long) = if n <= m { (query, target) } else { (target, query) };
        let found = if n == m { (query == target).then_some(0) } else { memchr::memmem::find(long, short) };
        if let Some(offset) = found {
            let (i, j) = if n <= m { (0, offset) } else { (offset, 0) };
            return Ok(Done(Some(Hit {
                score: maximum as i32, start: origin(i as i32, j as i32),
                query_end: (i + short.len()) as i32, target_end: (j + short.len()) as i32,
            })));
        }
        if minimum == maximum { return Ok(Done(None)); }
    }

    let total = (n + m) as i32;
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
    let sample = (budget / 3).max(16);
    let mut checkpoint = sample;
    let mut previous = 0;
    // A large mandatory gap skips the probe unless the threshold limits
    // every row to a sliver of the shorter input.
    if gap >= budget && shape.limit - gap > short / 32 { return Ok(Switch(minimum)); }
    let mut rows: [Row<T>; 4] = std::array::from_fn(|_| Row::new());
    let mut best = Hit::default();
    let mut s = 0;
    while s <= shape.limit {
        let (lo, hi) = shape.band::<false>(s);
        let width = (hi - lo + 1) as usize;
        if s == checkpoint {
            // Clipping can hide a long match. Give a slow start one more
            // sample, then extrapolate the better of overall and recent
            // progress. Since checkpoints double, the last interval covers
            // half the penalty. A tight cutoff may already cap the work.
            let mut progress = i64::from(best.score);
            if s > sample { progress = progress.max(2 * i64::from(best.score - previous)); }
            if (s > sample || best.score >= 2 * s) && shape.limit > budget && hi - lo > short / 32
                && i64::from(s) * i64::from(total - budget) > i64::from(budget) * progress
            {
                return Ok(Switch(minimum.max(best.score as usize)));
            }
            previous = best.score;
            checkpoint = checkpoint.saturating_mul(2);
        }
        // The next slot modulo four holds s-3 (initially all zeroes).
        let slot = s as usize % 4;
        let [dest, prev] = rows.get_disjoint_mut([slot, (slot + 1) % 4]).unwrap();
        let source = prev.predecessors(lo, width);
        let row = dest.begin(lo, width)?;
        for ((z, cell), p) in (lo..=hi).zip(row).zip(source.windows(3)) {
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
            let h = ((i64::from(sum) + i64::from(z)) / 2) as i32;
            let v = sum - h;
            if next.score <= 0 { next = Cell { score: 0, start: origin(v, h) }; }
            let matched = matching_words::<false>(&query[v as usize..], &target[h as usize..]) as i32;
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
