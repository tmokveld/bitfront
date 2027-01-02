//! A whole-query placement can start at any cut. Cover *every*
//! placement through a small price with one or two envelopes.
//! No partial scan, absent word or failed trial can decide a miss.

use super::{Answer, Dag, Ends, Envelope, Error, Request, STRIP, State, Trial, attempt, finish, reserved};

mod index;
pub(in crate::graph) use index::WordGroup;

#[cfg(test)]
mod tests;

const BLOCK: usize = 9;
const BLOCKS: usize = 256;
const HITS: usize = 2048;
const SLOTS: usize = 4096;
const BUCKETS: usize = 4096;

#[derive(Clone, Copy)]
pub(super) struct Plan {
    first: Trial<'static>,
    second: Option<Trial<'static>>,
}

impl Plan {
    // The cut separates the final ranks. For each end, all affordable
    // walks to it compete in the same table. Between tables compare
    // price then stable end ID. A score alone needs only the price.
    pub(super) fn run<const N: usize, const F: usize>(
        self, req: Request<'_, N>, path: Option<usize>, cache: &mut Vec<State<u16, F>>,
    ) -> Result<Option<Answer>, Error> {
        let Some(second) = self.second else { return attempt::<u8, N, F>(req, path, self.first, cache) };
        // A pending query owns at most one walk per orientation. Compare
        // both final rows before tracing either region, even on a tie.
        let mut best = None;
        for trial in [self.first, second] {
            if let Some((score, rank)) = finish::<u8, N, F>(req, trial, cache)? {
                let key = (score, req.dag.id(rank));
                if best.is_none_or(|(old, _)| key < old) { best = Some((key, trial)); }
            }
        }
        let Some(((score, end), winner)) = best else { return Ok(None) };
        if path.is_none_or(|k| score > k) { return Ok(Some(Answer { score, hit: None })); }
        // Start the winning region afresh. Any disagreement or error
        // abandons the pair without keeping a provisional answer.
        let answer = attempt::<u8, N, F>(req, path, winner, cache)?;
        Ok(answer.filter(|a| a.score == score && a.hit.as_ref().is_some_and(|p| p.end == end)))
    }
}

pub(super) fn trial<const N: usize>(req: Request<'_, N>, group: Option<&WordGroup<'_>>) -> Option<Plan> {
    let Request { dag, query, prices, ends, .. } = req;
    let width = dag.width();
    if N != 1 || ends != Ends::Infix || prices.mismatch < 2 || prices.first[0] < 2
        || !(192..=4096).contains(&query.len()) || !(4 * query.len()..=262_144).contains(&width)
        || dag.edge_count() - width > width / 32
    {
        return None;
    }
    let cap = prices.limit::<u8>();
    if cap == 0 { return None; }
    locate(dag, query, cap, group)
}

// Keep the query lookup off the stack of calls that cannot use it.
#[inline(never)]
fn locate(dag: &Dag, query: &[u8], cap: usize, group: Option<&WordGroup<'_>>) -> Option<Plan> {
    let width = dag.width();
    let mut words = Words::new(width)?;
    let count = words.index(query);
    let limit = (count * 3 / 2).min(cap);
    let shortest = match group.and_then(|g| g.index(dag)) {
        Some(index) => index.lookup(&mut words, count)?,
        None => words.scan(dag)?,
    };
    // Avoid paying for two fills when the trial is likely to fail
    // near the end. About three quarters of the budget in unanchored
    // bytes is only a forecast. An absent word never rules out a hit.
    if count - words.last >= (limit / 12).max(3) { return None; }

    // A block costing less than two has eight consecutive matches
    // after its first query byte. A gap open or mismatch costs two
    // or more. Even a gap already open can extend by just one byte.
    let need = count - limit / 2;
    // Each free start can be reached from the source. Along any
    // complete path at most width - 1 - shortest ranks are skipped.
    // A placement adds at most limit gap bytes to that displacement.
    let spread = width - 1 - shortest + limit;
    words.bounds(need, spread)?.plan(width, limit)
}

#[derive(Debug, PartialEq, Eq)]
struct Bounds {
    bottom: usize,
    top: usize,
    // Both zero if there is no gap. Keep both endpoints of a gap.
    left: usize,
    right: usize,
}

impl Bounds {
    fn plan(self, width: usize, limit: usize) -> Option<Plan> {
        let trial = |lo, hi| Trial { mask: Some(Envelope::ranks(width, lo, hi)), limit };
        let span = self.top - self.bottom;
        let gap = self.right - self.left;
        // A second region costs up to one extra strip of ranks per
        // strip of rows. If the single hull was too wide to try, admit
        // two regions only with a tighter cap on the work at risk.
        if gap >= (2 * STRIP).max(width / 16) && (span < width / 2 || span - gap + STRIP <= width / 8) {
            Some(Plan { first: trial(self.bottom, self.left), second: Some(trial(self.right, self.top)) })
        } else if span < width / 2 {
            Some(Plan { first: trial(self.bottom, self.top), second: None })
        } else {
            None
        }
    }
}

struct Words {
    // One-based block numbers. Keep duplicates and check full keys
    // even when different words select the same bucket.
    heads: [u16; BUCKETS],
    next: [u16; BLOCKS],
    keys: [u64; BLOCKS],
    hits: Vec<usize>,
    work: usize,
    last: usize,
}

fn hash(word: u64, bits: u32) -> usize {
    (word.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> (64 - bits)) as usize
}

fn bucket(word: u64) -> usize { hash(word, BUCKETS.ilog2()) }

#[derive(Clone, Copy, Default)]
struct Prefix {
    word: u64,
    shortest: u32,
    unique: u8,
}

impl Words {
    fn new(width: usize) -> Option<Self> {
        Some(Self {
            heads: [0; BUCKETS], next: [0; BLOCKS], keys: [0; BLOCKS],
            hits: reserved(HITS).ok()?, work: 4 * width, last: 0,
        })
    }

    fn index(&mut self, query: &[u8]) -> usize {
        let mut count = 0;
        for block in query.chunks_exact(BLOCK).take(BLOCKS) {
            let key = u64::from_be_bytes(block[1..].try_into().unwrap());
            let head = &mut self.heads[bucket(key)];
            self.keys[count] = key;
            self.next[count] = *head;
            count += 1;
            *head = count as u16;
        }
        count
    }

    fn hit(&mut self, j: usize, remaining: usize) -> Option<()> {
        if self.hits.len() == HITS { return None; }
        self.last = self.last.max(j);
        self.hits.push(remaining + j * BLOCK);
        Some(())
    }
}

impl Scan for Words {
    fn budget(&mut self) -> &mut usize { &mut self.work }

    fn record(&mut self, key: u64, remaining: usize) -> Option<()> {
        let mut j = usize::from(self.heads[bucket(key)]);
        while j != 0 {
            self.work = self.work.checked_sub(1)?;
            if self.keys[j - 1] == key { self.hit(j, remaining)?; }
            j = usize::from(self.next[j - 1]);
        }
        Some(())
    }
}

// Both lookup orders visit exactly the same graph words. The table
// for a group stores the occurrences instead of matching on the fly.
trait Scan {
    fn record(&mut self, key: u64, remaining: usize) -> Option<()>;
    fn budget(&mut self) -> &mut usize;

    // Enumerate all eight-byte spellings ending here. Stop at the
    // first byte of the word, regardless of how it was reached.
    fn extend(&mut self, dag: &Dag, remaining: usize, v: usize, key: u64, len: u8) -> Option<()> {
        let budget = self.budget();
        *budget = budget.checked_sub(1)?;
        if v == 0 { return Some(()); }
        let key = key | (u64::from(dag.byte(v)) << (8 * len));
        if len == 7 { return self.record(key, remaining); }
        for &u in dag.incoming(v) { self.extend(dag, remaining, u, key, len + 1)?; }
        Some(())
    }

    fn scan(&mut self, dag: &Dag) -> Option<usize> {
        let width = dag.width();
        let stops = dag.incoming(width);
        // Read parents before writing the new rank. The oldest can
        // share its slot. Also keep every parent of the sink to the
        // end of the pass. The source always has an empty prefix.
        let slots = dag.reach().max(width - stops.iter().min()?).next_power_of_two();
        if slots > SLOTS { return None; }
        let mut ring = reserved(slots).ok()?;
        ring.resize(slots, Prefix::default());
        let get = |v: usize, ring: &[Prefix]| {
            if v == 0 { Prefix::default() } else { ring[v & (slots - 1)] }
        };
        for v in 1..width {
            let parents = dag.incoming(v);
            let first = get(parents[0], &ring);
            let mut best = first.shortest;
            for &u in &parents[1..] { best = best.min(get(u, &ring).shortest); }
            let word = first.word << 8 | u64::from(dag.byte(v));
            let unique = if parents.len() == 1 { (first.unique + 1).min(8) } else { 1 };
            ring[v & (slots - 1)] = Prefix { word, shortest: best + 1, unique };
            let remaining = width - 1 - v;
            if unique == 8 {
                self.record(word, remaining)?;
            } else {
                self.extend(dag, remaining, v, 0, 0)?;
            }
        }
        stops.iter().map(|&v| get(v, &ring).shortest as usize).min()
    }
}

impl Words {
    // Along one placement all i + remaining marks fit together in an
    // interval of width spread. At least need hits lie there. Some
    // consecutive window of that size must fit, even with other hits
    // interleaved. Enclose every possible interval for every window.
    fn bounds(&mut self, need: usize, spread: usize) -> Option<Bounds> {
        self.hits.sort_unstable();
        let mut intervals = self.hits.windows(need).filter_map(|window| {
            let (first, last) = (window[0], window[need - 1]);
            (last - first <= spread).then(|| (last.saturating_sub(spread), first + spread))
        });
        // Both endpoints are nondecreasing. Cut only between successive
        // qualifying intervals, so one side holds each entire placement.
        let (bottom, mut top) = intervals.next()?;
        let (mut left, mut right) = (0, 0);
        for (lo, hi) in intervals {
            if lo.saturating_sub(top) > right - left { (left, right) = (top, lo); }
            top = hi;
        }
        Some(Bounds { bottom, top, left, right })
    }
}
