//! A whole-query placement can start at any cut. Find one envelope
//! containing *every* placement through a small price, or give up.
//! No partial scan, absent word or failed trial can decide a miss.

use super::{Dag, Ends, Envelope, Request, Trial, reserved};

mod index;
pub(in crate::graph) use index::WordGroup;

#[cfg(test)]
mod tests;

const BLOCK: usize = 9;
const BLOCKS: usize = 256;
const HITS: usize = 2048;
const SLOTS: usize = 4096;
const BUCKETS: usize = 4096;

pub(super) fn trial<const N: usize>(req: Request<'_, N>, group: Option<&WordGroup<'_>>) -> Option<Trial<'static>> {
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
fn locate(dag: &Dag, query: &[u8], cap: usize, group: Option<&WordGroup<'_>>) -> Option<Trial<'static>> {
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
    let (bottom, top) = words.bounds(need, spread)?;
    if top - bottom >= width / 2 { return None; }
    Some(Trial { mask: Some(Envelope::ranks(width, bottom, top)), limit })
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
    fn bounds(&mut self, need: usize, spread: usize) -> Option<(usize, usize)> {
        self.hits.sort_unstable();
        let (mut bottom, mut top) = (usize::MAX, 0);
        for window in self.hits.windows(need) {
            let (first, last) = (window[0], window[need - 1]);
            if last - first <= spread {
                bottom = bottom.min(last.saturating_sub(spread));
                top = top.max(first + spread);
            }
        }
        (bottom <= top).then_some((bottom, top))
    }
}
