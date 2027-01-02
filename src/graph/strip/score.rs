//! A score keeps no table. Later ranks read a tile only along their
//! incoming edges, so a tile is free once its last reader is done. Most
//! edges span few ranks. A small ring of tiles then replaces a strip.

use super::envelope::Envelope;
use super::{Border, Error, Fees, Flat, H, Lane, Layer, Place, Range, Request, STRIP, State, Tile, divide, lanes};

// Every batch repeats the setup of the kernel. Fill at least this many
// ranks each time.
pub(super) const BATCH: usize = 32;

// The source has a tile of its own because its edges can end anywhere.
// Other ranks take turns. The number of slots is a power of two.
#[derive(Clone, Copy)]
pub(super) struct Turn {
    first: usize,
    slots: usize,
}

impl Place for Turn {
    fn first(self) -> usize { self.first }

    #[inline(always)]
    fn of(self, rank: usize) -> usize {
        if rank == 0 { 0 } else { 1 + ((rank - 1) & (self.slots - 1)) }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Ring {
    pub(super) tiles: usize,
    // None keeps the whole strip.
    slots: Option<usize>,
    batch: usize,
    reach: usize,
}

impl Ring {
    // No byte edge spans more than `reach` ranks and no strip has more
    // than `pitch`. Before a batch starts, every rank whose slot it
    // takes lies more than `reach` ranks before it.
    pub fn new(reach: usize, pitch: usize, batch: usize) -> Self {
        match reach.checked_add(batch).and_then(usize::checked_next_power_of_two) {
            Some(slots) if slots < pitch.saturating_sub(1) => {
                Self { tiles: slots + 1, slots: Some(slots), batch: slots - reach, reach }
            }
            _ => Self { tiles: pitch, slots: None, batch: usize::MAX, reach },
        }
    }

    pub(super) fn turns(self) -> bool { self.slots.is_some() }

    // Fill a batch before retiring any of its incoming borders. Read
    // each finished tile exactly once, while it still owns its slot.
    // The source is permanent within a strip, even across long edges.
    #[inline]
    pub(super) fn visit<T: Lane, const F: usize>(
        self, span: Range<usize>, border: &mut [State<T, F>], tiles: &mut [Tile<T, F>],
        mut fill: impl FnMut(Turn, Range<usize>, &[State<T, F>], &mut [Tile<T, F>]),
        mut retire: impl FnMut(usize, &mut [State<T, F>], &[Tile<T, F>]),
    ) {
        let place = Turn { first: span.start, slots: self.slots.unwrap() };
        let mut next = span.start;
        let mut done = span.start.max(1);
        while next < span.end {
            let ranks = next..next.saturating_add(self.batch).min(span.end);
            next = ranks.end;
            fill(place, ranks, border, tiles);
            let free = if next == span.end { next } else { next.saturating_sub(self.reach) };
            while done < free {
                let slot = place.of(done);
                let count = (free - done).min(self.tiles - slot);
                retire(done, &mut border[done..][..count], &tiles[slot..][..count]);
                done += count;
            }
        }
        if span.start == 0 { retire(0, &mut border[..1], &tiles[..1]); }
    }
}

// Replace the borders of consecutive ranks by one row of their tiles.
fn save<T: Lane, const F: usize>(border: &mut [State<T, F>], tiles: &[Tile<T, F>], row: usize) -> T {
    assert!(row < STRIP && border.len() == tiles.len());
    let mut best = T::TOP;
    for (cell, tile) in border.iter_mut().zip(tiles) {
        *cell = std::array::from_fn(|field| tile[field][row]);
        best = best.min(cell[H]);
    }
    best
}

// One border holds the last row of the strip above. A rank gets its new
// row only when nothing can read its old one. That is the moment when
// its tile becomes free, and for the source the end of the strip.
pub(super) fn solve<T: Lane, const N: usize, const F: usize>(
    req: Request<'_, N>, fees: Fees<T, N>, mask: Option<Envelope<'_>>, limit: usize, ring: Ring,
    cache: &mut Vec<State<u16, F>>,
) -> Result<Option<(usize, usize)>, Error> {
    let Request { dag, query, ends, .. } = req;
    let (m, width) = (query.len(), dag.width());
    let mut spill = Vec::new();
    let (border, tiles) = divide::<T, F>(cache, &mut spill, width, Some(ring.tiles))?;
    fees.start(ends, dag, border);
    let mut old = 0..width;
    for (j, part) in query.chunks(STRIP).enumerate() {
        let span = match mask {
            None => 0..width,
            Some(mask) if j == 0 => mask.strip(j, m),
            Some(mask) => mask.next(j, m, Border { first: old.start, cells: &border[old.clone()] }),
        };
        if span.is_empty() { return Ok(None); }
        let letters = lanes(part);
        let row = part.len() - 1;
        let first = old.start;
        let mut best;
        if ring.turns() {
            best = T::TOP;
            ring.visit(span.clone(), border, tiles, |place, ranks, border, tiles| {
                let above = Border { first, cells: &border[old.clone()] };
                T::fill(fees, dag, &letters, above, tiles, place, ranks);
            }, |_, cells, tiles| best = best.min(save(cells, tiles, row)));
        } else {
            let place = Flat(span.start);
            let above = Border { first, cells: &border[old.clone()] };
            T::fill(fees, dag, &letters, above, tiles, place, span.clone());
            best = save(&mut border[span.clone()], &tiles[..span.len()], row);
        }
        // Every complete walk passes through this query row.
        if best.into() > limit { return Ok(None); }
        old = span;
    }
    let last = Layer { border: Border { first: old.start, cells: &border[old] }, ..Default::default() };
    Ok(ends.finish::<N>(dag, last, limit))
}

#[cfg(test)]
mod tests {
    use super::super::Lengths;
    use super::*;
    use crate::affine::Gap;
    use crate::graph::tests::oracle::Input;
    use crate::graph::{Dag, Ends, Prices, SINK, SOURCE};

    // Shrink the ring to its least size and require the wide price and
    // preferred end. An entire strip has to agree with all of them.
    fn agree<T: Lane, const N: usize, const F: usize>(dag: &Dag, q: &[u8], prices: Prices<N>, ends: Ends) -> usize {
        let want = prices.score(ends, q, dag, usize::MAX, &mut Vec::new()).unwrap().unwrap();
        let path = prices.place(ends, q, dag, usize::MAX, &mut Vec::new(), 17).unwrap().unwrap();
        assert_eq!(want, path.alignment.score);
        let report = |(price, rank)| (price, dag.id(rank));
        let fees = Fees::<T, N>::new(prices).unwrap();
        let limit = fees.limit().unwrap();
        let expected = (want <= limit).then_some((want, path.end));
        let width = dag.width();
        let mut rings = vec![Ring { tiles: width, slots: None, batch: usize::MAX, reach: dag.reach() }];
        rings.extend([1, 2, 3, 7, 32].map(|batch| Ring::new(dag.reach(), width, batch)));
        // Reused storage starts with prices that look attractive.
        let mut cache = vec![[0; F]; 7];
        let lengths = Lengths::new(dag).unwrap().unwrap();
        for &ring in &rings {
            let req = Request { prices, ends, query: q, dag, cutoff: usize::MAX };
            let actual = solve::<T, N, F>(req, fees, None, limit, ring, &mut cache).unwrap();
            assert_eq!(actual.map(report), expected, "{ring:?}");
            cache.fill([0; F]);
            if ends.anchored() {
                // The mask keeps every path within its own budget.
                for k in [want, want + 1, want.saturating_sub(1), limit] {
                    let k = k.min(limit);
                    let mask = Envelope::new(&lengths, q.len(), prices.gaps(k), ends);
                    let Some(mask) = mask else { assert!(want > k); continue };
                    let pitch = (0..q.len().div_ceil(STRIP)).map(|j| mask.strip(j, q.len()).len()).max().unwrap_or(0);
                    let ring = ring.slots.map_or(Ring { tiles: pitch, ..ring }, |_| Ring::new(dag.reach(), pitch, ring.batch));
                    let got = solve::<T, N, F>(req, fees, Some(mask), k, ring, &mut cache).unwrap();
                    assert_eq!(got.map(report), (want <= k).then_some((want, path.end)), "{ring:?} at {k}");
                }
            }
        }
        rings.iter().filter(|r| r.slots.is_some()).count()
    }

    fn every_mode(input: &Input, q: &[u8]) -> usize {
        let mut dag = Dag::new(&input.nodes, &input.edges).unwrap();
        dag.reverse_incoming();
        let mut rings = 0;
        for (x, o, e) in [(2, 5, 1), (1, 0, 1), (9, 3, 4)] {
            let gap = Gap { open: o, extend: e };
            for ends in [Ends::Global, Ends::Prefix, Ends::Infix] {
                let p = Prices::new(x, [gap]).unwrap();
                rings += agree::<u8, 1, 3>(&dag, q, p, ends) + agree::<u16, 1, 3>(&dag, q, p, ends);
            }
            for other in [Gap { open: o + 4, extend: 1 }, Gap { open: 0, extend: 3 }] {
                let p = Prices::new(x, [gap, other]).unwrap();
                for ends in [Ends::Global, Ends::Prefix, Ends::Infix] {
                    rings += agree::<u8, 2, 5>(&dag, q, p, ends) + agree::<u16, 2, 5>(&dag, q, p, ends);
                }
            }
        }
        rings
    }

    #[test]
    fn rings_reproduce_whole_strips() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut draw = |n: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 20) as usize % n
        };
        // Unoptimized builds are hundreds of times slower.
        let rounds = if cfg!(debug_assertions) { 2 } else { 60 };
        let mut rings = 0;
        for round in 0..rounds {
            let text: Vec<u8> = (0..20 + draw(120)).map(|_| b"ACGT"[draw(4)]).collect();
            let n = text.len();
            let mut input = Input::chain(&text);
            // Skips of one fixed length keep the reach near the ring's
            // limits. Endpoint edges can span the whole graph.
            let skip = 2 + round % 17;
            for _ in 0..draw(9) {
                let u = 1 + draw(n - skip);
                input.edges.push((u, u + skip));
            }
            if round % 3 == 0 { input.edges.extend([(SOURCE, n), (SOURCE, n / 2), (2, SINK), (n / 3, SINK)]); }
            input.edges.sort_unstable();
            input.edges.dedup();
            let mut q = text;
            for _ in 0..draw(12) { let i = draw(q.len()); q[i] = b"ACGT"[draw(4)]; }
            let i = draw(q.len());
            match round % 4 {
                0 => { q.drain(i..(i + 9).min(n)); }
                1 => { q.splice(i..i, [b'A'; 70]); }
                _ => {}
            }
            for len in [q.len(), q.len().min(64), q.len().min(65), 0] { rings += every_mode(&input, &q[..len]); }
        }
        assert!(rings > 150 * rounds, "only {rings} rings were small enough");
    }

    // Every slot is read by its last possible reader, right before a new
    // rank takes the slot. One slot less would lose the best path.
    #[test]
    fn the_longest_edge_reads_the_oldest_tile() {
        for skip in (1..=40).step_by(if cfg!(debug_assertions) { 6 } else { 1 }) {
            let n = 400;
            let text: Vec<u8> = (0..n).map(|i| b"ACGT"[(i * i / 7 + i) % 4]).collect();
            let mut input = Input::chain(&text);
            let mut q = vec![];
            let mut next = 1;
            for u in (3..n - 50).step_by(47) {
                if skip > 1 { input.edges.push((u, u + skip)); }
                q.extend(&text[next - 1..u]);
                next = u + skip;
            }
            q.extend(&text[next - 1..]);
            let dag = Dag::new(&input.nodes, &input.edges).unwrap();
            assert_eq!(dag.reach(), skip);
            let ring = Ring::new(skip, dag.width(), 1);
            assert_eq!(ring.slots, Some((skip + 1).next_power_of_two()));
            let p = Prices::new(2, [Gap { open: 5, extend: 1 }]).unwrap();
            assert_eq!(p.score(Ends::Global, &q, &dag, 0, &mut Vec::new()), Ok(Some(0)));
            assert!(agree::<u16, 1, 3>(&dag, &q, p, Ends::Global) == 5);
            agree::<u8, 1, 3>(&dag, &q, p, Ends::Global);
        }
    }

    #[test]
    fn ring_sizes() {
        let sizes = |reach, pitch| { let r = Ring::new(reach, pitch, BATCH); (r.tiles, r.slots, r.batch) };
        assert_eq!(sizes(1, 34), (34, None, usize::MAX));
        assert_eq!(sizes(1, 65), (65, None, usize::MAX));
        assert_eq!(sizes(1, 66), (65, Some(64), 63));
        assert_eq!(sizes(32, 66), (65, Some(64), 32));
        assert_eq!(sizes(33, 129), (129, None, usize::MAX));
        assert_eq!(sizes(33, 130), (129, Some(128), 95));
        assert_eq!(sizes(0, 0), (0, None, usize::MAX));
        assert_eq!(sizes(usize::MAX, usize::MAX), (usize::MAX, None, usize::MAX));
    }
}
