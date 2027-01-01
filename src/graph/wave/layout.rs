//! Compact only forced adjacencies. A second exit (including a stop) or
//! a second parent makes a boundary even between consecutive byte ranks.

use super::{Stop, filled};
use crate::graph::{Dag, reserved};

#[derive(Default, Clone, Copy)]
pub(super) struct Segment {
    base: u16,
    pub len: u16,
    pub stop: bool,
    pub longest: u16,
    first: u32,
    count: u16,
}

pub(super) struct Layout<'a> {
    dag: &'a Dag,
    pub segments: Vec<Segment>,
    labels: Vec<u8>,
    ranks: Vec<u16>,
    positions: Vec<(u16, u16)>,
    exits: Vec<u16>,
}

impl<'a> Layout<'a> {
    pub fn new(dag: &'a Dag) -> Result<Self, Stop> {
        let mut layout = Self::compact(dag)?;
        // Every exit enters the first byte of a later segment. Its
        // rank follows all ranks in this segment, even if unrelated
        // chains interleave. Include this segment in the total.
        for s in (0..layout.segments.len()).rev() {
            let part = layout.segments[s];
            let mut suffix = 0;
            for &child in layout.exits(part) {
                debug_assert!(usize::from(child) > s);
                suffix = suffix.max(layout.segments[usize::from(child)].longest);
            }
            layout.segments[s].longest = part.len.checked_add(suffix).ok_or(Stop::Size)?;
        }
        Ok(layout)
    }

    fn compact(dag: &'a Dag) -> Result<Self, Stop> {
        let width = dag.width();
        // Distinct edges bound every degree by width. The byte ranks,
        // offsets and sum of all lengths are at most width - 1.
        if width > u16::MAX as usize || dag.edge_count() > 1 << 20 {
            return Err(Stop::Size);
        }
        if dag.edge_count() == width && width > 1 {
            // In a validated DAG every non-sink has an exit and every
            // non-source has a parent. Equality forces a single walk in
            // rank order. Borrow its labels and use ranks as offsets.
            let mut segments = filled(2, Segment::default())?;
            segments[0].count = 1;
            segments[1].len = (width - 1) as u16;
            segments[1].stop = true;
            return Ok(Self {
                dag, segments, labels: Vec::new(), ranks: Vec::new(),
                positions: Vec::new(), exits: filled(1, 1)?,
            });
        }

        let mut degree = filled(width, 0u16)?;
        for v in 1..=width {
            for &p in dag.incoming(v) { degree[p] += 1; }
        }
        let mut positions = reserved(width)?;
        positions.push((0u16, 0u16)); // Source alone. Real offsets begin at one.
        let mut count = 1;
        for v in 1..width {
            let pos = match dag.incoming(v) {
                &[p] if p != 0 && degree[p] == 1 => {
                    let (s, j) = positions[p];
                    (s, j + 1)
                }
                _ => {
                    count += 1;
                    ((count - 1) as u16, 1)
                }
            };
            positions.push(pos);
        }
        let mut segments = filled(count, Segment::default())?;
        for &v in dag.incoming(width) { segments[positions[v].0 as usize].stop = true; }
        for &(s, j) in &positions { segments[s as usize].len = j; }
        let mut base = 0;
        for part in &mut segments {
            part.base = base;
            base += part.len;
        }

        // The topological ranks of distinct segments may interleave.
        let mut labels = filled(width - 1, 0)?;
        let mut ranks = filled(width - 1, 0)?;
        let mut arcs = 0;
        for (v, &(s, j)) in positions.iter().enumerate() {
            let part = &mut segments[s as usize];
            if v > 0 {
                let k = (part.base + j - 1) as usize;
                labels[k] = dag.byte(v);
                ranks[k] = v as u16;
            }
            if j == part.len {
                part.first = arcs;
                arcs += u32::from(degree[v] - u16::from(part.stop));
            }
        }
        drop(degree);
        let mut exits = filled(arcs as usize, 0)?;
        for (v, &(s, j)) in positions.iter().enumerate() {
            if j != 1 { continue; }
            for &p in dag.incoming(v) {
                let part = &mut segments[positions[p].0 as usize];
                exits[part.first as usize + part.count as usize] = s;
                part.count += 1;
            }
        }
        Ok(Self { dag, segments, labels, ranks, positions, exits })
    }

    // A single path normally borrows the DAG in rank order. With
    // many free starts, repeated matching benefits from adjacent bytes.
    pub fn pack_chain(&mut self) -> Result<(), Stop> {
        if self.positions.is_empty() {
            self.labels = reserved(self.dag.width() - 1)?;
            self.labels.extend((1..self.dag.width()).map(|v| self.dag.byte(v)));
        }
        Ok(())
    }

    // A long reference may admit many starts. Before trying them
    // all, look for disjoint query words in the packed labels.
    // Hits can straddle unrelated segments. This only predicts
    // when to retry with DP, never which starts or walks to keep.
    pub fn unlikely_infix(&self, q: &[u8], price: u16) -> bool {
        const WORD: usize = 10;
        const SAMPLES: usize = 128;
        if usize::from(self.segments[0].longest) <= q.len() + q.len() / 4 { return false; }
        // Allow one miss per paid edit or nonadjacent jump. For
        // C byte segments, the ordered segment IDs on a walk can
        // jump by two or more at most floor((C - 1) / 2) times.
        // Include the empty source in the count to require one
        // more miss than that allowance.
        let need = usize::from(price) + self.segments.len() / 2;
        if need > SAMPLES || need > q.len() / WORD { return false; }
        // Look past two isolated hits in an otherwise poor suffix.
        let mut hits = 0;
        let mut misses = 0;
        for word in q.rchunks_exact(WORD).take(SAMPLES) {
            if memchr::memmem::find(&self.labels, word).is_some() {
                hits += 1;
                if hits == 3 { return false; }
            } else {
                misses += 1;
                if misses == need { return true; }
            }
        }
        false
    }

    pub fn position(&self, v: usize) -> (u16, u16) {
        if self.positions.is_empty() { (u16::from(v != 0), v as u16) } else { self.positions[v] }
    }

    pub fn exits(&self, part: Segment) -> &[u16] {
        &self.exits[part.first as usize..][..part.count as usize]
    }

    pub fn rank(&self, part: Segment, j: u16) -> usize {
        if self.positions.is_empty() || j == 0 { return j as usize; }
        self.ranks[(part.base + j - 1) as usize] as usize
    }

    // The cut at offset j has already spent j bytes of the total.
    pub fn infix_starts(
        &self, required: u16, mut emit: impl FnMut(u16, u16) -> Result<(), Stop>,
    ) -> Result<(), Stop> {
        for (s, part) in self.segments.iter().enumerate().rev() {
            let Some(last) = part.longest.checked_sub(required) else { continue; };
            // Only the isolated source owns a cut at offset zero.
            for j in u16::from(s != 0)..=last.min(part.len) {
                emit(s as u16, j)?;
            }
        }
        Ok(())
    }

    pub fn first(&self, s: u16) -> u8 {
        if self.positions.is_empty() { return self.dag.byte(1); }
        self.labels[self.segments[s as usize].base as usize]
    }

    // Never read across a branch, a stop or the work limit.
    pub fn matches(&self, part: Segment, j: u16, q: &[u8]) -> usize {
        let n = usize::from(part.len - j).min(q.len());
        if self.labels.is_empty() {
            // The borrowed chain is in rank order, with no source node.
            // Bound both inputs once instead of indexing the DAG per byte.
            let chain = self.dag.nodes().skip(usize::from(j));
            chain.zip(&q[..n]).take_while(|((_, label), b)| label == *b).count()
        } else {
            let start = usize::from(part.base + j);
            crate::wavefront::common_end::<false>(&q[..n], &self.labels[start..start + n])
        }
    }
}
