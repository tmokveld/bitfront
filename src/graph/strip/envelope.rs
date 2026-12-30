//! A score budget bounds both ends of every competitive path. Use the
//! union over a strip, keeping every incoming arc and every legal stop.

use super::{Dag, Error, Range, STRIP, reserved};

pub(super) struct Envelope {
    lengths: Vec<(usize, usize)>,
    bottom: usize,
    top: usize,
}

impl Envelope {
    // Each real sink edge offers zero even at an internal vertex.
    // All ranks can reach the sink and lengths are bounded by width - 1.
    pub fn new(dag: &Dag, m: usize, gaps: usize) -> Result<Option<Self>, Error> {
        let width = dag.width();
        let mut lengths = reserved(width)?;
        lengths.resize(width, (usize::MAX, 0usize));
        for &v in dag.incoming(width) { lengths[v].0 = 0; }
        for v in (1..width).rev() {
            let (short, long) = lengths[v];
            for &u in dag.incoming(v) {
                lengths[u].0 = lengths[u].0.min(short + 1);
                lengths[u].1 = lengths[u].1.max(long + 1);
            }
        }
        // The rank order is an implementation detail of preparation.
        // Check it before using binary search, even for a sparse graph.
        if lengths.windows(2).any(|w| w[0].1 < w[1].1) { return Ok(None); }

        // Let [S,L] and [s,t] cover lengths from the source and the
        // current vertex. With n gap bytes used at query prefix i,
        // i+t <= L+n, S <= i+s+n and t+S <= L+s. At least the distance
        // d from m-i to [s,t] remains to pay. Adding the two one-sided
        // bounds and using n+d <= gaps gives m-a <= i+t <= L+a.
        let (s, l) = lengths[0];
        let Some(delta) = m.checked_add(gaps).and_then(|v| v.checked_sub(s)) else {
            return Ok(None);
        };
        let a = delta / 2;
        let top = l.checked_add(a).ok_or(Error::InputTooLong)?;
        if top < m { return Ok(None); }
        Ok(Some(Self { lengths, bottom: m.saturating_sub(a), top }))
    }

    // The first and last query indices are both inclusive. Row zero
    // remains complete. A discarded step and its suffix together with
    // the arriving prefix must cost strictly more than the trial budget.
    pub fn span(&self, first: usize, last: usize) -> Range<usize> {
        let lo = self.lengths.partition_point(|&(_, t)| t > self.top - first);
        let hi = self.lengths.partition_point(|&(_, t)| t >= self.bottom.saturating_sub(last));
        lo..hi
    }

    // The ranks of strip j for a query of m bytes.
    pub fn strip(&self, j: usize, m: usize) -> Range<usize> {
        self.span(j * STRIP + 1, m.min((j + 1) * STRIP))
    }
}
