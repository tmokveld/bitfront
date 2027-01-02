//! A score budget bounds both ends of every competitive path. Use the
//! union over a strip, keeping every incoming arc and every legal stop.

use super::{Border, Dag, Ends, Error, Lane, Progress, Range, STRIP, reserved};

// The fewest and the most bytes a path can still spell after each rank.
pub(super) struct Lengths(Vec<(usize, usize)>);

impl Lengths {
    // Each real sink edge offers zero even at an internal vertex.
    // All ranks can reach the sink and lengths are bounded by width - 1.
    pub fn new(dag: &Dag) -> Result<Option<Self>, Error> {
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
        Ok(Some(Self(lengths)))
    }

    // Gap bytes that no alignment of a whole query can avoid.
    pub fn forced(&self, m: usize, ends: Ends) -> usize {
        let (short, long) = self.0[0];
        let deletions = if ends == Ends::Global { short.saturating_sub(m) } else { 0 };
        m.saturating_sub(long).max(deletions)
    }

    pub fn spread(&self) -> usize { self.0[0].1 - self.0[0].0 }
}

// An upper bound on the remaining bytes after rank v. Anchored
// trials have exact suffix lengths. A word scan uses width - 1 - v.
#[derive(Clone, Copy)]
enum Axis<'a> {
    Suffix {
        lengths: &'a [(usize, usize)],
        progress: Option<(&'a Progress, usize)>,
    },
    Ranks(usize),
}

#[derive(Clone, Copy)]
pub(super) struct Envelope<'a> {
    axis: Axis<'a>,
    bottom: usize,
    top: usize,
}

impl<'a> Envelope<'a> {
    // Nothing if every anchored alignment needs more than r gap bytes.
    //
    // Let [S,L] and [s,t] cover lengths from the source and the current
    // vertex. With n gap bytes used at query prefix i,
    // S-n <= i+t <= L+n. A complete alignment needs at least
    // d = max(m-i-t, 0) more and n+d <= r, so i+t >= m-d. Both lower
    // bounds hold with n = d = r and their average gives (S+m-r)/2.
    // A global path also pays for i+s-m > 0. Then i+s <= m+d and
    // t+S <= L+s average to i+t <= L+(m+r-S)/2.
    pub fn new(lengths: &'a Lengths, m: usize, r: usize, ends: Ends) -> Option<Self> {
        debug_assert!(ends.anchored());
        if lengths.forced(m, ends) > r { return None; }
        let (s, l) = lengths.0[0];
        let bottom = m.checked_add(s)?.saturating_sub(r).div_ceil(2).max(m.max(s).saturating_sub(r));
        let slack = if ends == Ends::Global { (m.checked_add(r)? - s) / 2 } else { r };
        let axis = Axis::Suffix { lengths: &lengths.0, progress: None };
        Some(Self { axis, bottom, top: l.checked_add(slack)? })
    }

    pub fn ranks(width: usize, bottom: usize, top: usize) -> Self {
        Self { axis: Axis::Ranks(width), bottom, top }
    }

    pub fn moving(mut self, plan: &'a Progress, limit: usize) -> Self {
        if let Axis::Suffix { progress, .. } = &mut self.axis { *progress = Some((plan, limit)); }
        self
    }

    pub fn changes(self) -> bool { matches!(self.axis, Axis::Suffix { progress: Some(_), .. }) }

    // The first and last query indices are both inclusive. Row zero
    // remains complete. A discarded step and its suffix together with
    // the arriving prefix must cost strictly more than the trial budget.
    pub fn span(self, first: usize, last: usize) -> Range<usize> {
        let (lo, hi) = match self.axis {
            Axis::Suffix { lengths, .. } => (
                lengths.partition_point(|&(_, t)| t > self.top.saturating_sub(first)),
                lengths.partition_point(|&(_, t)| t >= self.bottom.saturating_sub(last)),
            ),
            // bottom <= i + width - 1 - v <= top. The word scan
            // bounds both width and query length before adding them.
            Axis::Ranks(width) => (
                (width - 1 + first).saturating_sub(self.top).min(width),
                (width + last).saturating_sub(self.bottom).min(width),
            ),
        };
        lo..hi.max(lo)
    }

    // The ranks of strip j for a query of m bytes.
    pub fn strip(self, j: usize, m: usize) -> Range<usize> {
        let last = m.min((j + 1) * STRIP);
        let mut span = self.span(j * STRIP + 1, last);
        if let Axis::Suffix { progress: Some((progress, limit)), .. } = self.axis {
            span.end = span.end.min(progress.end(last, limit)).max(span.start);
        }
        span
    }

    // Narrow strip j using the last row of strip j-1.
    pub fn next<T: Lane, const F: usize>(self, j: usize, m: usize, row: Border<'_, T, F>) -> Range<usize> {
        let mut span = self.strip(j, m);
        if let Axis::Suffix { lengths, progress: Some((progress, limit)) } = self.axis {
            progress.narrow(&mut span, lengths, m - j * STRIP, limit, row);
        }
        span
    }

    // All tiles for a query of m bytes.
    pub fn tiles(self, m: usize) -> usize {
        (0..m.div_ceil(STRIP)).map(|j| self.strip(j, m).len()).sum()
    }
}
