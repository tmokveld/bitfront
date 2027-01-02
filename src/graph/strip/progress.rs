//! Tighten a global trial one strip at a time. Every affordable walk
//! crosses the saved border, possibly inside either kind of gap.

use super::{Border, Dag, Error, H, Lane, Range, STRIP, reserved};

pub(super) struct Progress {
    level: Vec<usize>,
    slope: usize,
}

impl Progress {
    // At v take the earliest parent of any byte ranked v or later.
    // These ranks are nondecreasing and strictly below v. Replacing
    // each by one plus its parent's level therefore gives nondecreasing
    // levels, rising by at most one on *every* byte edge, even a jump.
    pub fn new(dag: &Dag, slope: usize) -> Result<Self, Error> {
        let mut level = reserved(dag.width())?;
        level.resize(dag.width(), 0);
        let mut first = dag.width();
        for v in (1..dag.width()).rev() {
            for &u in dag.incoming(v) { first = first.min(u); }
            level[v] = first;
        }
        for v in 1..dag.width() { level[v] = level[level[v]] + 1; }
        Ok(Self { level, slope })
    }

    // Before seeing any prices, bound progress from the source. This
    // also bounds the space we must reserve for the whole trial.
    pub fn end(&self, last: usize, limit: usize) -> usize {
        let high = last.saturating_add(limit / self.slope);
        self.level.partition_point(|&p| p <= high)
    }

    pub fn narrow<T: Lane, const F: usize>(
        &self, span: &mut Range<usize>, suffix: &[(usize, usize)], left: usize,
        limit: usize, row: Border<'_, T, F>,
    ) {
        let mut first = span.end;
        let mut gaps = 0;
        let mut high = 0;
        for (i, cell) in row.cells.iter().enumerate() {
            // H at this cut is no dearer than the field in use. An
            // open gap has paid its opening, so charge only extensions.
            let Some(spare) = limit.checked_sub(cell[H].into()) else { continue };
            let v = row.first + i;
            let (s, t) = suffix[v];
            let r = spare / self.slope;
            if s > left + r || t + r < left { continue; }

            // Remaining insertions I and deletions D satisfy I+D <= r
            // and left-I+D <= t. All D could occur in the next strip.
            let deletes = r.min((t + r - left) / 2);
            first = first.min(v);
            gaps = gaps.max(r);
            high = high.max(self.level[v] + deletes);
        }
        // Keep the union over cuts. A destination also needs enough
        // suffix bytes plus the unspent gaps to finish the query.
        let rows = left.min(STRIP);
        let need = left.saturating_sub(rows + gaps);
        span.start = span.start.max(first);
        span.end = span.end.min(self.level.partition_point(|&p| p <= high + rows))
            .min(suffix.partition_point(|&(_, t)| t >= need))
            .max(span.start);
    }
}
