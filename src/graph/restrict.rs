//! A column hint for a single global alignment. The hint affects work
//! only. A trial either separates every omitted path strictly from the
//! retained winner, or leaves the original problem to the full solver.

use super::scalar::{INF, Row};
use super::trace::{Cursor, history, spacing};
use super::{Aligner, Alignment, Cell, Dag, Ends, Error, Prices, reserved};
use std::ops::Range;

#[cfg(test)]
mod tests;

const DEAD: Cell = Cell::DEAD;
const HALF_WIDTH: usize = 128;

// Avoid setup on small problems and limit repeated work when alternatives
// proliferate. These thresholds have no role in the certificate.
fn eligible(m: usize, vertices: usize, edges: usize, columns: usize) -> bool {
    m >= 512 && vertices >= 384
        && (m.div_ceil(2)..=m.saturating_mul(2)).contains(&columns)
        && edges <= vertices.min(m).saturating_add(1).saturating_mul(4)
}

impl Aligner {
    // Only the progressive caller has the current column order. Keep a
    // snapshot independent of this data and never retain a guide on reuse.
    pub(crate) fn align_columns(
        &mut self, query: &[u8], dag: &Dag, columns: usize,
        column: impl Fn(usize) -> Result<usize, Error>,
    ) -> Result<Alignment, Error> {
        // The packed global solver has its own strict length trial
        // and unrestricted retry in the original rank order.
        #[cfg(test)]
        if self.core.control.force != super::adaptive::Force::Auto {
            return self.align(query, dag);
        }
        if !super::strip::eligible(self.core.prices, dag, query.len())
            && eligible(query.len(), dag.nodes().len(), dag.edge_count(), columns)
            && let Ok(Some(hit)) = self.trial(query, dag, columns, HALF_WIDTH, column)
        {
            #[cfg(test)]
            {
                self.core.control.last = super::adaptive::Route {
                    engine: Some(super::adaptive::Engine::Columns), ..Default::default()
                };
            }
            return Ok(hit);
        }
        // Release all speculative storage before retrying, including on
        // invalid levels, allocation refusal or an unrepresentable price.
        self.align(query, dag)
    }

    fn trial(
        &self, query: &[u8], dag: &Dag, columns: usize, width: usize,
        column: impl Fn(usize) -> Result<usize, Error>,
    ) -> Result<Option<Alignment>, Error> {
        let mut levels = reserved(dag.width())?;
        levels.push(0);
        for (id, _) in dag.nodes() {
            let j = column(id)?;
            if j >= columns { return Err(Error::InvalidGraph); }
            levels.push(j + 1);
        }
        let band = Band::new(dag, query.len(), &levels, width)?;
        drop(levels);
        band.solve(self.core.prices, query, spacing::<1>(query.len(), band.width))
    }
}

// A restricted row stores one contiguous range of ranks. Looking outside
// that range must never see stale prices in the unused end of a buffer.
#[derive(Clone, Copy, Default)]
struct Active<'a> {
    first: usize,
    cells: &'a [Cell],
}

impl Row for Active<'_> {
    fn at(self, rank: usize) -> Cell {
        rank.checked_sub(self.first).and_then(|i| self.cells.get(i)).copied().unwrap_or(DEAD)
    }
}

struct Vertex {
    lo: usize,
    hi: usize,
    arcs: Range<usize>,
    until: usize,
    shortest: usize,
    longest: usize,
}

struct Band {
    graph: Dag,
    vertices: Vec<Vertex>,
    outgoing: Vec<usize>,
    rows: Vec<Range<usize>>,
    width: usize,
}

impl Band {
    fn new(dag: &Dag, m: usize, levels: &[usize], w: usize) -> Result<Self, Error> {
        let (graph, order) = dag.by_level(levels)?;
        let n = graph.width();
        let columns = levels[order[n - 1]];
        let mut vertices = reserved(n)?;
        for v in order {
            // Nearest integer, rounding halves up. A non-source level
            // is positive and at most columns. Products fit in u128.
            let center = if v == 0 { 0 } else {
                ((levels[v] as u128 * m as u128 + (columns / 2) as u128) / columns as u128) as usize
            };
            vertices.push(Vertex {
                lo: center.saturating_sub(w), hi: m.min(center.saturating_add(w)),
                arcs: 0..0, until: 0, shortest: usize::MAX, longest: 0,
            });
        }

        // Transpose byte edges for the exit scan. Bucket lengths and
        // offsets are bounded by the prepared predecessor list.
        for v in 1..n {
            for &u in graph.incoming(v) { vertices[u].arcs.end += 1; }
        }
        let mut end = 0;
        for a in &mut vertices {
            let start = end;
            end += a.arcs.end;
            a.arcs = start..start;
        }
        let mut outgoing = reserved(end)?;
        outgoing.resize(end, 0);
        // All possible suffixes *after* the vertex. Stopping is a real
        // zero-length choice even if a longer continuation also exists.
        for &v in graph.incoming(n) { vertices[v].shortest = 0; }
        for v in (1..n).rev() {
            let (before, rest) = vertices.split_at_mut(v);
            let next = &rest[0];
            for &u in graph.incoming(v) {
                let a = &mut before[u];
                a.shortest = a.shortest.min(1 + next.shortest);
                a.longest = a.longest.max(1 + next.longest);
                a.until = a.until.max(next.lo);
                outgoing[a.arcs.end] = v;
                a.arcs.end += 1;
            }
        }

        // Both endpoints of the intervals are nondecreasing in rank.
        let mut rows = reserved(m.checked_add(1).ok_or(Error::InputTooLong)?)?;
        let (mut left, mut right, mut width) = (0, 0, 0);
        for i in 0..=m {
            while left < n && vertices[left].hi < i { left += 1; }
            while right < n && vertices[right].lo <= i { right += 1; }
            rows.push(left..right);
            width = width.max(right - left);
        }
        Ok(Self { graph, vertices, outgoing, rows, width })
    }

    fn row<'a>(&self, i: usize, data: &'a [Cell]) -> Active<'a> {
        let span = &self.rows[i];
        Active { first: span.start, cells: &data[..span.len()] }
    }

    // Retain every transition between active cells. A predecessor on
    // this row precedes v, so only the lower edge can exclude it.
    fn fill(&self, p: Prices, q: &[u8], i: usize, prev: &[Cell], row: &mut [Cell]) {
        let span = &self.rows[i];
        let above = if i == 0 { Active::default() } else { self.row(i - 1, prev) };
        if span.start == 0 {
            let src = above.at(0);
            let insert = p.gap(src.best, src.insert);
            row[0] = Cell { best: if i == 0 { 0 } else { insert[0] }, insert, delete: [INF] };
        }
        for v in span.start.max(1)..span.end {
            let (mut best, mut continuing, mut pair) = (INF, INF, INF);
            for &u in self.graph.incoming(v) {
                if u >= span.start {
                    let prior = row[u - span.start];
                    best = best.min(prior.best);
                    continuing = continuing.min(prior.delete[0]);
                }
                pair = pair.min(above.at(u).best);
            }
            if i > 0 && q[i - 1] != self.graph.byte(v) { pair = pair.saturating_add(p.mismatch); }
            let prior = above.at(v);
            let insert = p.gap(prior.best, prior.insert);
            let delete = p.gap(best, [continuing]);
            row[v - span.start] = Cell::complete(pair, insert, delete);
        }
    }

    // Any omitted history has a first omitted transition. Price its
    // cheapest retained prefix, the transition and a lower bound from
    // the successor, where a gap may already be open. Re-entry is free
    // to happen anywhere. Every live terminal at i = m can still stop.
    fn exits(&self, p: Prices, q: &[u8], i: usize, row: &[Cell]) -> u128 {
        let mut floor = INF;
        let span = &self.rows[i];
        let r = q.len() - i;
        for u in span.clone() {
            let a = &self.vertices[u];
            let right = r > 0 && i == a.hi;
            // Once past every successor's lower edge, the only possible
            // escape is at the right boundary, since hi never decreases.
            if !right && i >= a.until { continue; }
            let prefix = row[u - span.start];
            if prefix.best == INF { continue; }
            if right {
                let [ins] = p.gap(prefix.best, prefix.insert);
                floor = floor.min(ins.saturating_add(a.bound(r - 1, p)));
            }
            for &v in &self.outgoing[a.arcs.clone()] {
                let b = &self.vertices[v];
                if i < b.lo {
                    let [del] = p.gap(prefix.best, prefix.delete);
                    floor = floor.min(del.saturating_add(b.bound(r, p)));
                }
                if r > 0 && (i + 1 < b.lo || i + 1 > b.hi) {
                    let fee = if self.graph.byte(v) == q[i] { 0 } else { p.mismatch };
                    floor = floor.min(prefix.best.saturating_add(fee).saturating_add(b.bound(r - 1, p)));
                }
            }
        }
        floor
    }
}

impl Vertex {
    fn bound(&self, remaining: usize, p: Prices) -> u128 {
        let distance = self.shortest.saturating_sub(remaining)
            .max(remaining.saturating_sub(self.longest));
        p.extend[0].saturating_mul(distance as u128)
    }
}

impl Band {
    fn write(&self, p: Prices, q: &[u8], i: usize, layer: usize, table: &mut [Cell]) {
        let (above, next) = table.split_at_mut(layer * self.width);
        let prev = &above[above.len().saturating_sub(self.width)..];
        self.fill(p, q, i, prev, &mut next[..self.width]);
    }

    fn solve(&self, p: Prices, q: &[u8], stride: usize) -> Result<Option<Alignment>, Error> {
        let width = self.width;
        let (mut small, mut large) = (Vec::new(), Vec::new());
        let (saved, table) = history(q.len(), width, stride, &mut small, &mut large)?;
        let blocks = saved.len() / width;
        let mut floor = INF;
        let mut last = 0;
        for i in 0..=q.len() {
            let layer = if i == 0 { 0 } else { 1 + (i - 1) % stride };
            self.write(p, q, i, layer, table);
            last = layer * width;
            let row = &table[last..last + width];
            floor = floor.min(self.exits(p, q, i, row));
            if layer == stride && i != q.len() {
                // Every retained completion crosses this row. If even
                // the cheapest prefix reaches the current exit floor,
                // strict separation is already impossible.
                if self.row(i, row).cells.iter().all(|c| c.best >= floor) { return Ok(None); }
                let end = (i / stride) * width;
                saved[end - width..end].copy_from_slice(row);
                table.copy_within(last..last + width, 0);
            }
        }
        let end = self.row(q.len(), &table[last..]);
        let Some((score, rank)) = Ends::Global.finish(&self.graph, end, usize::MAX) else { return Ok(None) };
        // Equality can hide a tied path with a preferred stable ID.
        if floor <= score as u128 { return Ok(None); }

        let mut cursor = Cursor::new(q.len(), score, rank);
        for block in (0..=blocks).rev() {
            let start = block * stride;
            let part = if block == blocks {
                &q[start..]
            } else {
                if block == 0 {
                    self.write(p, q, 0, 0, table);
                } else {
                    table[..width].copy_from_slice(&saved[(block - 1) * width..block * width]);
                }
                for j in 1..=stride { self.write(p, q, start + j, j, table); }
                &q[start..start + stride]
            };
            cursor.trace(p, &self.graph, part, block == 0, |j| {
                self.row(start + j, &table[j * width..])
            })?;
        }
        Ok(Some(cursor.finish()))
    }
}
