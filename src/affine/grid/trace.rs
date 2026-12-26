//! Recover a path from H modulo 256 or 16. Compare the residue of the
//! diagonal step with the pair price. For gaps sum the individual signed
//! differences in wide arithmetic. No predecessor or gap planes are needed.

use super::corridor::Band;
use super::{Edge, History, Model, PAD, Region, TILE, W, Workspace, direct, fill, kernel};
use crate::affine::{Error, Summary};
use crate::alignment::push_run;
use crate::{Op, Run};

// A gap still open at a checkpoint. Reconstruct this piece's gap-ending
// state rather than the cheapest path to the corner. The excess over H
// there is the opening price less the credit already earned.
#[derive(Clone, Copy)]
struct Carry {
    axis: usize,
    piece: usize,
    excess: i64,
}

type Borders = [[i8; TILE + 1]; 2];

struct Block<'a, const BAND: bool> {
    model: Model,
    history: &'a [History],
    band: Band,
    width: usize,
    shift: u32,
    starts: [usize; 2],
    incoming: [&'a [Edge]; 2],
    borders: &'a Borders,
}

impl<const BAND: bool> Block<'_, BAND> {
    fn at(&self, i: usize, j: usize) -> i8 {
        if i == 0 || j == 0 {
            if self.incoming[0].is_empty() {
                let paid = i.saturating_sub(self.starts[0]) + j.saturating_sub(self.starts[1]);
                return (self.model.gap(paid) as i8) << self.shift;
            }
            return self.borders[usize::from(i == 0)][i + j];
        }
        if BAND { return self.band.residue(self.history, i, j); }
        let lane = (i - 1) % W;
        let strip = (i - 1) / W;
        let index = strip * (self.width + PAD) + lane + j - 1;
        if self.shift == 0 { return self.history[index][lane]; }
        // Put the residue in the high nibble. Wrapping subtraction
        // then gives the difference modulo 16, still shifted by four.
        let pair = self.history[index / 2][index % 2 * 16 + lane % 16];
        if lane < 16 { pair << 4 } else { pair & -16 }
    }

    // Prefer the shortest attaining gap, target first. At a wall the
    // incoming offer can continue a gap opened in an earlier block.
    fn gap(&self, i: usize, j: usize, carry: Option<Carry>) -> (Op, usize, Option<Carry>) {
        let model = self.model;
        let pieces = [model.first, model.second];
        let mut last = [self.at(i, j); 2];
        // Stop at the edge of a restricted fill. No optimum leaves it.
        let rooms = if BAND {
            [j.min(self.band.left + j - i.min(self.band.left + j)), i.min(self.band.right + i - j.min(self.band.right + i))]
        } else { [j, i] };
        let mut diff = [carry.map_or(0, |c| c.excess); 2];
        for n in 1..=i.max(j) {
            for axis in 0..2 {
                let room = rooms[axis];
                if n > room || carry.is_some_and(|c| c.axis != axis) { continue; }
                let prev = if axis == 0 { self.at(i, j - n) } else { self.at(i - n, j) };
                diff[axis] += i64::from(last[axis].wrapping_sub(prev) >> self.shift);
                last[axis] = prev;
                let op = [Op::Delete, Op::Insert][axis];
                let fresh = carry.map_or_else(|| model.gap(n), |c| pieces[c.piece].price(n));
                if diff[axis] == fresh { return (op, n, None); }
                if n != room || self.incoming[axis].is_empty() { continue; }

                let edge = self.incoming[axis][[i, j][axis] - 1];
                for (piece, offer) in [edge.first, edge.second].into_iter().enumerate() {
                    if piece == 1 && !model.dual() { break; }
                    if carry.is_some_and(|c| c.piece != piece) { continue; }
                    let credit = i64::from(edge.delta) - i64::from(offer);
                    let p = pieces[piece];
                    if diff[axis] == p.price(n) - credit {
                        let excess = i64::from(p.start - p.extend) - credit;
                        return (op, n, Some(Carry { axis, piece, excess }));
                    }
                }
            }
        }
        unreachable!("an optimal gap must open in this block or cross its boundary")
    }
}

impl Workspace {
    // Tile boundaries are relative to the start of each slab.
    // Each visited tile is refilled once, and only up to the current
    // endpoint. The incoming edge strides still use the original height.
    fn refill<'a, const BAND: bool>(
        &'a mut self, model: Model, q: &[u8], m: usize, i: usize, j: usize, borders: &'a mut Borders,
    ) -> Block<'a, BAND> {
        let row = (i - 1) / self.height * self.height;
        let slab = self.slabs[row / self.height];
        let inner = (j - 1 - slab.column) / TILE * TILE;
        let col = slab.column + inner;
        let (height, width) = (i - row, j - col);
        let full = self.height.min(q.len() - row);
        let offset = slab.offset + inner + (inner / TILE) * full;
        let incoming = [&self.saved[offset..offset + height], &self.saved[offset + full..offset + full + width]];
        for (edge, axis) in incoming.iter().zip(&mut *borders) {
            for (k, e) in edge.iter().enumerate() { axis[k + 1] = axis[k].wrapping_add(e.delta); }
        }
        let (side, top) = self.edges.split_at_mut(height);
        side.copy_from_slice(incoming[0]);
        top[..width].copy_from_slice(incoming[1]);
        let symbols = kernel::columns(&self.symbols[..m + 2 * PAD], col, width);
        fill::<true>(model, &q[row..i], symbols, top, side, &mut self.history);
        Block { model, history: &self.history, band: Band::default(), width, shift: 0, starts: [0, 0], incoming, borders }
    }

    pub(in crate::affine) fn trace(
        &mut self, model: Model, region: Region, q: &[u8], t: &[u8], score: usize, mut runs: Option<&mut Vec<Run>>,
    ) -> Result<Summary, Error> {
        self.visit(model, region, q, t, score, |op, len| {
            if let Some(out) = runs.as_deref_mut() { push_run(out, op, len).map_err(|_| Error::InputTooLong)?; }
            Ok(())
        })
    }

    // A pilot can consume the steps directly, without allocating runs
    // or putting any provisional operations in the caller's result.
    pub(super) fn visit(
        &mut self, model: Model, region: Region, q: &[u8], t: &[u8], score: usize,
        emit: impl FnMut(Op, usize) -> Result<(), Error>,
    ) -> Result<Summary, Error> {
        #[cfg(test)]
        crate::affine::tests::path_work();
        if let Region::Global { prefix, suffix } = region {
            if self.guide.known() {
                return self.guide.trace(q.len(), t.len(), (prefix, suffix), score, emit);
            }
            if let Some(path) = &self.period {
                return path.trace(q, t, (prefix, suffix), score, emit);
            }
        }
        if self.band.active() {
            self.walk::<true>(model, region, q, t, score, emit)
        } else {
            self.walk::<false>(model, region, q, t, score, emit)
        }
    }

    fn walk<const BAND: bool>(
        &mut self, model: Model, region: Region, q: &[u8], t: &[u8], score: usize,
        mut emit: impl FnMut(Op, usize) -> Result<(), Error>,
    ) -> Result<Summary, Error> {
        let shift = if !BAND && model.packed() && matches!(region, Region::Global { .. }) { 4 } else { 0 };
        let (prefix, suffix, starts, end) = match region {
            Region::Global { prefix, suffix } => (prefix, suffix, [0, 0], [q.len(), t.len()]),
            Region::Free { starts, end } => (0, 0, starts, end),
        };
        let q = &q[prefix..q.len() - suffix];
        let t = &t[prefix..t.len() - suffix];
        let (n, m) = (q.len(), t.len());
        let (mut i, mut j) = (end[0] - prefix - suffix, end[1] - prefix - suffix);
        emit(Op::Match, suffix)?;
        let mut matches = prefix + suffix;
        let mut carry: Option<Carry> = None;
        // What the path to (i, j) costs in its own gap state.
        let mut price = score as i64;
        let mut borders = [[0; TILE + 1]; 2];
        while i != 0 && j != 0 {
            let (row, col, block) = if BAND || direct(n, m) {
                (0, 0, Block::<BAND> { model, history: &self.history, band: self.band, width: m, shift, starts, incoming: [&[], &[]], borders: &borders })
            } else {
                if self.rows.active { self.resume(model, q, m, i, j, price).map_err(|_| Error::InputTooLong)?; }
                let block = self.refill(model, q, m, i, j, &mut borders);
                (i - block.incoming[0].len(), j - block.width, block)
            };
            // Packed diagonal increases never exceed 14. A losing
            // mismatch must not wrap to a possible step (e.g. 16 to 0).
            let mismatch = if block.shift == 4 { model.mismatch.min(15) } else { model.mismatch };
            while i > row && j > col {
                let (y, x) = (i - row, j - col);
                let same = q[i - 1] == t[j - 1];
                let step = if same { 0 } else { mismatch };
                if carry.is_none() && block.at(y, x).wrapping_sub(block.at(y - 1, x - 1)) == step << block.shift {
                    i -= 1;
                    j -= 1;
                    price -= i64::from(step);
                    matches += usize::from(same);
                    emit(if same { Op::Match } else { Op::Mismatch }, 1)?;
                } else {
                    let (op, len, next) = block.gap(y, x, carry);
                    let pieces = [model.first, model.second];
                    price -= match (carry, next) {
                        (_, Some(c)) => len as i64 * i64::from(pieces[c.piece].extend),
                        (Some(c), None) => pieces[c.piece].price(len),
                        (None, None) => model.gap(len),
                    };
                    carry = next;
                    if op == Op::Delete { j -= len; } else { i -= len; }
                    emit(op, len)?;
                }
            }
        }
        let (a, b) = (i.min(starts[0]), j.min(starts[1]));
        emit(Op::Insert, i - a)?;
        emit(Op::Delete, j - b)?;
        emit(Op::Match, prefix)?;
        Ok(Summary { query: a..end[0], target: b..end[1], score, matches })
    }
}
