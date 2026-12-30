//! Eight local similarity lanes per vector. Deletions and pairs
//! reduce incoming fields at the same rank independently. Only the
//! two insertion scans need information from earlier query lanes.

use super::Block;
use super::super::{Border, D, H, I, Place, Range, STRIP, Tile};
use std::array::from_fn;
use wide::{bytemuck::cast, u16x8 as V};

#[inline(always)]
fn slide(x: V, prev: V) -> V {
    V::from_array(from_fn(|i| if i == 0 { prev.as_array()[7] } else { x.as_array()[i - 1] }))
}

#[inline(always)]
fn shift<const S: usize>(x: V) -> V {
    V::from_array(from_fn(|i| if i < S { 0 } else { x.as_array()[i - S] }))
}

pub(super) fn fill<const N: usize, const F: usize, const LOCAL: bool, P: Place>(
    block: &Block<'_, N, LOCAL>,
    border: Border<'_, u16, F>, tiles: &mut [Tile<u16, F>], place: P, ranks: Range<usize>,
) {
    const K: usize = STRIP / 8;
    let (c, dag) = (block.fees, block.job.dag);
    let q: [V; K] = cast(block.letters);
    let first = c.first.map(V::splat);
    let ext = c.extend.map(V::splat);
    let two = c.extend.map(|e| V::splat(e.saturating_mul(2)));
    let four = c.extend.map(|e| V::splat(e.saturating_mul(4)));
    let reward = V::splat(block.job.reward as u16);
    let x = V::splat(c.mismatch);
    if ranks.start == 0 { tiles[0] = [[0; STRIP]; F]; }
    for v in ranks.start.max(1)..ranks.end {
        let (&p, rest) = dag.incoming(v).split_first().unwrap();
        let mut h: [V; K] = cast(tiles[place.of(p)][H]);
        let mut d: [[V; K]; N] = from_fn(|f| cast(tiles[place.of(p)][D + 2 * f]));
        let mut diag = border.cells[p][H];
        for &u in rest {
            diag = diag.max(border.cells[u][H]);
            let best: [V; K] = cast(tiles[place.of(u)][H]);
            for j in 0..K { h[j] = h[j].max(best[j]); }
            for f in 0..N {
                let del: [V; K] = cast(tiles[place.of(u)][D + 2 * f]);
                for j in 0..K { d[f][j] = d[f][j].max(del[j]); }
            }
        }
        let label = V::splat(u16::from(dag.byte(v)));
        let above = border.cells[v];
        let mut prev = V::splat(above[H]);
        let mut prior = V::splat(diag);
        let mut ins: [V; N] = from_fn(|f| V::splat(above[I + 2 * f]));
        let mut out = [[V::ZERO; K]; F];
        for j in 0..K {
            let pair = slide(h[j], prior);
            let mut base = q[j].simd_eq(label).select(pair.saturating_add(reward), pair.saturating_sub(x));
            for f in 0..N {
                let del = h[j].saturating_sub(first[f]).max(d[f][j].saturating_sub(ext[f]));
                out[D + 2 * f][j] = del;
                base = base.max(del);
            }
            // Each line scans openings from the preceding base,
            // plus the paid carry at lane zero. A shift by k costs
            // k extensions. Clipping that fee at MAX still yields
            // zero on subtraction from any lane.
            let mut best = base;
            for f in 0..N {
                let open = slide(base, prev).saturating_sub(first[f]);
                let z = open.max(slide(V::ZERO, ins[f]).saturating_sub(ext[f]));
                let z = z.max(shift::<1>(z).saturating_sub(ext[f]));
                let z = z.max(shift::<2>(z).saturating_sub(two[f]));
                let z = z.max(shift::<4>(z).saturating_sub(four[f]));
                ins[f] = z;
                best = best.max(z);
            }
            // H is complete. Restore openings from the other line,
            // even for a losing field needed on a later seam.
            for f in 0..N {
                if N == 2 {
                    ins[f] = ins[f].max(slide(best, prev).saturating_sub(first[f]));
                }
                out[I + 2 * f][j] = ins[f];
            }
            out[H][j] = best;
            prev = best;
            prior = h[j];
        }
        tiles[place.of(v)] = out.map(cast);
    }
}
