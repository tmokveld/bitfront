//! Reduce graph predecessors independently in each query lane. Only
//! insertion depends on earlier lanes at the same rank.

use super::{Border, D, Dag, Fees, H, I, Lane, Range, STRIP, Tile};
use std::array::from_fn;
use wide::{bytemuck::cast, u8x16, u16x8};

// The source has no pair or deletion offers. In the two-line case
// closing the cheaper insertion can improve the other line's opening.
fn source<T: Lane, const L: usize, const F: usize>(
    c: Fees<T, L>, mut cell: [T; F],
) -> Tile<T, F> {
    let mut tile = [[T::TOP; STRIP]; F];
    if L == 1 {
        // An extension is never dearer than reopening on this line.
        let mut price = c.gap(0, cell[H], cell[I]);
        let row = from_fn(|_| {
            let here = price;
            price = price.add(c.extend[0]);
            here
        });
        tile[H] = row;
        tile[I] = row;
        return tile;
    }
    let (completed, gaps) = tile.split_first_mut().unwrap();
    for (j, best) in completed.iter_mut().enumerate() {
        for f in 0..L {
            let i = I + 2 * f;
            let paid = c.gap(f, cell[H], cell[i]);
            cell[i] = paid;
            gaps[i - 1][j] = paid;
            *best = (*best).min(paid);
        }
        cell[H] = *best;
    }
    tile
}

macro_rules! lanes {
    ($t:ty, $vector:ty, $n:literal, $($j:literal),+) => {
        impl Lane for $t {
            const LANES: usize = $n;
            const TOP: Self = Self::MAX;

            fn add(self, fee: Self) -> Self { self.saturating_add(fee) }

            fn fill<const L: usize, const F: usize>(
                c: Fees<Self, L>, dag: &Dag, part: &[u8], border: Border<'_, Self, F>,
                tiles: &mut [Tile<Self, F>], span: Range<usize>,
            ) {
                type V = $vector;
                const N: usize = $n;
                const K: usize = STRIP / N;

                #[inline(always)]
                fn slide(x: V, prev: V) -> V {
                    V::from_array(from_fn(|i| {
                        if i == 0 { prev.as_array()[N - 1] } else { x.as_array()[i - 1] }
                    }))
                }

                #[inline(always)]
                fn shift<const S: usize>(x: V) -> V {
                    V::from_array(from_fn(|i| if i < S { <$t>::MAX } else { x.as_array()[i - S] }))
                }

                // A partial final strip has no outgoing border. No
                // live lane depends on a later (possibly padded) byte.
                let query: [V; K] = from_fn(|j| V::from_array(from_fn(|i| {
                    part.get(j * N + i).copied().unwrap_or(0) as $t
                })));
                let lo = span.start;
                if lo == 0 { tiles[0] = source(c, border.at(0)); }
                let first = c.first.map(V::splat);
                let extend = c.extend.map(V::splat);
                let mismatch = V::splat(c.mismatch);
                let down = c.extend.map(|e| {
                    V::from_array(from_fn(|i| e.saturating_mul((N - 1 - i) as $t)))
                });
                let up: [V; L] = from_fn(|f| down[f].saturating_add(first[f]));
                let step = c.extend.map(|e| V::splat(e.saturating_mul(N as $t)));
                let top = [V::splat(Self::TOP); K];

                for v in lo.max(1)..span.end {
                    let (&p, rest) = dag.incoming(v).split_first().unwrap();
                    let (mut h, mut d) = if p < lo {
                        (top, [top; L])
                    } else {
                        let parent = &tiles[p - lo];
                        (cast(parent[H]), from_fn(|f| cast(parent[D + 2 * f])))
                    };
                    // The first diagonal can enter from outside this
                    // strip, on the preceding border. Every open line
                    // has its own minimum over all incoming edges.
                    let mut diag = border.at(p)[H];
                    for &u in rest {
                        if u >= lo {
                            let parent = &tiles[u - lo];
                            let best: [V; K] = cast(parent[H]);
                            for j in 0..K { h[j] = h[j].min(best[j]); }
                            for f in 0..L {
                                let del: [V; K] = cast(parent[D + 2 * f]);
                                for j in 0..K { d[f][j] = d[f][j].min(del[j]); }
                            }
                        }
                        diag = diag.min(border.at(u)[H]);
                    }

                    let label = V::splat(dag.byte(v) as Self);
                    let mut prior = V::splat(diag);
                    let above = border.at(v);
                    let mut prev = V::splat(above[H]);
                    let mut next: [V; L] = from_fn(|f| V::splat(c.gap(f, above[H], above[I + 2 * f])));
                    let mut out = [[V::ZERO; K]; F];
                    // Expand the dependent groups explicitly. The base
                    // price contains every non-insertion offer.
                    let mut group = |j: usize| {
                        let mut base = slide(h[j], prior).saturating_add(
                            query[j].simd_eq(label).select(V::ZERO, mismatch));
                        for f in 0..L {
                            let del = h[j].saturating_add(first[f])
                                .min(d[f][j].saturating_add(extend[f]));
                            out[D + 2 * f][j] = del;
                            base = base.min(del);
                        }
                        let mut best = base;
                        for f in 0..L {
                            // Bias all offers to the end of the register.
                            // Scan inclusive minima, admit the incoming I
                            // and subtract the unused extensions.
                            let r = base.saturating_add(up[f]);
                            let r = r.min(shift::<1>(r));
                            let r = r.min(shift::<2>(r));
                            let r = r.min(shift::<4>(r));
                            let r = if N == 16 { r.min(shift::<8>(r)) } else { r };
                            let paid = r.min(next[f].saturating_add(step[f])).saturating_sub(down[f]);
                            let ins = slide(paid, next[f]);
                            out[I + 2 * f][j] = ins;
                            best = best.min(ins);
                            next[f] = V::splat(paid.as_array()[N - 1]);
                        }
                        if L == 2 {
                            // A continuous gap cannot beat its cheaper
                            // whole line by switching. The independent
                            // scans therefore give H. Restore *both*
                            // paid fields by admitting openings from
                            // the previous H, then form the next seam.
                            let earlier = slide(best, prev);
                            best = base;
                            for f in 0..L {
                                let i = &mut out[I + 2 * f][j];
                                *i = (*i).min(earlier.saturating_add(first[f]));
                                best = best.min(*i);
                            }
                            for f in 0..L {
                                let carry = best.saturating_add(first[f])
                                    .min(out[I + 2 * f][j].saturating_add(extend[f]));
                                next[f] = V::splat(carry.as_array()[N - 1]);
                            }
                            prev = best;
                        }
                        out[H][j] = best;
                        prior = h[j];
                    };
                    $(group($j);)+
                    tiles[v - lo] = out.map(cast);
                }
            }
        }
    };
}

lanes!(u8, u8x16, 16, 0, 1, 2, 3);
lanes!(u16, u16x8, 8, 0, 1, 2, 3, 4, 5, 6, 7);
