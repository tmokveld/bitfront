//! Reduce graph predecessors independently in each query lane. Only
//! insertion depends on earlier lanes at the same rank.

use super::{Border, D, Dag, Fees, H, I, Lane, Range, STRIP, Tile};
use std::array::from_fn;
use wide::{bytemuck::cast, u8x16, u16x8};

macro_rules! lanes {
    ($t:ty, $vector:ty, $n:literal, $($j:literal),+) => {
        impl Lane for $t {
            const LANES: usize = $n;
            const TOP: Self = Self::MAX;

            fn add(self, fee: Self) -> Self { self.saturating_add(fee) }

            fn fill(
                c: Fees<Self>, dag: &Dag, part: &[u8], border: Border<'_, Self>,
                tiles: &mut [Tile<Self>], span: Range<usize>,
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
                if lo == 0 {
                    let mut price = c.gap(border.at(0)[H], border.at(0)[I]);
                    let row = from_fn(|_| {
                        let here = price;
                        price = price.add(c.extend);
                        here
                    });
                    tiles[0] = [row, row, [Self::TOP; STRIP]];
                }
                let first = V::splat(c.first);
                let extend = V::splat(c.extend);
                let mismatch = V::splat(c.mismatch);
                let down = V::from_array(from_fn(|i| c.extend.saturating_mul((N - 1 - i) as $t)));
                let up = down.saturating_add(first);
                let step = V::splat(c.extend.saturating_mul(N as $t));
                let top = [V::splat(Self::TOP); K];

                for v in lo.max(1)..span.end {
                    let (&p, rest) = dag.incoming(v).split_first().unwrap();
                    let (mut h, mut d) = if p < lo {
                        (top, top)
                    } else {
                        (cast(tiles[p - lo][H]), cast(tiles[p - lo][D]))
                    };
                    // At the first query byte the diagonal can enter
                    // from outside this strip, on the previous border.
                    let mut diag = border.at(p)[H];
                    for &u in rest {
                        if u >= lo {
                            let best: [V; K] = cast(tiles[u - lo][H]);
                            let del: [V; K] = cast(tiles[u - lo][D]);
                            for j in 0..K {
                                h[j] = h[j].min(best[j]);
                                d[j] = d[j].min(del[j]);
                            }
                        }
                        diag = diag.min(border.at(u)[H]);
                    }

                    let label = V::splat(dag.byte(v) as Self);
                    let mut prior = V::splat(diag);
                    let mut next = V::splat(c.gap(border.at(v)[H], border.at(v)[I]));
                    let mut out = [[V::ZERO; K]; 3];
                    // Expand the dependent groups explicitly. In lane i
                    // let B be the best non-insertion. The next I is
                    // min(B + first, I + extend), since extending never
                    // costs more than reopening from an insertion.
                    let mut group = |j: usize| {
                        let pair = slide(h[j], prior).saturating_add(
                            query[j].simd_eq(label).select(V::ZERO, mismatch));
                        let del = h[j].saturating_add(first).min(d[j].saturating_add(extend));
                        let b = pair.min(del);
                        // Bias every offer to the end of the register.
                        // Scan inclusive minima, admit the incoming I
                        // and subtract each lane's unused extensions.
                        let r = b.saturating_add(up);
                        let r = r.min(shift::<1>(r));
                        let r = r.min(shift::<2>(r));
                        let r = r.min(shift::<4>(r));
                        let r = if N == 16 { r.min(shift::<8>(r)) } else { r };
                        let paid = r.min(next.saturating_add(step)).saturating_sub(down);
                        let ins = slide(paid, next);
                        out[H][j] = b.min(ins);
                        out[I][j] = ins;
                        out[D][j] = del;
                        next = V::splat(paid.as_array()[N - 1]);
                        prior = h[j];
                    };
                    $(group($j);)+
                    tiles[v - lo] = cast(out);
                }
            }
        }
    };
}

lanes!(u8, u8x16, 16, 0, 1, 2, 3);
lanes!(u16, u16x8, 8, 0, 1, 2, 3, 4, 5, 6, 7);
