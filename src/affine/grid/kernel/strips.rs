//! Two interleaved AVX2 strips. Starting the second W clocks later
//! lets it read the first's carry from the previous clock. Both updates
//! can then run independently. Only the final strip can have a short tail.

use super::{Edge, Front, Model, PAD, W, letters, update};
pub(in crate::affine::grid) use wide::i8x32 as V;

impl Front {
    #[inline(always)]
    fn load(edges: &[Edge]) -> Self {
        let lane = |f: fn(&Edge) -> i8| V::from_array(std::array::from_fn(|i| edges.get(i).map_or(0, f)));
        Self { delta: lane(|e| e.delta), first: lane(|e| e.first), second: lane(|e| e.second) }
    }

    #[inline(always)]
    fn lane(self, i: usize) -> Edge {
        Edge {
            delta: self.delta.as_array()[i],
            first: self.first.as_array()[i],
            second: self.second.as_array()[i],
        }
    }

    #[inline(always)]
    fn shift(self, carry: Edge) -> Self {
        let step = |v: V, top| V::from_array(std::array::from_fn(|i| {
            if i == 0 { top } else { v.as_array()[i - 1] }
        }));
        Self {
            delta: step(self.delta, carry.delta),
            first: step(self.first, carry.first),
            second: step(self.second, carry.second),
        }
    }
}

struct Strip {
    letters: V,
    border: Front,
    east: Front,
    south: Front,
    base: V,
    price: V,
}

impl Strip {
    #[inline(always)]
    fn new<const TRACE: bool>(rows: &[u8], side: &[Edge], offset: &mut i8) -> Self {
        let border = Front::load(side);
        let base = V::from_array(std::array::from_fn(|i| {
            if TRACE { *offset = offset.wrapping_add(border.delta.as_array()[i]); }
            *offset
        }));
        let south = Front { delta: V::ZERO, first: V::ZERO, second: V::ZERO };
        Self { letters: letters(rows), border, east: border, south, base, price: base }
    }

    #[inline(always)]
    fn step<const DUAL: bool, const TRACE: bool, const BYTES: usize>(
        &mut self, model: Model, k: usize, word: &[i8], carry: Edge, history: &mut [[i8; BYTES]],
    ) {
        let north = self.south.shift(carry);
        (self.east, self.south) = update::<DUAL>(model, self.letters, word, self.east, north);
        if TRACE {
            self.price += self.south.delta;
            if BYTES == W {
                history[k].copy_from_slice(self.price.as_array());
            } else {
                // Pair lane r and lane r + 16 in a single store. Mask
                // before shifting so no bits spill between adjacent bytes.
                use wide::{bytemuck::cast, u16x8};
                let [low, high]: [u16x8; 2] = cast(self.price);
                let mask = u16x8::splat(0x0f0f);
                let packed: [i8; 16] = cast((low & mask) | ((high & mask) << 4u32));
                history[k].copy_from_slice(&packed);
            }
        }
        if k < PAD {
            // Lane i first consumes the left border at clock i.
            let lanes = V::from_array(std::array::from_fn(|i| i as i8));
            let pad = lanes.simd_gt(V::splat(k as i8));
            self.east.delta = pad.select(self.border.delta, self.east.delta);
            self.east.first = pad.select(self.border.first, self.east.first);
            self.east.second = pad.select(self.border.second, self.east.second);
            if TRACE { self.price = pad.select(self.base, self.price); }
        }
    }
}

#[inline(always)]
pub(super) fn fill<const DUAL: bool, const TRACE: bool, const BYTES: usize>(
    model: Model, q: &[u8], symbols: &[i8], top: &mut [Edge], left: &mut [Edge], mut trace: &mut [[i8; BYTES]],
) {
    let m = symbols.len() - 2 * PAD;
    let mut offset = 0i8;
    let pair = 2 * W;
    let split = if m < pair { 0 } else { q.len() / pair * pair };
    for (rows, side) in q[..split].chunks_exact(pair).zip(left[..split].chunks_exact_mut(pair)) {
        let (a, b) = side.split_at_mut(W);
        let mut first = Strip::new::<TRACE>(&rows[..W], a, &mut offset);
        let mut second = Strip::new::<TRACE>(&rows[W..], b, &mut offset);
        let clocks = if TRACE { m + PAD } else { 0 };
        let (upper, rest) = trace.split_at_mut(clocks);
        let (lower, rest) = rest.split_at_mut(clocks);
        trace = rest;

        let mut lead = symbols.windows(W).rev().enumerate();
        let mut follow = lead.clone();
        for (k, word) in lead.by_ref().take(W) {
            first.step::<DUAL, TRACE, BYTES>(model, k, word, top[k], upper);
        }
        for ((k, word), (l, next)) in lead.zip(follow.by_ref()) {
            let carry = first.south.lane(PAD);
            first.step::<DUAL, TRACE, BYTES>(model, k, word, top[k], upper);
            second.step::<DUAL, TRACE, BYTES>(model, l, next, carry, lower);
            if l >= PAD { top[l - PAD] = second.south.lane(PAD); }
            if k + 1 >= m { a[k + 1 - m] = first.east.lane(k + 1 - m); }
        }
        // Only the first tail clock uses the carry. Lane zero is then
        // past the right boundary and cannot influence another live cell.
        for (l, word) in follow {
            second.step::<DUAL, TRACE, BYTES>(model, l, word, first.south.lane(PAD), lower);
            top[l - PAD] = second.south.lane(PAD);
            b[l + 1 - m] = second.east.lane(l + 1 - m);
        }
    }
    for (rows, side) in q[split..].chunks(W).zip(left[split..].chunks_mut(W)) {
        let mut strip = Strip::new::<TRACE>(rows, side, &mut offset);
        let clocks = m + rows.len() - 1;
        let (record, rest) = trace.split_at_mut(if TRACE { clocks } else { 0 });
        trace = rest;
        for (k, word) in symbols.windows(W).rev().take(clocks).enumerate() {
            strip.step::<DUAL, TRACE, BYTES>(model, k, word, top[k], record);
            if k + 1 >= rows.len() { top[k + 1 - rows.len()] = strip.south.lane(rows.len() - 1); }
            if k + 1 >= m { side[k + 1 - m] = strip.east.lane(k + 1 - m); }
        }
    }
}
