//! Advance up to 256 rows together. Process each diagonal from high to
//! low so a shifted store supplies the next north inputs without clobbering
//! the last lane of an unread vector.

use super::{BIAS, Edge, Front, History, Model, PAD, W, letters, update};
pub(in crate::affine::grid) use wide::i8x16 as V;

const N: usize = 256;

// Pad the whole plane. A one-byte carry alone would leave the next
// two planes unaligned on every iteration of the vector loop.
#[repr(align(16))]
struct Cut {
    delta: [i8; N + W],
    first: [i8; N + W],
    second: [i8; N + W],
}

impl Cut {
    const EMPTY: Self = Self { delta: [0; N + W], first: [0; N + W], second: [0; N + W] };

    fn set(&mut self, i: usize, e: Edge) {
        self.delta[i] = e.delta;
        self.first[i] = e.first ^ BIAS;
        self.second[i] = e.second ^ BIAS;
    }

    fn get(&self, i: usize) -> Edge {
        Edge { delta: self.delta[i], first: self.first[i] ^ BIAS, second: self.second[i] ^ BIAS }
    }

    #[inline(always)]
    fn load(&self, i: usize) -> Front {
        let get = |s: &[i8]| V::from_array(s[i..i + W].try_into().unwrap());
        Front { delta: get(&self.delta), first: get(&self.first), second: get(&self.second) }
    }

    #[inline(always)]
    fn store(&mut self, i: usize, v: Front) {
        self.delta[i..i + W].copy_from_slice(v.delta.as_array());
        self.first[i..i + W].copy_from_slice(v.first.as_array());
        self.second[i..i + W].copy_from_slice(v.second.as_array());
    }
}

#[inline(always)]
pub(super) fn fill<const DUAL: bool, const TRACE: bool>(
    model: Model, q: &[u8], symbols: &[i8], top: &mut [Edge], left: &mut [Edge], mut trace: &mut [History],
) {
    let m = symbols.len() - 2 * PAD;
    let mut base = 0i8;
    let mut residue = [0i8; N];
    let mut packed = [V::ZERO; N / W];
    for (rows, side) in q.chunks(N).zip(left.chunks_mut(N)) {
        let n = rows.len();
        for (a, slot) in rows.chunks(W).zip(&mut packed) { *slot = letters(a); }
        let mut down = Cut::EMPTY;
        let mut right = Cut::EMPTY;
        for k in 0..n + m - 1 {
            let lo = (k + 1).saturating_sub(m);
            let hi = (k + 1).min(n);
            if k < n {
                right.set(k, side[k]);
                if TRACE {
                    base = base.wrapping_add(side[k].delta);
                    residue[k] = base;
                }
            }
            if k < m { down.set(0, top[k]); }

            for block in (lo / W..hi.div_ceil(W)).rev() {
                let i = block * W;
                let pos = symbols.len() - W - (k - i);
                let word = &symbols[pos..pos + W];
                let (east, south) = update::<DUAL>(model, packed[block], word, right.load(i), down.load(i));
                if TRACE {
                    let h = V::from_array(residue[i..i + W].try_into().unwrap()) + south.delta;
                    residue[i..i + W].copy_from_slice(h.as_array());
                    trace[block * (m + PAD) + k - i] = h.to_array();
                }
                down.store(i + 1, south);
                right.store(i, east);
            }
            if k + 1 >= n { top[k + 1 - n] = down.get(n); }
            if k + 1 >= m { side[lo] = right.get(lo); }
        }
        if TRACE { trace = &mut trace[super::vectors(n, m)..]; }
    }
}
