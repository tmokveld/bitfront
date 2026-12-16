//! Packed Myers rectangles. Each bit represents a vertical +1 or -1;
//! neither bit means zero. Only restrict an exact boundary to a contiguous
//! subrange, then extend it with paid steps. This preserves unit differences
//! without inventing scores at holes or resetting carries inside a row.

use super::{STEP, alloc};

pub const W: usize = 128;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct V {
    pub p: u128,
    pub m: u128,
}
pub const DOWN: V = V { p: u128::MAX, m: 0 };
#[derive(Copy, Clone, Debug)]
pub struct H {
    p: u8,
    m: u8,
}
pub const RIGHT: H = H { p: 1, m: 0 };
impl H {
    pub fn value(self) -> i32 {
        self.p as i32 - self.m as i32
    }
}
impl V {
    pub fn sum(self) -> i32 {
        self.p.count_ones() as i32 - self.m.count_ones() as i32
    }
    pub fn part(self, n: usize) -> i32 {
        if n == W {
            return self.sum();
        }
        let mask = (1u128 << n) - 1;
        (self.p & mask).count_ones() as i32 - (self.m & mask).count_ones() as i32
    }
    #[inline(always)]
    fn step(&mut self, eq: u128, h: H) -> H {
        let (p, m) = self.advance(eq, (h.p as u64, h.m as u64));
        H {
            p: p as u8,
            m: m as u8,
        }
    }

    // Keep carries in full registers across rows; pack to H only at the edge.
    // The wrapping sum propagates carries within the pair of u64 words.
    // Horizontal deltas cross the high bit; they are NOT reset at a word.
    #[inline(always)]
    fn advance(&mut self, eq: u128, (hp, hm): (u64, u64)) -> (u64, u64) {
        let x = eq | self.m;
        let e = eq | hm as u128;
        let add = (e & self.p).wrapping_add(self.p);
        let plus = self.m | !(add | e | self.p);
        let minus = self.p & (e | !add);
        let shifted = (plus << 1) | hp as u128;
        self.p = (minus << 1) | hm as u128 | !(x | shifted);
        self.m = x & shifted;
        ((plus >> 127) as u64, (minus >> 127) as u64)
    }
}

pub struct Profile {
    pub m: usize,
    pub words: usize,
    offsets: [usize; 256],
    eq: Vec<u128>,
}
impl Profile {
    pub fn new(t: &[u8]) -> Option<Self> {
        let words = t.len().div_ceil(W);
        let mut offsets = [0; 256];
        let mut count = 0;
        for &v in t {
            if offsets[v as usize] == 0 {
                count += 1;
                if count > 4 {
                    return None;
                }
                offsets[v as usize] = words * count;
            }
        }
        // Offset zero is the all-mismatch profile for any other query byte.
        // Padding has no matches. It cannot feed a smaller target coordinate;
        // the sink and traceback always use the real length.
        let mut eq = alloc(words * (count + 1))?;
        eq.resize(words * (count + 1), 0u128);
        for (j, &v) in t.iter().enumerate() {
            eq[offsets[v as usize] + j / W] |= 1u128 << (j % W);
        }
        Some(Self {
            m: t.len(),
            words,
            offsets,
            eq,
        })
    }
    #[inline(always)]
    pub fn column(&self, v: u8, first: usize, words: &mut [V], mut h: H) -> H {
        let start = self.offsets[v as usize] + first;
        let eq = &self.eq[start..start + words.len()];
        for (w, &e) in words.iter_mut().zip(eq) {
            h = w.step(e, h)
        }
        h
    }
    pub fn fill(&self, a: &[u8], first: usize, words: &mut [V], h: &mut [H; STEP]) {
        let (pairs, tail) = a.as_chunks::<2>();
        let (carries, rest) = h[..a.len()].as_chunks_mut::<2>();
        for (cols, hs) in pairs.iter().zip(carries) {
            let [x, y] = cols.map(|v| {
                let start = self.offsets[v as usize] + first;
                &self.eq[start..start + words.len()]
            });
            let [mut left, mut right] = hs.map(|q| (q.p as u64, q.m as u64));
            // Each row consumes the left cell before the right; each column
            // keeps its own carry from the preceding row. Unroll by two rows.
            let (vs, vt) = words.as_chunks_mut::<2>();
            let (xs, xt) = x.as_chunks::<2>();
            let (ys, yt) = y.as_chunks::<2>();
            for ((v, s), t) in vs.iter_mut().zip(xs).zip(ys) {
                for j in 0..2 {
                    left = v[j].advance(s[j], left);
                    right = v[j].advance(t[j], right);
                }
            }
            for ((w, &s), &t) in vt.iter_mut().zip(xt).zip(yt) {
                left = w.advance(s, left);
                right = w.advance(t, right);
            }
            *hs = [left, right].map(|(p, m)| H {
                p: p as u8,
                m: m as u8,
            });
        }
        for (&v, d) in tail.iter().zip(rest) {
            *d = self.column(v, first, words, *d);
        }
    }
}

#[derive(Default, Debug, PartialEq, Eq)]
pub struct Edge {
    pub first: usize,
    pub top: i32,
    pub v: Vec<V>,
}
impl Edge {
    pub fn last(&self) -> usize {
        self.first + self.v.len()
    }
    pub fn value(&self, j: usize) -> i32 {
        let pos = j - self.first * W;
        let mut g = self.top + self.v[..pos / W].iter().map(|w| w.sum()).sum::<i32>();
        if pos % W != 0 {
            g += self.v[pos / W].part(pos % W)
        }
        g
    }
    pub fn extended(&self, j: usize) -> i32 {
        let bottom = self.last() * W;
        self.value(j.min(bottom)) + j.saturating_sub(bottom) as i32
    }

    pub fn checkpoint(&self, remaining: &mut usize) -> Option<Self> {
        *remaining = remaining.checked_sub(self.v.len())?;
        let mut copy = Self::default();
        copy.from(self, self.first, self.last())?;
        Some(copy)
    }

    // Restrict the left column, then extend it by real paid vertical steps.
    pub fn from(&mut self, old: &Edge, lo: usize, hi: usize) -> Option<()> {
        if lo < old.first || lo > old.last() || hi < old.last() || lo > hi {
            return None;
        }
        self.top = old.value(lo * W);
        self.first = lo;
        self.v.clear();
        self.v.try_reserve_exact(hi - lo).ok()?;
        self.v.extend_from_slice(&old.v[lo - old.first..]);
        self.v.resize(hi - lo, DOWN);
        Some(())
    }
}
