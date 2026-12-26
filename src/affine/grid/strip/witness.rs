//! Sparse necessary witnesses for a capped gain on a diagonal.
//! Preserve all occurrences, including copies far from the guide.

use super::{Decline, grow, letter};

// A diagonal earns one on a match and loses three on a mismatch.
// A gap other than the first can pay seven. The positive overflow of
// the balance clamped to [0, 7] is the only additional allowance.
//
// Look backwards from such an overflow. The last four pairs are
// matches, with at most one mismatch in the preceding four. When
// there is one, those eight pairs earn only four. The four preceding
// pairs must then exist and also have at most one mismatch. At least
// one half of each group of four therefore matches. Five spaced seeds
// cover all possible overflows. Extra hits can only weaken the test.
#[derive(Clone, Copy)]
struct Projection {
    tail: u32,
    middle: u32,
    shift: u32,
    head: u32,
    skip: u32,
}

impl Projection {
    // Selections are constant for an entire index, including both
    // passes over the target and the subsequent query lookups.
    //
    // A suffix of k with a mismatch cannot have positive gain.
    // The previous k must have at most one difference. At k=5 and
    // k=6 cover this by two disjoint subsets of that previous block.
    // With x=2, g(1)=4 the initial allowance is smaller. At k=4
    // seven exact letters suffice, even at the start of a diagonal.
    fn new(rate: Rate, pattern: usize) -> Self {
        let (tail, middle, shift, head, skip) = match (rate.k, pattern) {
            (4, 0) if rate.short_cap => (0x3fff, 0, 0, 0, 0),
            (_, 0) => (0xffff, 0, 0, 0, 0),
            (4, 1) | (6, 1) => (0xfff, 0, 0, 0xf000, 4),
            (4, 2) => (0xfff, 0, 0, 0xf000, 8),
            (4, 3) => (0xff, 0xf00, 4, 0xf000, 4),
            (4, 4) => (0xff, 0xf00, 4, 0xf000, 8),
            (5, 1) => (0x3ff, 0, 0, 0x3c00, 6),
            _ => unreachable!(),
        };
        Self { tail, middle, shift, head, skip }
    }

    #[inline]
    fn key(self, x: u32) -> usize {
        ((x & self.tail) | (x >> self.shift & self.middle) | (x >> self.skip & self.head)) as usize
    }
}

#[derive(Clone, Copy)]
pub(super) struct Rate {
    pub k: usize,
    // Determined by (x, gap(1)) = (2, 4), even with two pieces.
    pub short_cap: bool,
}

impl Rate {
    pub fn patterns(self) -> usize {
        match self.k {
            8 => 1,
            5 | 6 => 2,
            4 => 5,
            _ => unreachable!(),
        }
    }

    // The first position whose key can hold every matching letter.
    fn first(self) -> usize {
        if self.short_cap && self.k == 4 { 6 } else { 7 }
    }

    pub fn windows<const SMALL: bool>(self, len: usize) -> Result<Vec<Window<SMALL>>, Decline> {
        let mut windows = Vec::new();
        windows.try_reserve_exact(self.patterns())?;
        for pattern in 0..self.patterns() {
            let mask = Projection::new(self, pattern);
            let mut head = Vec::new();
            let mut slots = mask.key(u32::MAX) + 1;
            if SMALL {
                assert!(u16::try_from(len).is_ok());
                slots = slots.min((2 * len).next_power_of_two());
            }
            grow(&mut head, slots)?;
            let mut link = Vec::new();
            link.try_reserve_exact(len)?;
            link.resize(self.first().min(len), 0);
            windows.push(Window { mask, head, link });
        }
        Ok(windows)
    }

    pub fn indexes(self, t: &[u8]) -> Result<Vec<Index>, Decline> {
        let t = packed(t)?;
        let mut indexes = Vec::new();
        indexes.try_reserve_exact(self.patterns())?;
        for pattern in 0..self.patterns() {
            indexes.push(Index::prepare(&t, self, pattern)?);
        }
        Ok(indexes)
    }
}

// The first scan of the two-contact test advances both endpoints.
// Enter positions up to the right bound once. Enumerate each chain
// backwards to the left bound. Padding at the start of the input
// can help generate a hit, but position zero can never be one.
pub(super) struct Window<const SMALL: bool> {
    mask: Projection,
    head: Vec<u32>,
    link: Vec<u32>,
}

impl<const SMALL: bool> Window<SMALL> {
    // Add the words that end at each position from `start`.
    pub fn advance(&mut self, words: &[u32], start: usize) {
        debug_assert!(start + words.len() <= self.link.capacity());
        let Self { mask, head, link } = self;
        // The first few positions are filled in already.
        let known = link.len().saturating_sub(start).min(words.len());
        let slots = head.len() - 1;
        // A short target can leave most of a 65,536-entry array
        // unused. Index by the low bits and put the complete key
        // above the preceding position. Both fit in 16 bits.
        link.extend(words[known..].iter().zip((start + known) as u32..).map(|(&x, j)| {
            let key = mask.key(x);
            if SMALL {
                (key as u32) << 16 | std::mem::replace(&mut head[key & slots], j)
            } else {
                std::mem::replace(&mut head[key], j)
            }
        }));
    }

    #[inline]
    pub fn hits(&self, x: u32, start: usize) -> impl Iterator<Item = u32> + '_ {
        let key = self.mask.key(x);
        let slot = if SMALL { key & (self.head.len() - 1) } else { key };
        let mut j = self.head[slot];
        let first = start.max(1) as u32;
        std::iter::from_fn(move || {
            while j >= first {
                let current = j;
                let link = self.link[j as usize];
                if SMALL {
                    j = link & 0xffff;
                    if link >> 16 != key as u32 { continue; }
                } else {
                    j = link;
                }
                return Some(current);
            }
            None
        })
    }
}

pub(super) struct Index {
    starts: Vec<u32>,
    positions: Vec<u32>,
    mask: Projection,
}

impl Index {
    fn prepare(t: &[u32], rate: Rate, pattern: usize) -> Result<Self, Decline> {
        let mask = Projection::new(rate, pattern);
        let mut this = Self { starts: Vec::new(), positions: Vec::new(), mask };
        let first = rate.first();
        grow(&mut this.starts, mask.key(u32::MAX) + 2)?;
        grow(&mut this.positions, t.len())?;
        for &x in &t[first..] {
            this.starts[mask.key(x)] += 1;
        }
        let mut total = 0;
        for x in &mut this.starts {
            total += *x;
            *x = total;
        }
        for (j, &x) in t.iter().enumerate().skip(first) {
            let key = mask.key(x);
            this.starts[key] -= 1;
            this.positions[this.starts[key] as usize] = j as u32;
        }
        Ok(this)
    }

    #[inline]
    pub fn hits(&self, x: u32) -> &[u32] {
        let key = self.mask.key(x);
        &self.positions[self.starts[key] as usize..self.starts[key + 1] as usize]
    }
}

// The word that ends at each letter of a sequence, a block at a time.
pub(super) struct Rolling<'a> { rest: &'a [u8], word: u32, block: [u32; 128] }

impl<'a> Rolling<'a> {
    pub fn new(q: &'a [u8]) -> Self { Self { rest: q, word: 0, block: [0; 128] } }

    pub fn next(&mut self, len: usize) -> &[u32] {
        let (now, rest) = self.rest.split_at(len);
        self.rest = rest;
        for (word, &x) in self.block.iter_mut().zip(now) {
            self.word = self.word << 2 | letter(x);
            *word = self.word;
        }
        &self.block[..len]
    }
}

pub(super) fn packed(q: &[u8]) -> Result<Vec<u32>, Decline> {
    let mut codes = Vec::new();
    codes.try_reserve_exact(q.len())?;
    let mut key = 0;
    for &x in q {
        key = key << 2 | letter(x);
        codes.push(key);
    }
    Ok(codes)
}
