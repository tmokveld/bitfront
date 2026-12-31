//! Certify a small band directly, without an alignment guide. A path
//! leaving it must reach an inner diagonal on the way back. Bound the
//! price of every such excursion. See docs/proofs/returns.md.

use super::{Band, Decline, History, Model, Workspace};

impl Band {
    // Include both endpoints between the two return diagonals. Keep
    // each on the same antidiagonals as the exits it protects.
    fn inner(self, n: usize, m: usize) -> [usize; 2] {
        let left = n.saturating_sub(m) + 8;
        let right = m.saturating_sub(n) + 8;
        [left + (left & 1), right | 1]
    }

    pub(super) fn inner_lanes(self, n: usize, m: usize) -> [usize; 2] {
        let [left, right] = self.inner(n, m);
        [(self.right - 1 + left) / 2, (self.right - right) / 2]
    }
}

// Project three bytes into six bits. A mask names the triples at
// Hamming distance at most one from a given triple.
const NEAR: [u64; 64] = {
    let mut table = [0; 64];
    let mut i = 0;
    while i < 64 {
        let mut j = 0;
        while j < 64 {
            let d = i ^ j;
            if ((d | (d >> 1)) & 0x15usize).count_ones() <= 1 { table[i] |= 1u64 << j; }
            j += 1;
        }
        i += 1;
    }
    table
};

fn bits(c: u8) -> usize { usize::from(c >> 1 & 3) }

// Last letter in the low bits. Pad on the left for a possible overflow
// on the seventh pair since the start. Padding can only add hits.
fn last_word(s: &[u8], end: usize) -> usize {
    s[end - 8..end].iter().fold(0, |v, &c| v << 2 | bits(c))
}

fn previous(word: usize, s: &[u8], end: usize) -> usize {
    word >> 2 | if end > 8 { bits(s[end - 9]) << 14 } else { 0 }
}

// Check the right side in these coordinates. For the left, exchange
// the inputs and read the transposed prices. The destination can be
// on either side of zero but always lies to the left of 'inner'.
fn returns<const FLIP: bool, const TRACE: bool>(
    model: Model, band: Band, history: &[History], q: &[u8], t: &[u8],
) -> bool {
    let (n, m) = (q.len(), t.len());
    let (outer, inner) = if FLIP {
        (band.left, band.inner(m, n)[0])
    } else {
        (band.right, band.inner(n, m)[1])
    };
    let last = m - inner;
    let exit = m - outer - 1;
    debug_assert!(outer > inner && exit < last && last <= n && last >= 8);
    let unit = if model.dual() { 1 } else { 2 };
    let price = |i, d| {
        if i == 0 { return model.gap(d) as i8; }
        if !TRACE {
            let k = 2 * i + d - 2;
            return history.as_flattened()[2 * k + usize::from(d == inner)];
        }
        if FLIP { band.residue(history, i + d, i) } else { band.residue(history, i, i + d) }
    };
    let mut outside = price(exit, outer);
    let mut inside = price(last, inner);
    let (mut a, mut b) = (0i32, 0i32);
    let mut most = i32::MIN;
    let mut need = i32::MIN;
    let mut free = 0;

    let mut all = [0u64; 256];
    let mut by_first = [0u64; 1024];
    let mut word = last_word(q, last);
    let mut other = last_word(t, m);
    for i in (0..=last).rev() {
        // Accumulate diagonal price changes in reverse. Recover each
        // unknown constant from the exact axis price after the scan.
        let v = price(i, inner);
        b += i32::from(v.wrapping_sub(inside));
        inside = v;
        most = most.max(unit * b + free);
        if i <= exit {
            let u = price(i, outer);
            a += i32::from(u.wrapping_sub(outside));
            outside = u;
            need = need.max(most - (unit * a + free));
        }
        if i == 0 { break; }

        // At a rebated row the last four pairs match, and at least
        // three of the preceding four do. A possible endpoint in t
        // must be strictly beyond i + inner, hence lookup before insert.
        let tail = word & 255;
        let triple = (word >> 8) & 63;
        let possible = all[tail] & (1 << triple)
            | by_first[(word >> 14) * 256 + tail] & NEAR[triple];
        free += i32::from(possible == 0);
        let tail = other & 255;
        let bit = 1 << ((other >> 8) & 63);
        by_first[(other >> 14) * 256 + tail] |= bit;
        all[tail] |= bit;
        word = previous(word, q, i);
        other = previous(other, t, i + inner);
    }
    // Correct for the unknown constants using the two axis prices.
    let relative = need - unit * (b - a);
    if model.dual() {
        relative < (model.gap(outer) - model.gap(inner)) as i32 - 6
    } else {
        relative < 3 * (outer - inner) as i32 - 3
    }
}

impl Workspace {
    fn covered<const TRACE: bool>(&self, model: Model, band: Band, q: &[u8], t: &[u8]) -> bool {
        returns::<false, TRACE>(model, band, &self.history, q, t)
            && returns::<true, TRACE>(model, band, &self.history, t, q)
    }

    pub(in crate::affine) fn short_band<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], estimate: usize,
    ) -> Result<Option<usize>, Decline> {
        let (n, m) = (q.len(), t.len());
        let size = n.max(m);
        let drift = n.abs_diff(m);
        if !(384..=1120).contains(&size) || drift > 32 || model.extend() != 1 { return Ok(None); }
        let dual = model.dual();
        if dual {
            if model.mismatch() != 4 || model.gap(1) != 8 || drift > 19 || size > 1040 { return Ok(None); }
        } else if model.mismatch() != 2 || model.gap(1) != 4 {
            return Ok(None);
        }

        // Reserve the extra scan for noisy pairs. With two pieces
        // the return bound has less slack on large displacements.
        let rate = if size >= 640 { 12 } else if dual { 16 } else { 19 };
        if estimate < (model.mismatch() * size * rate).div_ceil(100) { return Ok(None); }
        let (missing, total) = super::super::disjoint(q, t);
        let fraction = missing * 100 / total;
        if !(40..=84).contains(&fraction) { return Ok(None); }
        let plain = drift == 0 && q.iter().zip(t).filter(|(a, b)| a != b).count() * 4 <= size;
        let width = if plain {
            96
        } else if dual {
            if size <= 720 {
                if fraction > 66 { return Ok(None); }
            } else if fraction > 51 || drift > 15 {
                return Ok(None);
            }
            if size <= 540 { 128 } else { 160 }
        } else if size <= 736 {
            96
        } else if fraction < 70 {
            160
        } else {
            192
        };
        let extra = (width - drift) / 2 - 1;
        let band = Band::new(n.saturating_sub(m) + extra, m.saturating_sub(n) + extra);
        if !band.pays(n, m) { return Ok(None); }
        self.begin_global();
        let cost = if TRACE {
            self.slide::<true>(model, q, t, band)?
        } else {
            self.fill_band::<false, true>(model, q, t, band)?
        };
        if self.covered::<TRACE>(model, band, q, t) { return Ok(Some(cost as usize)); }
        self.band = Band::default();
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::affine::tests::{observe, oracle::{Costs, check_global, global_score}};
    use crate::affine::Mode::Global;

    #[test]
    fn terminal_triples_allow_one_change() {
        for (x, &mask) in NEAR.iter().enumerate() {
            for y in 0..64 {
                let differences = [0, 2, 4].into_iter().filter(|&i| (x >> i) & 3 != (y >> i) & 3).count();
                assert_eq!(mask & (1 << y) != 0, differences <= 1);
            }
        }
    }

    #[test]
    fn a_shifted_copy_just_outside_the_band_can_be_cheaper() {
        let costs = Costs { mismatch: 2, gaps: &[(3, 1)] };
        let model = Model::new(&costs.aligner()).unwrap();
        let band = Band::new(63, 63);
        assert_eq!(band.right, 63);
        let mut ws = Workspace::default();
        // On the last two pairs the left test alone would accept.
        // The last needs a one-letter difference in the preceding triple.
        for (every, stride, extra, paid, exact) in [
            (3, 0, 0, 212, 134), (5, 15, 0, 172, 168), (5, 7, 1, 206, 205),
        ] {
            let mut q = [0; 384];
            for (i, byte) in q[..64].iter_mut().enumerate() { *byte = i as u8; }
            for i in 64..384 { q[i] = q[i - 64] ^ if i % every == 0 { 2 } else { 0 }; }
            let mut t = q[..64].to_vec();
            t.extend_from_slice(&q[..320 + extra]);
            if stride != 0 {
                for c in t[64..].iter_mut().step_by(stride) { *c ^= 4; }
            }
            assert_eq!(global_score(&q, &t, costs), exact);
            assert_eq!(ws.slide::<true>(model, &q, &t, band), Ok(paid));
            assert!(!ws.covered::<true>(model, band, &q, &t));
            assert_eq!(ws.fill_band::<false, true>(model, &q, &t, band), Ok(paid));
            assert!(!ws.covered::<false>(model, band, &q, &t));
        }
    }

    #[test]
    fn speculative_bands_must_allow_the_return() {
        exercise(Costs { mismatch: 2, gaps: &[(3, 1)] });
        exercise(Costs { mismatch: 4, gaps: &[(6, 2), (24, 1)] });
    }

    fn exercise(costs: Costs) {
        let mut aligner = costs.aligner();
        let model = Model::new(&aligner).unwrap();
        let (mut all, mut edges) = (Workspace::default(), Workspace::default());
        let mut seed = 74328913u32;
        let mut next = |n: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 17;
            seed ^= seed << 5;
            seed as usize % n
        };
        let (mut accepted, mut overpaid) = (0, 0);
        for test in 0..if cfg!(debug_assertions) { 24 } else { 240 } {
            let n = 384 + next(384);
            let m = n + next(65) - 32;
            let mut q: Vec<_> = (0..n).map(|_| next(256) as u8).collect();
            let mut t = q.clone();
            match test % 4 {
                0 => { for i in (0..n).step_by(7) { t[i] ^= 2; } }
                1 => t.rotate_left(131),
                2 => {
                    t[88..176].reverse();
                    for c in q.iter_mut().chain(&mut t) { *c &= !6; }
                }
                _ => { for c in &mut t { if next(7) == 0 { *c ^= 5; } } }
            }
            t.resize(m, 17);
            let k = global_score(&q, &t, costs);
            let width = [96, 128, 160, 192][(test / 4 + test) % 4];
            let extra = (width - n.abs_diff(m)) / 2 - 1;
            let band = Band::new(n.saturating_sub(m) + extra, m.saturating_sub(n) + extra);
            let paid = all.slide::<true>(model, &q, &t, band).unwrap() as usize;
            assert_eq!(edges.fill_band::<false, true>(model, &q, &t, band), Ok(paid as i64));
            let right = returns::<false, true>(model, band, &all.history, &q, &t);
            let left = returns::<true, true>(model, band, &all.history, &t, &q);
            assert_eq!(right, returns::<false, false>(model, band, &edges.history, &q, &t));
            assert_eq!(left, returns::<true, false>(model, band, &edges.history, &t, &q));
            if paid > k { overpaid += 1; }
            if right && left {
                assert_eq!(paid, k);
                accepted += 1;
            }
            if test < 4 {
                let (_, work) = observe(|| {
                    assert_eq!(aligner.score(&q, &t, Global), Ok(k));
                    assert_eq!(aligner.locate(&q, &t, Global).unwrap().score, k);
                });
                assert_eq!(work, 0);
                check_global(&mut aligner, &q, &t, costs);
            }
        }
        assert!(accepted != 0 && overpaid != 0);
    }
}
