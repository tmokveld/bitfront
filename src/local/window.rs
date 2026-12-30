//! Necessary local placements from disjoint literal seeds.

use super::Scoring;
use crate::seed::{MAX_REGIONS, Regions, Scan};
use std::ops::Range;

// A span of the longer input holding every placement of some regions.
#[derive(Clone, Copy, Default)]
struct Crop {
    lo: u32,
    hi: u32,
    missing: u32,
}

// Every placement scoring at least `minimum` lies in one of the crops.
// The best supported ones come first. From an empty crop on, search the
// complete inputs instead.
pub(super) struct Windows {
    crops: [Crop; MAX_REGIONS],
    len: usize,
    pub(super) minimum: usize,
    // About as many missing seeds as leave a score of `minimum`. This is
    // a guess. It may choose the next search, never exclude an alignment.
    pub(super) allowance: usize,
}

impl Windows {
    pub(super) fn spans(&self) -> impl ExactSizeIterator<Item = (Range<usize>, usize)> {
        self.crops[..self.len].iter().map(|c| (c.lo as usize..c.hi as usize, c.missing as usize))
    }
}

// One crop covering every such placement, empty on a conclusive miss.
pub(super) struct Window {
    pub(super) query: Range<usize>,
    pub(super) target: Range<usize>,
    pub(super) minimum: usize,
}

impl Scoring {
    #[inline(never)]
    pub(super) fn single_window(self, q: &[u8], t: &[u8], minimum: usize) -> Option<Window> {
        let w = self.window(q, t, minimum)?;
        if w.len > 1 { return None; }
        let span = w.crops[0].lo as usize..w.crops[0].hi as usize;
        let (query, target) = if q.len() < t.len() { (0..q.len(), span) } else { (span, 0..t.len()) };
        Some(Window { query, target, minimum: w.minimum })
    }

    // Each missing seed loses a reward or needs an insertion of its own.
    pub(super) fn ceiling(self, short: usize, missing: usize) -> u128 {
        self.reward as u128 * short as u128 - self.gap(1).min(self.reward as u128) * missing as u128
    }

    #[inline(never)]
    pub(super) fn window(self, q: &[u8], t: &[u8], minimum: usize) -> Option<Windows> {
        let (short, long) = if q.len() < t.len() { (q, t) } else { (t, q) };
        let m = short.len();
        const LEN: usize = 12;
        if !(2 * LEN..=4096).contains(&m) || long.len() < 4 * m { return None; }
        // Relative to a perfect match of the shorter side, each missing
        // match (including a clipped short byte) costs its reward. The
        // remaining long-only bytes cost at least one combined gap. For
        // a total of count such bytes, each pays at least the smaller
        // of the reward and the average gap price gap(count)/count.
        // Longer disruptions cannot cost less.
        let count = (m / LEN).min(64);
        let ceiling = self.reward as u128 * m as u128;
        let loss = self.gap(count).min(self.reward as u128 * count as u128);
        let floor = usize::try_from(ceiling - loss + 1).ok()?;
        let drift = count as i32 - 1;
        // A speculative search should afford at least a single interior
        // mismatch. A qualifying user minimum needs no restart on a miss.
        if minimum < floor && loss <= self.reward as u128 + self.mismatch as u128 { return None; }
        // Suppose that each missing seed stands for one mismatch and that
        // the bytes without a seed change as often.
        let spare = ceiling - minimum.max(floor) as u128;
        let change = (self.reward as u128 + self.mismatch as u128) * m as u128;
        let mut windows = Windows {
            crops: [Crop::default(); MAX_REGIONS], len: 0, minimum: minimum.max(floor),
            allowance: (spare * (LEN * count) as u128 / change) as usize,
        };
        let mut regions = Regions::default();
        // Any qualifying path leaves one seed intact. Extend it to the
        // entire short input by treating clipped short bytes as deletions.
        // Its two long endpoints differ by at most drift from the intact
        // seed's diagonal (adding m for the end).
        let mut lo = long.len();
        let mut hi = 0;
        match regions.collect::<LEN>(short, long, count, drift, m as i32, 4 * count) {
            Scan::Incomplete => return None,
            Scan::Exact(end) => { lo = end - m; hi = end; }
            Scan::Complete(items) => {
                let delta = long.len() as i32 - m as i32;
                for item in items {
                    let Some((a, b)) = item.clip(drift, delta) else { continue };
                    let (a, b) = (a.max(0) as usize, (b as usize + m).min(long.len()));
                    windows.crops[windows.len] = Crop { lo: a as u32, hi: b as u32, missing: item.missing(count) as u32 };
                    windows.len += 1;
                    lo = lo.min(a);
                    hi = hi.max(b);
                }
            }
        }
        if hi == 0 {
            // Without any crop a sufficiently high caller minimum is a
            // conclusive miss.
            return (minimum >= floor).then_some(windows);
        }
        // A crop includes at least m long bytes. Bounding its width by 2m
        // also guarantees that it cannot probe again. Search neighboring
        // placements together.
        if hi - lo <= 2 * m {
            windows.crops[0] = Crop { lo: lo as u32, hi: hi as u32, missing: 0 };
            windows.len = 1;
            return Some(windows);
        }
        // Besides its width a crop costs some setup. Together they may cost
        // as much as the longer input. Try none if the likely ones do not fit.
        let mut room = long.len();
        for c in &mut windows.crops[..windows.len] {
            let width = (c.hi - c.lo) as usize;
            if width > 2 * m || width + 128 > room {
                if windows.len == 1 || c.missing as usize <= windows.allowance { return None; }
                c.hi = c.lo;
                break;
            }
            room -= width + 128;
        }
        Some(windows)
    }
}

#[test]
fn clips_at_the_outermost_seed_diagonals() {
    let q: Vec<_> = (0..60).collect();
    let mut t = [255; 300];
    t[..59].copy_from_slice(&q[1..]);
    let w = Scoring::FIXED.window(&q, &t, 0).unwrap();
    assert_eq!((w.spans().collect::<Vec<_>>(), w.minimum), (vec![(0..63, 0)], 111));
    t.fill(255);
    t[241..].copy_from_slice(&q[..59]);
    let w = Scoring::FIXED.window(&t, &q, 113).unwrap();
    assert_eq!((w.spans().collect::<Vec<_>>(), w.minimum), (vec![(237..300, 0)], 113));
    t.fill(255);
    assert!(Scoring::FIXED.window(&q, &t, 110).is_none());
    assert!(Scoring::FIXED.window(&q, &t, 111).unwrap().spans().len() == 0);
}
