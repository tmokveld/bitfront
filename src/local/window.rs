//! Necessary local placements from disjoint literal seeds.

use super::Scoring;
use crate::seed::{Regions, Scan};
use std::ops::Range;

pub(super) struct Window {
    pub(super) query: Range<usize>,
    pub(super) target: Range<usize>,
    pub(super) minimum: usize,
}

impl Scoring {
    pub(super) fn gap(self, len: usize) -> u128 {
        let [a, b] = self.gaps.map(|g| g.open as u128 + g.extend as u128 * len as u128);
        a.min(b)
    }

    #[inline(never)]
    pub(super) fn window(self, q: &[u8], t: &[u8], minimum: usize) -> Option<Window> {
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
                    lo = lo.min(a.max(0) as usize);
                    hi = hi.max((b as usize + m).min(long.len()));
                }
            }
        }
        if hi == 0 {
            // With a sufficiently high caller minimum an empty crop
            // represents a conclusive miss.
            if minimum < floor { return None; }
            lo = 0;
        }
        // A nonempty crop includes at least m long bytes. Bounding its
        // width by 2m also guarantees that the crop cannot probe again.
        if hi - lo > 2 * m { return None; }
        let (query, target) = if q.len() < t.len() { (0..m, lo..hi) } else { (lo..hi, 0..m) };
        Some(Window { query, target, minimum: minimum.max(floor) })
    }
}

#[test]
fn clips_at_the_outermost_seed_diagonals() {
    let q: Vec<_> = (0..60).collect();
    let mut t = [255; 300];
    t[..59].copy_from_slice(&q[1..]);
    let w = Scoring::FIXED.window(&q, &t, 0).unwrap();
    assert_eq!((w.query, w.target, w.minimum), (0..60, 0..63, 111));
    t.fill(255);
    t[241..].copy_from_slice(&q[..59]);
    let w = Scoring::FIXED.window(&t, &q, 113).unwrap();
    assert_eq!((w.query, w.target, w.minimum), (237..300, 0..60, 113));
    t.fill(255);
    assert!(Scoring::FIXED.window(&q, &t, 110).is_none());
    assert!(Scoring::FIXED.window(&q, &t, 111).unwrap().target.is_empty());
}
