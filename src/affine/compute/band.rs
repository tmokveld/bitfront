//! High penalties can produce many distinct sparse scores. A rolling
//! band prices complete paths in one pass when both dense engines decline.
//! Preserve the endpoint order on both forward and reversed searches.

use super::{Band, Goal, Hit, Path, Rows, Scoring, Search, dense::Offset, span};
use crate::affine::grid;
use std::cmp::Reverse;
use std::ops::ControlFlow::{self, Break, Continue};

const FAR: i64 = i64::MAX / 2;

impl Search<'_> {
    // When no gap is affordable a feasible start and end must share
    // their diagonal. Visit them in the same order as a wavefront.
    fn ungapped<const BACK: bool>(&self, mismatch: usize, limit: usize) -> Option<Hit> {
        let band = self.starts.intersect(self.ends);
        let mut best: Option<Hit> = None;
        for k in band.lo..=band.hi {
            let j = self.last(k);
            let i = j - k;
            let q = span::<BACK>(self.query, (-k).max(0) as usize..i as usize);
            let t = span::<BACK>(self.target, k.max(0) as usize..j as usize);
            // Mismatch costs never decrease. Reject a diagonal
            // as soon as a complete chunk has spent too much.
            let mut price = 0;
            for (a, b) in q.chunks(64).zip(t.chunks(64)) {
                price += mismatch * a.iter().zip(b).filter(|(a, b)| a != b).count();
                if price > limit { break; }
            }
            if price <= limit && best.as_ref().is_none_or(|h| h.score > price) {
                best = Some(Hit::wavefront(price, i as usize, j as usize));
                if price == 0 { break; }
            }
        }
        best
    }

    fn clipped<const N: usize, const BACK: bool>(
        &self, scoring: Scoring<N>, limit: usize, row: &mut [[i64; 3]],
    ) -> Option<Hit> {
        self.fill::<N, BACK>(scoring, limit, row, |_| {})
    }

    // Each visited diagonal checks M and both directions of each gap.
    // Compare that work to one complete rectangle of prefix prices.
    // Fixed endpoints and no enclosing split are required for the
    // equivalence of diagonal lookups during Singletrack recovery.
    pub(super) fn table_budget<const N: usize, T: Offset>(&self, scoring: &Scoring<N>) -> usize {
        let (n, m) = (self.query.len(), self.target.len());
        let area = (n + 1).saturating_mul(m + 1);
        if self.goal == Goal::Recover || self.starts.lo != 0 || self.starts.hi != 0
            || self.ends.lo != self.delta() || self.ends.hi != self.delta()
            || n.min(m) < 32 || area > 1 << 20 || n.max(m) > 2 * n.min(m)
            || scoring.limit >= T::MAX.into() as usize || scoring.mismatch > 65535
            || scoring.gaps.iter().any(|g| g.cost(1).is_none_or(|p| p > 65535))
        {
            return 0;
        }
        area / (4 * N)
    }

    #[inline(never)]
    pub(super) fn table<const N: usize, T: Offset>(
        &self, grid: &mut grid::Workspace, rows: &mut Rows<T>, scoring: Scoring<N>,
    ) -> ControlFlow<Option<Hit>> {
        let (n, m) = (self.query.len(), self.target.len());
        let Ok(row) = grid.offers(m + 1) else { return Continue(()) };
        let Ok(cells) = rows.table((n + 1) * (m + 1), T::store(0)) else { return Continue(()) };
        // Open the entire rectangle. Under the size and price guards,
        // even one separate edit per byte fits comfortably below FAR.
        let mut positions = cells.iter_mut();
        let cap = i64::from(T::MAX.into());
        let limit = (n + m) * 65535;
        let hit = self.fill::<N, false>(scoring, limit, row, |price| {
            *positions.next().unwrap() = T::store(price.min(cap) as i32);
        }).unwrap();
        debug_assert!(positions.next().is_none());
        Break((hit.score <= scoring.limit).then_some(Hit {
            score: hit.score, path: Path::Wavefront {
                query_end: n, target_end: m, reduced: false, prices: true,
            },
        }))
    }

    fn fill<const N: usize, const BACK: bool>(
        &self, scoring: Scoring<N>, limit: usize, row: &mut [[i64; 3]], mut record: impl FnMut(i64),
    ) -> Option<Hit> {
        let (q, t) = (self.query, self.target);
        let (n, m) = (q.len(), t.len());
        let (qp, tp) = ((-self.starts.lo) as usize, self.starts.hi as usize);
        let (qs, ts) = ((self.ends.hi - self.delta()) as usize, (self.delta() - self.ends.lo) as usize);
        let [a, b] = [scoring.gaps[0], scoring.gaps[N - 1]];
        let (o, e) = (a.open as i64, a.extend as i64);
        let (u, f) = (b.open as i64, b.extend as i64);
        let gap = |l: usize| if l == 0 { 0 } else { (o + e * l as i64).min(u + f * l as i64) };

        // A path via diagonal k must pay for the drift both from the
        // start interval and to the end interval. In units of the smaller
        // extension, 2k lies between the sums of the lower/upper ends
        // minus/plus the budget. Widen to include both grid corners.
        let h = (limit / scoring.min_extend).min(n + m);
        let lo = ((h + qp + n + ts).saturating_sub(m) / 2).max(n.saturating_sub(m));
        let hi = ((h + tp + m + qs).saturating_sub(n) / 2).max(m.saturating_sub(n));
        for (j, cell) in row[..=hi.min(m)].iter_mut().enumerate() {
            let price = gap(j.saturating_sub(tp));
            record(price);
            *cell = [price, price + o, price + u];
        }
        let mut best = (if qs == n && hi >= m { row[m][0] } else { FAR }, m, Reverse(0));

        for i in 1..=n {
            let x = q[if BACK { n - i } else { i - 1 }];
            let start = i.saturating_sub(lo).max(1);
            let stop = (i + hi).min(m);
            let mut diagonal = row[start - 1][0];
            let mut left = if i <= lo { gap(i.saturating_sub(qp)) } else { FAR };
            row[0][0] = left;
            record(left);
            let (mut first, mut second) = (left + o, left + u);
            // The right boundary can advance one column per row. Never
            // seed that column with stale offers from a previous search.
            if i + hi <= m { row[stop] = [FAR; 3]; }
            for (j, cell) in (start..=stop).zip(&mut row[start..=stop]) {
                let y = t[if BACK { m - j } else { j - 1 }];
                let pair = diagonal + if x == y { 0 } else { scoring.mismatch as i64 };
                diagonal = cell[0];
                let down = cell[1] + e;
                let other = cell[2] + f;
                first += e;
                second += f;
                left = pair.min(down).min(first);
                if N == 2 { left = left.min(other).min(second); }
                record(left);
                first = first.min(left + o);
                second = second.min(left + u);
                *cell = [left, down.min(left + o), other.min(left + u)];
            }
            if stop == m && i >= n - qs {
                best = best.min((left, m, Reverse(i)));
            }
        }
        for (j, cell) in row.iter().enumerate().skip((m - ts).max(n.saturating_sub(lo))) {
            best = best.min((cell[0], j, Reverse(n)));
        }
        let (score, j, Reverse(i)) = best;
        (score <= limit as i64).then(|| Hit::wavefront(score as usize, i, j))
    }
}

// A shift can make a cheap search look expensive on the diagonal.
// Pay for a linear screen only after comparable sparse work. If the
// screen suggests a rolling band, give the sparse solver a further
// allowance proportional to the projected work of that band.
pub(super) struct Trial {
    remaining: usize,
    budget: Option<usize>,
}

// A dense short-word table can conceal unrelated low-alphabet inputs.
// A surviving 24-byte block instead suggests a low-cost displacement.
fn long_match(short: &[u8], long: &[u8]) -> bool {
    debug_assert!(short.len() >= 96);
    short.chunks_exact(short.len() / 4).any(|part| {
        let at = (part.len() - 24) / 2;
        memchr::memmem::find(long, &part[at..at + 24]).is_some()
    })
}

impl Trial {
    pub(super) fn new(search: &Search<'_>) -> Self {
        Self { remaining: search.query.len().min(search.target.len()), budget: None }
    }

    // A cheaper mismatch can bring all lags into the dense ring but
    // remove the sparse solver's opportunity to switch to a priced band.
    // At price s a dense cone can visit about s² / extend cells. When
    // that covers the rectangle and few disjoint words survive, price
    // it directly. Word counts predict work only.
    pub(super) fn repriced<const N: usize, const BACK: bool>(
        grid: &mut grid::Workspace, search: &Search<'_>, scoring: Scoring<N>,
    ) -> ControlFlow<Option<Hit>> {
        let (q, t) = (search.query, search.target);
        let (a, b) = if q.len() <= t.len() { (q, t) } else { (t, q) };
        let area = a.len().saturating_mul(b.len());
        // After dense::guard, each step is at most 64. The area cap
        // bounds both dimensions as well as the rolling grid work.
        if a.len() < 32 || b.len() > 2 * a.len() || area > 8 << 20
            || scoring.limit.saturating_mul(scoring.limit) < area * scoring.min_extend
            || search.starts.hi - search.starts.lo > a.len() as i32 / 2
        {
            return Continue(());
        }
        let (missing, total) = grid::disjoint(a, b);
        // Use at least four independent eight-byte words. When even the
        // cheapest extension consumes multiple score layers per diagonal,
        // test longer samples before committing to a broad dense cone.
        if 4 * missing < 3 * total
            && (scoring.min_extend == 1 || a.len() < 96 || long_match(a, b))
        {
            return Continue(());
        }
        let mut trial = Self { remaining: 0, budget: Some(scoring.limit) };
        trial.free_band::<N, BACK>(grid, search, scoring, scoring.limit)
    }

    // Count actual visits once, independently of retired rows. Include
    // a fixed charge per row for merging sparse score streams.
    pub(super) fn due(&mut self, band: Band) -> bool {
        if self.remaining == 0 { return false; }
        self.remaining = self.remaining.saturating_sub(band.hi.abs_diff(band.lo) as usize + 8);
        self.remaining == 0
    }

    fn screen<const N: usize, const BACK: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, cutoff: usize,
    ) -> Option<usize> {
        let (q, t) = (search.query, search.target);
        let (n, m) = (q.len(), t.len());
        let common = n.min(m);
        if common < 96 || n.max(m) > 2 * common || n.saturating_mul(m) > 8 << 20
            || search.starts.hi - search.starts.lo > common as i32 / 2
        {
            return None;
        }
        let mut step = scoring.mismatch;
        for g in scoring.gaps { step = step.max(g.open.saturating_add(g.extend)); }
        // Bound script prices and additions to FAR, including opening
        // an offer just beyond the last byte on either axis.
        if step <= 128 || step > (FAR as usize / 2) / (n + m + 2) { return None; }
        let gap = |l| scoring.gaps.iter().map(|g| g.open + g.extend * l).min().unwrap();
        let (a, b) = (span::<BACK>(q, 0..common), span::<BACK>(t, 0..common));
        let errors = a.iter().zip(b).filter(|(x, y)| x != y).count();
        let tail = 0i32.clamp(search.ends.lo, search.ends.hi).unsigned_abs() as usize;
        // Pair the common diagonal and pay only the unavoidable suffix.
        // The complete script can tighten the price, never fix an end.
        let bound = errors * scoring.mismatch + if tail == 0 { 0 } else { gap(tail) };
        let limit = cutoff.min(bound);
        let allowance = if limit < gap(1) {
            let band = search.starts.intersect(search.ends);
            n * (band.hi - band.lo + 1).max(0) as usize / 32
        } else {
            if limit / gap(1) < 8 || errors < 16 { return None; }
            // When the diagonal is noisy but most disjoint words still
            // occur, shifts can leave the sparse search much cheaper.
            let mut divisor = 3;
            if errors > common / 8 {
                let (short, long) = if n < m { (q, t) } else { (t, q) };
                let (missing, total) = grid::disjoint(short, long);
                if 4 * missing <= total {
                    if long_match(short, long) { return None; }
                    // No sampled long block survived. Short-word
                    // saturation can warrant an earlier restart.
                    divisor = 5;
                }
            }
            let left = (search.starts.hi - search.starts.lo) as usize;
            let right = (search.ends.hi - search.ends.lo) as usize;
            let drift = (limit / scoring.min_extend).min(n + m);
            // A clipped scalar cell is cheaper than a sparse visit,
            // but switching too early penalizes nearly completed shifts.
            n * (drift + (left + right) / 2 + 1).min(m) / divisor
        };
        self.remaining = allowance.saturating_sub(common);
        self.budget = Some(limit);
        (self.remaining == 0).then_some(limit)
    }

    #[inline(never)]
    pub(super) fn free_band<const N: usize, const BACK: bool>(
        &mut self, grid: &mut grid::Workspace, search: &Search<'_>, scoring: Scoring<N>, cutoff: usize,
    ) -> ControlFlow<Option<Hit>> {
        let Some(limit) = self.budget.or_else(|| self.screen::<N, BACK>(search, scoring, cutoff))
            else { return Continue(()) };
        if scoring.gaps.iter().all(|g| g.open + g.extend > limit) {
            return Break(search.ungapped::<BACK>(scoring.mismatch, limit));
        }
        let Ok(row) = grid.offers(search.target.len() + 1) else { return Continue(()) };
        Break(search.clipped::<N, BACK>(scoring, limit, row))
    }
}

#[cfg(test)]
mod tests;
