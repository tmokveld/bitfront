//! Local affine wavefront with positive-similarity M, insertion and deletion
//! reaches. At fixed transformed cost s and diagonal z, the furthest reach
//! also has the highest similarity: clip*(i+j) = s + scale*similarity.

use super::{AffineError, Hit, Probe, Scoring, Weights};
use crate::wavefront::matching_words;

#[derive(Clone, Copy, Default)]
struct Reach<T> {
    score: i32,
    start: T,
}

impl<T: Copy> Reach<T> {
    #[inline]
    fn pay(self, cost: usize) -> Self { Self { score: self.score - cost as i32, ..self } }

    #[inline]
    fn best(self, other: Self) -> Self { if self.score >= other.score { self } else { other } }
}

#[derive(Clone, Copy, Default)]
struct Indels<T> {
    ins: Reach<T>,
    del: Reach<T>,
}

#[derive(Default)]
pub(super) struct Ring<T> {
    paired: Plane<Reach<T>>,
    gaps: [Plane<Indels<T>>; 2],
}

#[derive(Default)]
struct Plane<C>(Vec<C>);

impl<C: Copy + Default> Plane<C> {
    // Keep the initial probe compact. On continuation, move the live
    // rows from the back so widening never overwrites a source row.
    fn prepare(&mut self, period: usize, old: usize, stride: usize) -> Result<(), AffineError> {
        let len = stride.checked_mul(period).ok_or(AffineError::InputTooLong)?;
        let initialized = self.0.len().min(len);
        if initialized < len {
            self.0.try_reserve_exact(len - initialized)?;
            self.0.resize(len, C::default());
        }
        if old == 0 {
            self.0[..initialized].fill(C::default());
        } else {
            let pad = (stride - old) / 2;
            for row in (0..period).rev() {
                let base = row * stride;
                self.0.copy_within(row * old..(row + 1) * old, base + pad);
                self.0[base..base + pad].fill(C::default());
                self.0[base + pad + old..base + stride].fill(C::default());
            }
        }
        Ok(())
    }

    // The origin cone only expands. A predecessor outside the shrinking
    // return cone cannot re-enter it by a single edit. Read a guard on
    // each side for the shifted gap transitions.
    #[inline]
    fn row<'a>(&'a mut self, s: usize, period: usize, stride: usize, base: usize, width: usize)
        -> (&'a mut [C], impl Fn(usize) -> &'a [C])
    {
        let slot = s % period;
        let (before, tail) = self.0[..period * stride].split_at_mut(slot * stride);
        let (out, after) = tail.split_at_mut(stride);
        let (before, after) = (&*before, &*after);
        let prior = move |lag: usize| {
            let row = if lag <= slot { &before[(slot - lag) * stride..] }
                else { &after[(period - lag - 1) * stride..] };
            &row[base - 1..base + width + 1]
        };
        (&mut out[base..base + width], prior)
    }
}

impl<T: Copy + Default> Ring<T> {
    pub(super) fn probe<const N: usize>(
        &mut self, q: &[u8], t: &[u8], minimum: usize, costs: Scoring, w: Weights,
        origin: impl Fn(i32, i32) -> T,
    ) -> Result<Probe<T>, AffineError> {
        let lag = w.gaps[..N].iter().fold(w.mismatch, |lag, g| lag.max(g.open.saturating_add(g.extend)));
        // Keep storage independent of large or relatively prime penalties.
        // A SIMD restart uses only a witnessed score, never a guessed band.
        if lag > 32 { return Ok(Probe::Switch(minimum)); }
        let short = q.len().min(t.len());
        // At penalty s, frontier work grows like s²/clip, versus roughly
        // short * (s/clip + strip overhead) for banded SIMD. Sample well
        // before their estimated crossover to keep dense restarts cheap.
        let startup = (short * w.clip).isqrt();
        let sample = (startup / 2 + short / 128).max(10);
        let budget = (2 * startup + short / 12).max(16);
        let gap = q.len().abs_diff(t.len());
        if gap > budget / w.clip { return Ok(Probe::Switch(minimum)); }
        let total = (q.len() + t.len()) as i64 * w.clip as i64;
        let mut limit = total - (w.scale * minimum.max(1)) as i64;
        // With only a strip or two, probing and restarting costs more
        // than SIMD. Probe only if the witnessed bound guarantees a finish.
        if short <= 64 && limit > budget as i64 { return Ok(Probe::Switch(minimum)); }
        let mut checkpoint = sample;
        let mut previous = 0;
        // A path visiting z pays at least clip * (|z| + |delta-z|).
        // Intersect both cones with the probe budget, not just the score
        // bound. Exhausting the budget alone requires a full SIMD restart.
        let extent = |s: usize, limit: i64| {
            (s / w.clip).min((limit.min(budget as i64) as usize / w.clip + gap) / 2)
        };
        let mut radius = extent(sample, limit);
        let mut stride = 2 * radius + 3;
        let period = lag + 1;
        // A gap plane only reads its own extension lag. In particular
        // a large opening penalty never multiplies all four gap states.
        let prepare = |ring: &mut Self, old, stride| {
            ring.paired.prepare(period, old, stride)?;
            for (g, plane) in w.gaps[..N].iter().zip(&mut ring.gaps) {
                plane.prepare(g.extend + 1, old, stride)?;
            }
            Ok::<_, AffineError>(())
        };
        prepare(self, 0, stride)?;
        let delta = t.len() as i64 - q.len() as i64;
        let mut best = Hit::default();
        for s in 0..=budget {
            if s as i64 > limit { break; }
            if s == checkpoint + 1 {
                // Project the finish at the better of the overall and
                // recent rates. Doubling makes the last interval half of
                // the penalty so far. A prediction never sets a bound.
                let score = i64::from(best.score);
                let progress = if checkpoint == sample { score } else { score.max(2 * (score - previous)) };
                if limit > budget as i64
                    && checkpoint as i64 * (total - budget as i64) > budget as i64 * w.scale as i64 * progress
                {
                    // Clipping can hide a long match. Try one exact run
                    // before switching; preserve ties until we find a path.
                    let mid = short / 2;
                    let run = matching_words::<true>(&q[..mid], &t[..mid])
                        + matching_words::<false>(&q[mid..], &t[mid..]);
                    let floor = minimum.max(best.score as usize).max(costs.reward * run);
                    limit = total - w.scale as i64 * floor as i64;
                    if limit > budget as i64 { return Ok(Probe::Switch(floor)); }
                }
                previous = score;
                checkpoint *= 2;
                let next = extent(checkpoint, limit);
                if next > radius {
                    radius = next;
                    let wider = 2 * radius + 3;
                    prepare(self, stride, wider)?;
                    stride = wider;
                }
            }
            // Clipping is the cheapest possible way to change diagonal.
            let reach = (s / w.clip) as i64;
            let remaining = (limit.min(budget as i64) - s as i64) / w.clip as i64;
            let lo = (-reach).max(delta - remaining).max(-(q.len() as i64));
            let hi = reach.min(delta + remaining).min(t.len() as i64);
            if lo > hi { continue; }
            let base = (radius as i64 + 1 + lo) as usize;
            let width = (hi - lo + 1) as usize;
            let (out, prior) = self.paired.row(s, period, stride, base, width);
            let subs = prior(w.mismatch);
            // Only M merges the pieces. An extension always follows a
            // gap in the same plane, never the best extension of either.
            for p in 0..N {
                let g = w.gaps[p];
                let open = prior(g.open + g.extend);
                let (gaps, prev) = self.gaps[p].row(s, g.extend + 1, stride, base, width);
                let ext = prev(g.extend);
                let gap = costs.gaps[p];
                let first = gap.open + gap.extend;
                for k in 0..width {
                    let ins = open[k + 2].pay(first).best(ext[k + 2].ins.pay(gap.extend));
                    let del = open[k].pay(first).best(ext[k].del.pay(gap.extend));
                    gaps[k] = Indels { ins, del };
                    let seed = if p == 0 { subs[k + 1].pay(costs.mismatch) } else { out[k] };
                    out[k] = seed.best(ins).best(del);
                }
            }
            let start = s % w.clip == 0;
            for (k, dst) in out.iter_mut().enumerate() {
                let mut paired = *dst;
                let z = lo + k as i64;
                // Nonpositive prefixes lose to restarting at the same cell.
                if paired.score <= 0 && (!start || (reach ^ z) & 1 != 0) {
                    *dst = Reach::default();
                    continue;
                }
                let sum = if paired.score > 0 {
                    let bytes = s as i64 + w.scale as i64 * paired.score as i64;
                    if w.clip == 1 { bytes as usize } else { (bytes / w.clip as i64) as usize }
                } else { reach as usize };
                let j = ((sum as i64 + z) / 2) as usize;
                let i = sum - j;
                if paired.score <= 0 { paired = Reach { score: 0, start: origin(i as i32, j as i32) }; }
                // In the score-only loop the compiler already vectorizes
                // the seeds and keeps the iterator's short path compact.
                let matches = if size_of::<T>() == 0 {
                    matching_words::<false>(&q[i..], &t[j..])
                } else { crate::local::wavefront::extend(q, t, i, j) };
                paired.score += (costs.reward * matches) as i32;
                *dst = paired;
                if paired.score > best.score {
                    best = Hit { score: paired.score, start: paired.start,
                        query_end: (i + matches) as i32, target_end: (j + matches) as i32 };
                    limit = limit.min(total - w.scale as i64 * best.score as i64 - 1);
                }
            }
        }
        Ok(if limit <= budget as i64 {
            Probe::Done((best.score as usize >= minimum).then_some(best))
        } else {
            Probe::Switch(minimum.max(best.score as usize))
        })
    }
}
