//! Recover a pilot that overpaid in a few places. Sample prefix prices
//! in the *completed* strip. Their differences only schedule retries.
//! Check the whole proposed script against the exact final price.

use super::super::Sample;
use super::{Decline, Guide, HEIGHT, Model, Op, Region, Script, Walls, Workspace};

#[derive(Clone, Copy)]
struct Point {
    i: usize,
    j: usize,
    step: usize,
    paid: usize,
    difference: i64,
}

impl Guide {
    // The thin band, the small pilot tables and corrections all use this
    // operation. A pilot can make a guide of its own, for a smaller piece.
    pub(super) fn append(
        &mut self, pilot: &mut Workspace, model: Model, q: &[u8], t: &[u8],
        price: usize, reverse: &mut Vec<Op>,
    ) -> Result<(), Decline> {
        reverse.clear();
        reverse.try_reserve(q.len() + t.len())?;
        let region = Region::Global { prefix: 0, suffix: 0 };
        pilot
            .visit(model, region, q, t, price, |op, len| {
                reverse.resize(reverse.len() + len, op);
                Ok(())
            })
            .map_err(|_| Decline::Allocation)?;
        for part in reverse.chunk_by(|a, b| a == b).rev() {
            self.extend(model, part[0], part.len());
        }
        Ok(())
    }

    // Only use positions followed by a paired step, or a corner.
    // A changed price difference suggests repricing the corresponding
    // interval. Allow a neighboring sample on both sides, since even
    // a long plateau need not be part of a single optimum.
    fn points(&self, samples: &[Sample], price: usize) -> Result<Vec<Point>, Decline> {
        let mut points = Vec::new();
        points.try_reserve_exact(samples.len() + 2)?;
        points.push(Point { i: 0, j: 0, step: 0, paid: 0, difference: 0 });
        for (step, (i, j, paid)) in self.contacts().enumerate() {
            if i == 0 || i == self.i || !i.is_multiple_of(HEIGHT) { continue; }
            let sample = samples[i / HEIGHT - 1];
            if sample.column == j && sample.price >= 0 {
                points.push(Point { i, j, step, paid: paid as usize, difference: i64::from(paid) - sample.price });
            }
        }
        points.push(Point {
            i: self.i, j: self.j, step: self.steps.len(), paid: self.price,
            difference: self.price as i64 - price as i64,
        });
        Ok(points)
    }

    fn changes(points: &[Point]) -> Result<Vec<[usize; 2]>, Decline> {
        let mut spans = Vec::<[usize; 2]>::new();
        spans.try_reserve_exact(points.len())?;
        for k in 1..points.len() {
            if points[k].difference == points[k - 1].difference { continue; }
            let a = k.saturating_sub(2);
            let b = (k + 1).min(points.len() - 1);
            if let Some(last) = spans.last_mut() && a <= last[1] {
                last[1] = b;
            } else {
                spans.push([a, b]);
            }
        }
        Ok(spans)
    }

    pub(super) fn correct(
        mut self, model: Model, q: &[u8], t: &[u8], price: usize, samples: &[Sample],
    ) -> Result<Option<Script>, Decline> {
        if self.price == price { return Ok(Some(Script(self.steps))); }
        let points = self.points(samples, price)?;
        let spans = Self::changes(&points)?;
        let mut work = 0u64;
        let mut pilot = Workspace::default();
        let mut reverse = Vec::new();
        let old = std::mem::take(&mut self.steps);
        self.steps.try_reserve_exact(q.len() + t.len())?;
        let (mut cursor, mut total) = (0usize, self.price);
        for (k, &[lo, hi]) in spans.iter().enumerate() {
            // If necessary, try four neighboring samples instead
            // of one. Keep all replacements disjoint. Both attempts
            // count against the same budget for short pilot tables.
            let end = spans.get(k + 1).map_or(points.len() - 1, |r| r[0]);
            let wider = (lo.saturating_sub(3).max(cursor), (hi + 3).min(end));
            for (l, r) in [(lo, hi), wider] {
                let (a, b) = (points[l], points[r]);
                let q = &q[a.i..b.i];
                let t = &t[a.j..b.j];
                work += q.len() as u64 * t.len() as u64;
                if q.len().min(t.len()) > 4096 || work > self.paired.len() as u64 * 128 {
                    return Ok(None);
                }
                let paid = b.paid - a.paid;
                let Some(cost) = pilot.compute::<true>(model, q, t, paid, paid)? else { return Ok(None) };
                if (paid - cost) as i64 != b.difference - a.difference { continue; }
                total = total - paid + cost;
                self.steps.extend_from_slice(&old[points[cursor].step..a.step]);
                (self.i, self.j, self.price) = (a.i, a.j, 0);
                self.append(&mut pilot, model, q, t, cost, &mut reverse)?;
                debug_assert_eq!((self.i, self.j, self.price), (b.i, b.j, cost));
                cursor = r;
                break;
            }
            if cursor < hi { return Ok(None); }
        }
        debug_assert!(total >= price);
        if total != price { return Ok(None); }
        self.steps.extend_from_slice(&old[points[cursor].step..]);
        Ok(Some(Script(self.steps)))
    }
}

impl Workspace {
    pub(super) fn with_pilot(
        &mut self, model: Model, q: &[u8], t: &[u8], rows: &[Walls], guide: Guide,
    ) -> Result<i64, Decline> {
        let mut samples = Vec::new();
        samples.try_reserve_exact(q.len() / HEIGHT)?;
        samples.extend(guide.paired.iter().step_by(HEIGHT).skip(1)
            .map(|&j| Sample { column: j as usize, price: -1 }));
        let price = self.fill_strip::<false>(model, q, t, rows, &mut samples)?;
        match guide.correct(model, q, t, price as usize, &samples) {
            Ok(Some(script)) => self.guide = script,
            Err(Decline::Allocation) => return Err(Decline::Allocation),
            Ok(None) | Err(Decline::CheckpointLimit) => {
                let repeated = self.fill_strip::<true>(model, q, t, rows, &mut [])?;
                debug_assert_eq!(price, repeated);
            }
        }
        Ok(price)
    }
}
