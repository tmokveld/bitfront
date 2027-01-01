//! Share one set of fit parameters across observations. Accumulate
//! integer gains locally. Replay floating-point updates in input order.

use super::super::{InputTooLong, emission::Workspace, push, reset};
use super::{Fit, Reads, Result, Scores, individual};
use rayon::prelude::*;

#[derive(Default)]
pub(in super::super) struct Observations {
    serial: Workspace,
    slots: Vec<Slot>,
}

struct Slot {
    work: Workspace,
    votes: Scores,
    result: Result<bool>,
}

impl Slot {
    fn prepare(&mut self, w: &[u8], votes: &Scores) -> Result<()> {
        debug_assert_eq!(self.votes.letters, votes.letters);
        self.work.defer(w.len())?;
        reset(&mut self.votes.changes, votes.changes.len(), 0)?;
        let copies = &mut self.votes.copies;
        copies.clear();
        copies.try_reserve_exact(votes.copies.len()).map_err(|_| InputTooLong)?;
        copies.extend_from_slice(&votes.copies);
        for edit in copies {
            edit.gain = 0;
        }
        Ok(())
    }

    fn merge(&self, votes: &mut Scores) {
        // Each entry gets at most one rounded log gain per read.
        // Even 512 times ceil(4096 * ln(1e50)) fits easily in i64.
        for (x, y) in votes.changes.iter_mut().zip(&self.votes.changes) {
            *x += y;
        }
        for (x, y) in votes.copies.iter_mut().zip(&self.votes.copies) {
            x.gain += y.gain;
        }
    }
}

impl Observations {
    pub fn observe(
        &mut self,
        votes: &mut Scores,
        state: &Fit,
        reads: &Reads,
        scales: &[f64],
        radius: usize,
        weights: &[f64],
    ) -> Result<bool> {
        let w = &state.word;
        let n = state.workers.count(w.len(), reads.len(), votes.pitch, radius);
        let alphabet = votes.letters.len();
        let channel = |scale| individual(state.rates, scale).kernel(alphabet);
        debug_assert_eq!(reads.len(), scales.len());
        if n == 1 {
            self.slots.clear();
            for (r, &scale) in reads.iter().zip(scales) {
                if !votes.observe(w, r, radius, channel(scale), weights, &mut self.serial)? {
                    return Ok(false);
                }
            }
            return Ok(true);
        }

        self.slots.truncate(n);
        while self.slots.len() < n {
            let slot = Slot {
                work: Workspace::default(),
                votes: Scores::new(&[], &votes.letters, Vec::new())?,
                result: Ok(false),
            };
            push(&mut self.slots, slot)?;
        }
        for slot in &mut self.slots {
            slot.prepare(w, votes)?;
        }
        // Limit deferred counts to one read per slot. Never group the
        // floating-point additions, even when many reads are identical.
        for (group, scales) in reads.chunks(n).zip(scales.chunks(n)) {
            let active = &mut self.slots[..group.len()];
            active.par_iter_mut().enumerate().for_each(|(i, slot)| {
                slot.votes.log = 0.;
                let ch = channel(scales[i]);
                slot.result = slot.votes.observe(w, &group[i], radius, ch, weights, &mut slot.work);
            });
            for slot in active {
                if !slot.result? {
                    return Ok(false);
                }
                votes.log += slot.votes.log;
                slot.work.replay(&mut votes.amounts);
            }
        }
        for slot in &self.slots {
            slot.merge(votes);
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::{
        Workers,
        emission::{CopyChange, Rates},
    };
    use super::*;

    fn bits(s: &Scores) -> [u64; 8] {
        let x = s.amounts;
        [s.log, x.total, x.add, x.drop, x.sub, x.left, x.right, x.both].map(f64::to_bits)
    }

    #[test]
    fn ordered_updates_preserve_every_bit() {
        let word: Vec<_> = (0..151).map(|i| (i % 5) as u8).collect();
        let mut reads = Vec::new();
        for i in 0..13 {
            let mut r = word.clone();
            r.remove(8 * i);
            r.insert(9 * i, 3);
            if i % 2 == 0 {
                r.insert(3 * i, 4);
            }
            reads.push(r);
        }
        reads[11] = reads[2].clone();
        let mut state = Fit {
            word,
            rates: Rates { add: 0.13, drop: 0.08, sub: 0.02, copy: 0.17, first: 0.73 },
            radius: 8,
            density: 0.,
            workers: Workers(1),
        };
        let make = || {
            let copies = [70, 75].map(|active| CopyChange { pos: 70, span: 5, active, gain: 0 });
            Scores::new(&state.word, &[0, 1, 2, 3, 4], copies.into()).unwrap()
        };
        let scales: Vec<_> = (0..reads.len()).map(|i| (8 + i % 6) as f64 / 11.).collect();
        let weights = super::super::information(&state.word).unwrap();
        let mut work = Observations::default();
        for radius in [11, 6, 19] {
            let mut expected = make();
            let mut serial = Workspace::default();
            for (r, &scale) in reads.iter().zip(&scales) {
                let ch = individual(state.rates, scale).kernel(5);
                assert!(
                    expected.observe(&state.word, r, radius, ch, &weights, &mut serial).unwrap()
                );
            }
            for n in [3, 8, 2, 1, 5] {
                state.workers = Workers(n);
                let mut got = make();
                assert!(work.observe(&mut got, &state, &reads, &scales, radius, &weights).unwrap());
                assert_eq!(bits(&got), bits(&expected));
                assert_eq!(got.changes, expected.changes);
                for (x, y) in got.copies.iter().zip(&expected.copies) {
                    assert_eq!(x.gain, y.gain);
                }
            }
        }
        // An impossible observation in a partial final group must decline.
        reads[12].resize(310, 2);
        assert!(!work.observe(&mut make(), &state, &reads, &scales, 10, &weights).unwrap());
    }

    #[test]
    fn scheduling_limits_only_the_extra_tables() {
        let workers = Workers(8);
        assert_eq!(workers.count(12, 8, 5, 4), 1);
        assert_eq!(workers.count(256, 3, 5, 4), 1);
        assert_eq!(workers.count(500, 3, 5, 4), 3);
        assert_eq!(workers.count(1000, 9, 9, 4), 8);
        assert!(workers.count(16_384, 128, 17, 19) < 8);
        assert_eq!(workers.count(18_432, 7, 513, 14), 1);
    }
}
