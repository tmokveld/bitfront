//! Sum integer edit scores over consecutive groups of observations.

use super::super::super::{Workers, buffer, copy, push};
use super::{Pass, Repeat, Result, Sample, Votes, Weights, reset};
use rayon::prelude::*;

#[derive(Default)]
pub(super) struct Passes {
    serial: Pass,
    groups: Vec<Group>,
}

struct Group {
    pass: Pass,
    scores: Vec<i64>,
    sites: Vec<Vec<Repeat>>,
    result: Result<bool>,
}

impl Pass {
    fn all(
        &mut self,
        w: &[u8],
        samples: &[Sample<'_>],
        radius: usize,
        weights: Weights,
        mut votes: Votes<'_>,
    ) -> Result<bool> {
        for sample in samples {
            let next = match &mut votes {
                Votes::Letters(letters, scores) => Votes::Letters(letters, scores),
                Votes::Copies(sites) => Votes::Copies(sites),
            };
            if !self.observe(w, sample, radius, weights, next)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

impl Group {
    fn prepare(&mut self, votes: &Votes<'_>) -> Result<()> {
        match votes {
            Votes::Letters(_, scores) => reset(&mut self.scores, scores.len(), 0),
            Votes::Copies(sites) => {
                // Copy proposals start at zero, after all letter passes.
                self.scores = Vec::new();
                self.sites = buffer(sites.len())?;
                for row in sites.iter() {
                    self.sites.push(copy(row)?);
                }
                Ok(())
            }
        }
    }

    fn merge(&self, votes: &mut Votes<'_>) {
        // Grouping and weighting preserve the same total of at most
        // 512 rounded gains per entry.
        match votes {
            Votes::Letters(_, scores) => {
                for (x, y) in scores.iter_mut().zip(&self.scores) {
                    *x += y;
                }
            }
            Votes::Copies(sites) => {
                for (a, b) in sites.iter_mut().zip(&self.sites) {
                    for (x, y) in a.iter_mut().zip(b) {
                        x.longer += y.longer;
                        x.shorter += y.shorter;
                    }
                }
            }
        }
    }
}

impl Passes {
    pub fn observe(
        &mut self,
        w: &[u8],
        samples: &[Sample<'_>],
        radius: usize,
        weights: Weights,
        workers: Workers,
        mut votes: Votes<'_>,
    ) -> Result<bool> {
        let pitch = match &votes {
            Votes::Letters(letters, _) => 2 * letters.len() + 1,
            Votes::Copies(_) => 3 * (1 + super::PERIOD),
        };
        let n = workers.count(w.len(), samples.len(), pitch, radius);
        if n == 1 {
            self.groups.clear();
            return self.serial.all(w, samples, radius, weights, votes);
        }
        self.groups.truncate(n);
        while self.groups.len() < n {
            let group = Group {
                pass: Pass::default(),
                scores: Vec::new(),
                sites: Vec::new(),
                result: Ok(false),
            };
            push(&mut self.groups, group)?;
        }
        for group in &mut self.groups {
            group.prepare(&votes)?;
        }
        self.groups.par_iter_mut().enumerate().for_each(|(i, group)| {
            let block = &samples[i * samples.len() / n..(i + 1) * samples.len() / n];
            let local = match &votes {
                Votes::Letters(letters, _) => Votes::Letters(letters, &mut group.scores),
                Votes::Copies(_) => Votes::Copies(&mut group.sites),
            };
            group.result = group.pass.all(w, block, radius, weights, local);
        });
        // Check in input order even when a later group finished first.
        for group in &self.groups {
            if !group.result? {
                return Ok(false);
            }
            group.merge(&mut votes);
        }
        Ok(true)
    }
}
