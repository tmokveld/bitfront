//! Reconsider every query, including the next read on a changing graph.
//! Heuristics can refuse work but never authorize a miss or choose a walk.

use super::{Aligner, Dag, Prices, strip::{self, Answer}, wave::{self, Limits}};
use std::ops::ControlFlow::{self, Break, Continue};

#[cfg(test)]
use wave::Stop;

// Test controls belong to the worker. No environment switches, cross-test
// state or instrumentation in a library build.
#[cfg(test)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum Force { #[default] Auto, Wave, Strips, Wide }

#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Engine { Wave, Strips, Wide, Columns }

#[cfg(test)]
#[derive(Default, Debug, PartialEq, Eq)]
pub(crate) struct Route {
    pub wave: Option<Result<bool, Stop>>, // hit, certified miss, or reason for retry
    pub strips: bool,
    pub engine: Option<Engine>,
}

#[derive(Default)]
pub(super) struct Control {
    #[cfg(test)]
    pub force: Force,
    #[cfg(test)]
    pub last: Route,
}

// Too many independent segments or too little work per query makes even
// building a layout costly. The edge excess is available in constant time.
fn limits(p: Prices, dag: &Dag, m: usize, trace: bool) -> Option<Limits> {
    let w = dag.width();
    if !(384..65535).contains(&m) || w > 65535 || !(m / 2..=2 * m + 1).contains(&w)
        || dag.edge_count() - w > w / 32 || p.mismatch > 32 || p.first[0] > 32
        || p.extend[0] > 8
    {
        return None;
    }
    // A fraction of the estimated strip work, including reconstruction.
    // This is a trial budget, independent of the unknown optimal price.
    let span = if m < 2048 { 304 } else { 64 + m / 8 };
    let work = ((m as u64 * w.min(span) as u64) / if trace { 64 } else { 128 })
        .min(200_000) as usize;
    Some(Limits {
        price: (work.isqrt() / 2 + 4).min(192) as u16,
        work, comparisons: 16 * (m + work), slots: (w * 4).min(128 * 1024),
        queued: work.min(32 * 1024), records: work.min(128 * 1024),
    })
}

impl Control {
    fn plan(&mut self, p: Prices, dag: &Dag, m: usize, trace: bool) -> Option<Limits> {
        #[cfg(test)]
        {
            self.last = Route::default();
            match self.force {
                Force::Wave => return Some(Limits {
                    price: 4095, work: 2_000_000, comparisons: 16 << 20,
                    slots: 1 << 20, queued: 1 << 20, records: 1 << 20,
                }),
                Force::Strips | Force::Wide => return None,
                Force::Auto => {}
            }
        }
        limits(p, dag, m, trace)
    }
}

impl Aligner {
    pub(super) fn global<const TRACE: bool>(
        &mut self, dag: &Dag, q: &[u8], k: usize,
    ) -> ControlFlow<Option<Answer>> {
        if let Some(l) = self.control.plan(self.prices, dag, q.len(), TRACE) {
            let trial = wave::attempt::<TRACE>(dag, q, self.prices, k, l);
            #[cfg(test)]
            { self.control.last.wave = Some(trial.as_ref().map(Option::is_some).map_err(|&s| s)); }
            if let Ok(answer) = trial {
                #[cfg(test)]
                { self.control.last.engine = Some(Engine::Wave); }
                return Break(answer);
            }
        }
        #[cfg(test)]
        if self.control.force == Force::Wide {
            self.control.last.engine = Some(Engine::Wide);
            return Continue(());
        }
        if let Some(answer) = strip::solve(self, dag, q, TRACE.then_some(k)) {
            #[cfg(test)]
            { self.control.last.engine = Some(Engine::Strips); }
            return Break((answer.score <= k).then_some(answer));
        }
        #[cfg(test)]
        { self.control.last.engine = Some(Engine::Wide); }
        Continue(())
    }
}
