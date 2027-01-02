//! Reconsider every query, including the next read on a changing graph.
//! Heuristics can refuse work but never authorize a miss or choose a walk.

use super::{Cell, Dag, Ends, Error, Placement, Prices, strip, trace, wave::{self, Limits}};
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

#[cfg(test)]
#[derive(Default)]
pub(super) struct Control {
    pub force: Force,
    pub last: Route,
}

// N gap lines, F stored fields. Changing representation releases the
// previous allocation. A wavefront never needs either buffer.
enum Scratch<const N: usize, const F: usize> {
    Wide(Vec<Cell<N>>),
    Packed(Vec<[u16; F]>),
}

pub(super) struct Worker<const N: usize, const F: usize> {
    pub prices: Prices<N>,
    scratch: Scratch<N, F>,
    #[cfg(test)]
    pub control: Control,
}

pub(super) struct Answer {
    pub score: usize,
    pub hit: Option<Placement>,
}

#[derive(Clone, Copy)]
pub(super) struct Request<'a, const N: usize> {
    pub prices: Prices<N>,
    pub ends: Ends,
    pub dag: &'a Dag,
    pub query: &'a [u8],
    pub cutoff: usize,
}

// Too many independent segments or too little work per query makes even
// building a layout costly. Edge excess is available in constant time.
fn limits<const N: usize>(req: Request<'_, N>, trace: bool) -> Option<Limits> {
    let Request { prices: p, ends, dag, query, .. } = req;
    let m = query.len();
    let w = dag.width();
    // Every rank (including the sink, excluding the source) has a parent.
    let extra = dag.edge_count() - w;
    if !(384..65535).contains(&m) || w > 65535 || !(m / 2..=2 * m + 1).contains(&w)
        || extra > w / 32 || p.mismatch > 32
        || p.first.iter().any(|&f| f > 32) || p.extend.iter().any(|&e| e > 8)
    {
        return None;
    }
    if !ends.anchored() {
        // A single cheap gap can expose many candidate origins.
        // Keep a low price limit and a separate cap on match work.
        if p.mismatch > 4 { return None; }
        let price = (m / 64).clamp(8, 32) as u16;
        let work = ((m as u64 * w as u64) / if trace { 24 } else { 48 })
            .min(200_000) as usize;
        return Some(Limits {
            price, probe: Some((price / 3).max(4)), work, comparisons: 16 * (m + work),
            slots: (w * 16).min(256 * 1024),
            queued: work.min(128 * 1024), records: work.min(128 * 1024),
        });
    }
    // A large size disparity with few alternatives favors the masked
    // strip solver. The number of byte nodes is only a length proxy.
    if N == 1 && ends == Ends::Global && m.abs_diff(w - 1) > m / 16 + extra {
        return None;
    }
    // A fraction of the estimated strip work, including reconstruction.
    // This is a trial budget, independent of the unknown optimal price.
    let span = if m < 2048 { 304 } else { 64 + m / 8 };
    let work = ((m as u64 * w.min(span) as u64) / if trace { 64 } else { 128 })
        .min(200_000) as usize;
    let x = p.mismatch as u16;
    let price = ((work.isqrt() / 2 + 4).min(192) as u16).max(x);
    Some(Limits {
        price, probe: Some((price / 3).max(x)),
        work, comparisons: 16 * (m + work), slots: (w * 4).min(128 * 1024),
        queued: work.min(32 * 1024), records: work.min(128 * 1024),
    })
}

impl<const N: usize, const F: usize> Worker<N, F> {
    pub fn new(prices: Prices<N>) -> Self {
        const { assert!((N == 1 || N == 2) && F == 1 + 2 * N); }
        Self {
            prices, scratch: Scratch::Wide(Vec::new()),
            #[cfg(test)]
            control: Control::default(),
        }
    }

    pub fn wide(&mut self) -> &mut Vec<Cell<N>> {
        if !matches!(self.scratch, Scratch::Wide(_)) {
            self.scratch = Scratch::Wide(Vec::new());
        }
        let Scratch::Wide(cells) = &mut self.scratch else { unreachable!() };
        cells
    }

    pub fn packed(&mut self) -> &mut Vec<[u16; F]> {
        if !matches!(self.scratch, Scratch::Packed(_)) {
            self.scratch = Scratch::Packed(Vec::new());
        }
        let Scratch::Packed(cells) = &mut self.scratch else { unreachable!() };
        cells
    }

    #[cfg(test)]
    pub fn capacities(&self) -> (usize, usize) {
        match &self.scratch {
            Scratch::Wide(cells) => (cells.capacity(), 0),
            Scratch::Packed(cells) => (0, cells.capacity()),
        }
    }

    #[cfg(test)]
    pub fn wide_len(&self) -> usize {
        match &self.scratch {
            Scratch::Wide(cells) => cells.len(),
            Scratch::Packed(_) => 0,
        }
    }

    fn plan(&mut self, req: Request<'_, N>, trace: bool) -> Option<Limits> {
        #[cfg(test)]
        {
            self.control.last = Route::default();
            match self.control.force {
                Force::Wave => return Some(Limits {
                    price: 4095, probe: None, work: 2_000_000, comparisons: 16 << 20,
                    slots: 1 << 20, queued: 1 << 20, records: 1 << 20,
                }),
                Force::Strips | Force::Wide => return None,
                Force::Auto => {}
            }
        }
        limits(req, trace)
    }

    fn fast<const TRACE: bool>(
        &mut self, req: Request<'_, N>, group: Option<&strip::WordGroup<'_>>,
    ) -> ControlFlow<Option<Answer>> {
        let mut refused = false;
        if let Some(l) = self.plan(req, TRACE) {
            let trial = wave::attempt::<N, F, TRACE>(req, l);
            #[cfg(test)]
            { self.control.last.wave = Some(trial.as_ref().map(Option::is_some).map_err(|&s| s)); }
            if let Ok(answer) = trial {
                #[cfg(test)]
                { self.control.last.engine = Some(Engine::Wave); }
                return Break(answer);
            }
            refused = true;
        }
        let selected = strip::eligible(req.prices, req.dag, req.query.len());
        #[cfg(test)]
        let selected = match self.control.force {
            Force::Wide => false,
            Force::Strips => true,
            _ => selected,
        };
        if selected {
            #[cfg(test)]
            { self.control.last.strips = true; }
            if let Some(answer) = strip::solve(req, TRACE, refused, self.packed(), group) {
                #[cfg(test)]
                { self.control.last.engine = Some(Engine::Strips); }
                return Break((answer.score <= req.cutoff).then_some(answer));
            }
        }
        #[cfg(test)]
        { self.control.last.engine = Some(Engine::Wide); }
        Continue(())
    }

    pub fn score(
        &mut self, ends: Ends, query: &[u8], dag: &Dag, cutoff: usize,
    ) -> Result<Option<usize>, Error> {
        self.score_with(ends, query, dag, cutoff, None)
    }

    pub fn score_with(
        &mut self, ends: Ends, query: &[u8], dag: &Dag, cutoff: usize, group: Option<&strip::WordGroup<'_>>,
    ) -> Result<Option<usize>, Error> {
        let req = Request { prices: self.prices, ends, query, dag, cutoff };
        if let Break(answer) = self.fast::<false>(req, group) { return Ok(answer.map(|a| a.score)); }
        self.prices.score(ends, query, dag, cutoff, self.wide())
    }

    pub fn place(
        &mut self, ends: Ends, query: &[u8], dag: &Dag, cutoff: usize,
    ) -> Result<Option<Placement>, Error> {
        self.place_with(ends, query, dag, cutoff, None)
    }

    pub fn place_with(
        &mut self, ends: Ends, query: &[u8], dag: &Dag, cutoff: usize, group: Option<&strip::WordGroup<'_>>,
    ) -> Result<Option<Placement>, Error> {
        let req = Request { prices: self.prices, ends, query, dag, cutoff };
        if let Break(answer) = self.fast::<true>(req, group) { return Ok(answer.and_then(|a| a.hit)); }
        let stride = trace::spacing::<N>(query.len(), dag.width());
        self.prices.place(ends, query, dag, cutoff, self.wide(), stride)
    }
}
