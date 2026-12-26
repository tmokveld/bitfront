//! Affine alignment by bounded differences. The interior carries the
//! derivative of the best prefix cost and an offer to extend each gap.
//! Only the boundaries need absolute prices.

use super::{Aligner, Gap};
use std::collections::TryReserveError;

mod anchors;
mod band;
mod corridor;
mod cuts;
mod floors;
mod free;
mod indel;
mod kernel;
mod missing;
mod moving;
mod period;
mod strip;
pub(super) use cuts::{Node, Plan, Rule};
pub(super) use strip::{brisk, compact, rivals, unsuited};
pub(super) use missing::{Words, disjoint, skip_index};
mod trace;

#[cfg(test)]
mod tests;

use kernel::{History, PAD, W};

// Covers a full rectangle up to 50 kb square even without pruning. On
// larger problems the cap applies to the tiles actually visited.
const TILE: usize = 256;
const MAX_EDGES: usize = (64 << 20) / size_of::<Edge>();
const RETAIN: usize = 2 << 20;

// Bounds grid arithmetic, including script pricing on 32-bit targets.
// The grid charges at most 127 normalized units per byte.
pub(super) const MAX_SPAN: usize = 4_000_000;

pub(super) const SIMD: bool = cfg!(any(
    all(target_arch = "aarch64", target_feature = "neon"),
    all(target_arch = "x86_64", target_feature = "sse2"),
));

// How much the price grows along these edges.
fn rise(edges: &[Edge]) -> i64 { edges.iter().map(|e| i64::from(e.delta)).sum() }

pub(super) enum Region {
    Global { prefix: usize, suffix: usize },
    Free { starts: [usize; 2], end: [usize; 2] },
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct Piece {
    start: i8,
    extend: i8,
}

impl Piece {
    fn new(g: Gap) -> Option<Self> {
        Some(Self { start: g.cost(1)?.try_into().ok()?, extend: g.extend.try_into().ok()? })
    }

    fn price(self, n: usize) -> i64 {
        i64::from(self.start) + i64::from(self.extend) * (n as i64 - 1)
    }
}

#[derive(Clone, Copy)]
pub(super) struct Model {
    // The first piece has the lower extension cost. The pruning proof
    // uses its offer, even when the other piece wins at length one.
    first: Piece,
    second: Piece,
    mismatch: i8,
}

impl Model {
    pub(super) fn new(a: &Aligner) -> Option<Self> {
        let mut first = Piece::new(a.first)?;
        let mut second = Piece::new(a.second.map_or(a.first, |s| s.gap))?;
        // Adjacent prices differ by at most u = gap(1). Each offer
        // subtracts its own start price P and lies in [-u-open, u].
        // This check gives u + max(P) <= 127, hence 2u <= 126.
        first.start.checked_add(second.start)?;
        if first.extend > second.extend {
            std::mem::swap(&mut first, &mut second);
        }
        // Two opposing one-byte gaps preserve both endpoints and cost
        // at most 2u (merging adjacent runs only helps). Even after
        // clipping, a mismatch above 127 strictly loses, so traceback
        // cannot select it, including with free ends.
        let mismatch = a.mismatch.try_into().unwrap_or(i8::MAX);
        Some(Self { first, second, mismatch })
    }

    pub(super) fn mismatch(self) -> usize { self.mismatch as usize }

    fn dual(self) -> bool { self.first != self.second }

    // For a single-piece direct trace on two 32-byte strips, keep
    // two lanes per byte. Adjacent differences are in [-u,u] and
    // global diagonal increases in [0,2u]. Reserve 15 for losing pairs.
    fn packed(self) -> bool {
        W == 32 && !self.dual() && self.first.start <= 7
    }

    pub(super) fn gap(self, n: usize) -> i64 {
        if n == 0 { 0 } else { self.first.price(n).min(self.second.price(n)) }
    }

    pub(super) fn extend(self) -> usize { self.first.extend as usize }

    // After subtracting the cheapest slope times the net displacement,
    // this much can be charged per disrupted, disjoint word of length ≥ 2.
    pub(super) fn disruption(self) -> usize {
        let e = self.extend();
        (self.mismatch as usize).min(self.gap(1) as usize - e).min(4 * e)
    }

    fn axis(self, edges: &mut [Edge]) {
        let mut last = 0;
        for (k, e) in edges.iter_mut().enumerate() {
            let cost = self.gap(k + 1);
            *e = Edge::boundary((cost - last) as i8);
            last = cost;
        }
    }
}

// A horizontal or vertical cut. The delta runs along the cut. The
// perpendicular gap offers are relative to the previous price on the cut.
#[derive(Default, Clone, Copy)]
struct Edge {
    delta: i8,
    first: i8,
    second: i8,
}

impl Edge {
    fn boundary(delta: i8) -> Self { Self { delta, first: delta, second: delta } }

    fn credit(self) -> i64 { i64::from(self.delta) - i64::from(self.first) }
}

#[derive(Default, Clone, Copy)]
struct Slab {
    column: usize,
    offset: usize,
}

// Reaching the edge cap depends only on the input. An allocator
// refusal can vary across otherwise identical calls, including retries.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Decline {
    CheckpointLimit,
    Allocation,
}

impl From<TryReserveError> for Decline {
    fn from(_: TryReserveError) -> Self { Self::Allocation }
}

#[derive(Default)]
pub(super) struct Workspace {
    symbols: Vec<i8>,
    edges: Vec<Edge>,
    bounds: Vec<i64>,
    slabs: Vec<Slab>,
    rows: moving::Rows,
    band: corridor::Band,
    letters: Vec<i8>,
    height: usize,
    saved: Vec<Edge>,
    history: Vec<History>,
    guide: strip::Script,
    period: Option<period::Trace>,
    words: cuts::Words,
}

fn grow<T: Default + Copy>(v: &mut Vec<T>, len: usize) -> Result<(), Decline> {
    if v.len() < len {
        v.try_reserve_exact(len - v.len())?;
        v.resize(len, T::default());
    }
    Ok(())
}

fn direct(n: usize, m: usize) -> bool {
    n.saturating_mul(m) <= 1024 * 1024 && kernel::vectors(n, m) * W <= RETAIN
}

// Padded cells and SIMD width. Test the usual direct limits even if
// the selected trace format will store fewer bytes.
pub(super) fn direct_shape(n: usize, m: usize) -> Option<(usize, usize)> {
    direct(n, m).then(|| (kernel::vectors(n, m) * W, W))
}

impl Workspace {
    // The scalar band and the heights of `indel` are never live together.
    pub(super) fn offers(&mut self, len: usize) -> Result<&mut [[i64; 3]], Decline> {
        grow(&mut self.bounds, 3 * len)?;
        Ok(self.bounds[..3 * len].as_chunks_mut::<3>().0)
    }

    // Avoid pinning the storage of an unusually large call across a batch.
    pub(super) fn release(&mut self) {
        self.guide = Default::default();
        self.period = None;
        if self.saved.capacity() > RETAIN / size_of::<Edge>() { self.saved = Vec::new(); }
        if self.edges.capacity() > RETAIN / size_of::<Edge>() { self.edges = Vec::new(); }
        self.rows.release();
    }

    fn load(&mut self, t: &[u8]) -> Result<(), Decline> {
        grow(&mut self.symbols, t.len() + 2 * PAD)?;
        for (slot, &b) in self.symbols[PAD..].iter_mut().zip(t.iter().rev()) { *slot = b as i8; }
        Ok(())
    }

    fn begin_global(&mut self) {
        self.guide = Default::default();
        self.period = None;
        self.band = Default::default();
        self.rows.active = false;
    }

    // Only a completed search may reject the caller's inclusive cutoff.
    // Keep storage failures distinct from an exact miss.
    pub(super) fn compute<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], limit: usize, script: usize,
    ) -> Result<Option<usize>, Decline> {
        self.begin_global();
        let (n, m) = (q.len(), t.len());
        if n == 0 || m == 0 {
            let gap = model.gap(n + m) as usize;
            return Ok((gap <= limit).then_some(gap));
        }
        let price = script.min(limit);
        let small = direct(n, m);
        if small { self.load(t)?; }
        let cost = if small && let Some(cost) = self.corridor::<TRACE>(model, q, t, price)? {
            cost
        } else if small {
            grow(&mut self.edges, n + m + PAD)?;
            let (left, top) = self.edges.split_at_mut(n);
            model.axis(left);
            model.axis(&mut top[..m]);
            let symbols = &self.symbols[..m + 2 * PAD];
            if TRACE && model.packed() {
                grow(&mut self.history, kernel::vectors(n, m).div_ceil(2))?;
                kernel::fill::<false, true, true>(model, q, symbols, top, left, &mut self.history);
            } else {
                if TRACE { grow(&mut self.history, kernel::vectors(n, m))?; }
                fill::<TRACE>(model, q, symbols, top, left, &mut self.history);
            }
            model.gap(m) + rise(left)
        } else {
            // Keep checkpoint capacity decisions stable across successful
            // cutoffs. For endpoint or cost alone the caller can narrow it.
            let upper = if TRACE { script } else { price };
            // A skipped probe or deterministic storage limit hands the
            // whole problem to the existing solver with its original bound.
            let found = match self.scan::<TRACE>(model, q, t, upper) {
                Ok(Some(cost)) => moving::Outcome::Exact(cost),
                Ok(None) | Err(Decline::CheckpointLimit) => self.moving::<TRACE>(model, q, t, upper)?,
                Err(reason) => return Err(reason),
            };
            if let moving::Outcome::Exact(cost) = found {
                cost
            } else {
                self.load(t)?;
                grow(&mut self.edges, TILE + m + PAD)?;
                let upper = if let moving::Outcome::Ceiling(price) = found { price } else { self.upper_bound(model, q, t, upper)? };
                match self.banded::<TRACE>(model, q, t, upper) {
                    // Too many tiles to keep. Save some rows and fill the
                    // blocks between them again during the trace.
                    Err(Decline::CheckpointLimit) => {
                        self.saved = Vec::new();
                        self.settle::<TRACE>(model, q, m, upper, &Default::default())?
                    }
                    done => done?,
                }
            }
        };
        debug_assert!(cost >= 0);
        Ok((cost as usize <= limit).then_some(cost as usize))
    }
}

fn fill<const TRACE: bool>(
    model: Model, q: &[u8], symbols: &[i8], top: &mut [Edge], left: &mut [Edge], history: &mut [History],
) {
    if model.dual() {
        kernel::fill::<true, TRACE, false>(model, q, symbols, top, left, history);
    } else {
        kernel::fill::<false, TRACE, false>(model, q, symbols, top, left, history);
    }
}
