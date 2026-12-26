//! Dispatch once per search, not per row. Band arithmetic, guards, indices,
//! match extension and total costs keep their original widths.

use super::{Band, Bound, Buffers, Error, Hit, Scoring, Search, Workspace, bidirectional};
use crate::affine::compute::{SparseRows, TraceRows};

pub(in crate::affine::compute) trait Offset: Copy + Default + Ord + Into<i32> + std::ops::Add<Output = Self> {
    const NIL: Self;
    const ONE: Self;
    const MAX: Self;
    fn store(h: i32) -> Self;
    fn saturating_add(self, rhs: Self) -> Self;
}

impl Offset for i16 {
    const NIL: Self = Self::MIN;
    const ONE: Self = 1;
    const MAX: Self = Self::MAX;
    #[inline(always)]
    fn store(h: i32) -> Self {
        debug_assert!(i16::try_from(h).is_ok());
        h as i16
    }
    #[inline(always)]
    fn saturating_add(self, rhs: Self) -> Self { self.saturating_add(rhs) }
}

impl Offset for i32 {
    const NIL: Self = Self::MIN;
    const ONE: Self = 1;
    const MAX: Self = Self::MAX;
    #[inline(always)]
    fn store(h: i32) -> Self { h }
    #[inline(always)]
    fn saturating_add(self, rhs: Self) -> Self { self.saturating_add(rhs) }
}

pub(super) enum Storage {
    Compact(Buffers<i16>),
    Wide(Buffers<i32>),
}

pub(in crate::affine::compute) struct Scratch(Storage);

impl Default for Scratch {
    fn default() -> Self { Self(Storage::Compact(Buffers::default())) }
}

impl Scratch {
    // Only between independent traced pieces. The next selection
    // still checks both axes and its working limit before writing.
    pub(in crate::affine::compute) fn discard_wide(&mut self) {
        if matches!(self.0, Storage::Wide(_)) { *self = Self::default(); }
    }

    // A reach may advance one byte past the edge before it is rejected.
    // Either axis can be the target on transposition. Even if incremented
    // once per score, MIN stays negative; pre-gap scores fit as well.
    // Saturating sums preserve the meeting test against a representable
    // target length. Retain just one set of high-water marks.
    pub(super) fn fits(search: &Search<'_>, limit: usize) -> bool {
        const MAX: usize = i16::MAX as usize;
        search.query.len().max(search.target.len()) < MAX && limit <= MAX
    }

    pub(super) fn select(&mut self, search: &Search<'_>, limit: usize) -> &mut Storage {
        if matches!(self.0, Storage::Compact(_)) && !Self::fits(search, limit) {
            self.0 = Storage::Wide(Buffers::default());
        }
        &mut self.0
    }

    // Sparse rows store completed target reaches only. A move beyond
    // the edge is computed and rejected in i32 before narrowing. Neither
    // the query length nor a sparse event price is stored in these cells.
    pub(in crate::affine::compute) fn sparse(&mut self, target_len: usize) -> SparseRows<'_> {
        if target_len > i16::MAX as usize && matches!(self.0, Storage::Compact(_)) {
            self.0 = Storage::Wide(Buffers::default());
        }
        match &mut self.0 {
            Storage::Compact(b) => SparseRows::Compact(&mut b.matches),
            Storage::Wide(b) => SparseRows::Wide(&mut b.matches),
        }
    }

    pub(super) fn meet<const N: usize, const TRACE: bool, const ORIGINS: bool>(
        &mut self, search: &Search<'_>, scoring: &Scoring<N>, bound: Bound, first: Option<i32>, radius: usize,
    ) -> Result<Option<Hit>, Error> {
        match self.select(search, bound.limit) {
            Storage::Compact(b) => bidirectional::search::<N, TRACE, ORIGINS, _>(&mut b.rings, search, scoring, bound, first, radius),
            Storage::Wide(b) => bidirectional::search::<N, TRACE, ORIGINS, _>(&mut b.rings, search, scoring, bound, first, radius),
        }
    }

    pub(super) fn free<const N: usize, const REVERSE: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, pad: usize, first: i32, clip: Option<Band>,
    ) -> Result<Option<Hit>, Error> {
        match self.select(search, scoring.limit) {
            Storage::Compact(b) => b.free::<N, REVERSE>(search, scoring, pad, first, clip),
            Storage::Wide(b) => b.free::<N, REVERSE>(search, scoring, pad, first, clip),
        }
    }
}

impl<T: Offset> Buffers<T> {
    fn free<const N: usize, const REVERSE: bool>(
        &mut self, search: &Search<'_>, scoring: Scoring<N>, pad: usize, first: i32, clip: Option<Band>,
    ) -> Result<Option<Hit>, Error> {
        if let Some(clip) = clip {
            bidirectional::bounded::<N, REVERSE, T>(&mut self.rings, search, scoring, pad, first, clip)
        } else {
            bidirectional::free_score::<N, REVERSE, T>(&mut self.rings, search, &scoring, pad)
        }
    }
}

impl Workspace {
    pub(in crate::affine) fn history(&self) -> TraceRows<'_> {
        match &self.scratch.0 {
            Storage::Compact(b) => TraceRows::Compact(&b.matches),
            Storage::Wide(b) => TraceRows::Wide(&b.matches),
        }
    }

    #[cfg(test)]
    pub(in crate::affine) fn history_len(&self) -> usize {
        match self.history() {
            TraceRows::Compact(rows) => rows.len(),
            TraceRows::Wide(rows) => rows.len(),
        }
    }
}
