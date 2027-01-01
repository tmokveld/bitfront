//! Scalar, slice and streaming adapters share the ordinary batch workers.

use super::{Aligner, Dag, Engine, Query};
use crate::graph::{StrandError, StrandPlacement, StrandPolicy, StrandScore};

type Slot<T> = Result<Option<T>, StrandError>;

impl Engine {
    fn strand_score(
        &mut self,
        policy: StrandPolicy,
        query: &[u8],
        dag: &Dag,
        bound: Option<usize>,
    ) -> Slot<StrandScore> {
        let answer = self.reverse.select(
            policy,
            self.mode,
            query,
            |mode, q| self.solver.score(mode, q, dag, bound),
            |&score| score,
        )?;
        Ok(answer.map(|(strand, score)| StrandScore { score, strand }))
    }

    pub(super) fn strand_align(
        &mut self,
        policy: StrandPolicy,
        query: &[u8],
        dag: &Dag,
        bound: Option<usize>,
    ) -> Slot<StrandPlacement> {
        let answer = self.reverse.select(
            policy,
            self.mode,
            query,
            |mode, q| self.solver.align(mode, q, dag, bound),
            |hit| hit.alignment.score,
        )?;
        Ok(answer.map(|(strand, hit)| StrandPlacement::new(strand, query.len(), hit)))
    }
}

impl Aligner {
    /// Select a query strand for one or many reads, reusing this worker.
    /// The graph always runs forward. Forward accepts arbitrary literal bytes.
    /// Reverse and both require DNA IUPAC letters (no U), preserve ASCII case
    /// and still compare literally. N matches only N. Overlap allowances and
    /// [`StrandPlacement::query`] refer to the original read.
    ///
    /// Both checks the whole read before solving forward then reverse. An
    /// error from either solve fails the query, even after a forward exact
    /// match. Identical requests (including allowances) share a single
    /// solve. Forward wins ties. Thresholds apply to both strands unchanged.
    /// Each worker retains at most 64 KiB of reverse-complement storage in
    /// addition to its ordinary scratch. Larger reads use temporary space.
    ///
    /// ```
    /// use bitfront::{graph::{Strand, StrandPolicy, batch::{Aligner, Mode, Scoring}}, poa::Graph};
    /// let g = Graph::from_read(b"GGAC")?;
    /// let mut worker = Aligner::new(Scoring {
    ///     mode: Mode::Infix, bound: Some(0), ..Scoring::default()
    /// })?;
    /// let mut both = worker.strands(StrandPolicy::Both);
    /// let hit = both.align(b"GTCC", g.dag())?.unwrap();
    /// assert_eq!((hit.strand, hit.query.clone(), hit.score()), (Strand::Reverse, 0..4, 0));
    /// assert_eq!(&*hit.oriented_slice(b"GTCC")?, b"GGAC");
    /// let scores = both.scores_against(["GTCC", "AAAA", "GGAC"], g.dag())
    ///     .collect::<Result<Vec<_>, _>>()?;
    /// assert_eq!(scores[0].unwrap().strand, Strand::Reverse);
    /// assert_eq!(scores[1], None);
    /// assert_eq!(scores[2].unwrap().strand, Strand::Forward);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn strands(&mut self, policy: StrandPolicy) -> Strands<'_> {
        Strands {
            worker: self,
            policy,
        }
    }
}

/// Borrowed view from [`Aligner::strands`]. Pass a byte string or a
/// [`Request`](super::Request) overriding the shared threshold. A miss is
/// `Ok(None)`. Each error affects only that query. Streams consume this
/// view and follow the same limits, ordering and cancellation as [`Aligner`].
pub struct Strands<'a> {
    pub(super) worker: &'a mut Aligner,
    pub(super) policy: StrandPolicy,
}

impl Strands<'_> {
    /// Score one query without allocating a result vector or constructing a path.
    pub fn score(&mut self, query: impl Query, dag: &Dag) -> Slot<StrandScore> {
        let (q, bound) = query.request(self.worker.scoring.bound);
        self.worker
            .first
            .get_mut()
            .unwrap()
            .strand_score(self.policy, q, dag, bound)
    }

    /// Return one winning placement with its original query range.
    pub fn align(&mut self, query: impl Query, dag: &Dag) -> Slot<StrandPlacement> {
        let (q, bound) = query.request(self.worker.scoring.bound);
        self.worker
            .first
            .get_mut()
            .unwrap()
            .strand_align(self.policy, q, dag, bound)
    }

    /// Score a caller-bounded slice in order without traceback.
    pub fn score_batch(&mut self, queries: &[impl Query], dag: &Dag) -> Vec<Slot<StrandScore>> {
        let policy = self.policy;
        self.worker.compute(queries, dag, move |w, q, d, k| {
            w.strand_score(policy, q, d, k)
        })
    }

    /// Align a caller-bounded slice in order, with one owned result per hit.
    pub fn align_batch(&mut self, queries: &[impl Query], dag: &Dag) -> Vec<Slot<StrandPlacement>> {
        let policy = self.policy;
        self.worker.compute(queries, dag, move |w, q, d, k| {
            w.strand_align(policy, q, d, k)
        })
    }

    /// Lazily score whole chunks in input order. No traceback.
    pub fn scores_against<Q: Query>(
        self,
        queries: impl IntoIterator<Item = Q>,
        dag: &Dag,
    ) -> impl Iterator<Item = Slot<StrandScore>> {
        let policy = self.policy;
        self.worker.stream(
            queries,
            dag,
            move |w, q, d, k| w.strand_score(policy, q, d, k),
            |_| usize::MAX,
        )
    }

    /// Lazily return placements in input order, draining each
    /// [window](super::placement_window) before computing the next.
    pub fn alignments_against<Q: Query>(
        self,
        queries: impl IntoIterator<Item = Q>,
        dag: &Dag,
    ) -> impl Iterator<Item = Slot<StrandPlacement>> {
        let policy = self.policy;
        self.worker.stream(
            queries,
            dag,
            move |w, q, d, k| w.strand_align(policy, q, d, k),
            super::placement_window,
        )
    }
}
