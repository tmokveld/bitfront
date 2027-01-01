//! Extra result fields use separate scalar and ordered operations.
use super::{Dag, Engine, Query, Strands};
use crate::graph::{Selection, StrandError, StrandPlacement, StrandPolicy, StrandScore};

type Slot<T> = Result<Selection<T>, StrandError>;

impl Engine {
    fn score_evidence(
        &mut self,
        policy: StrandPolicy,
        query: &[u8],
        dag: &Dag,
        bound: Option<usize>,
    ) -> Slot<StrandScore> {
        self.reverse.selection(
            policy,
            self.mode,
            query,
            |mode, q| self.solver.score(mode, q, dag, bound),
            |&score| score,
            |strand, score| StrandScore { score, strand },
        )
    }

    pub(super) fn align_evidence(
        &mut self,
        policy: StrandPolicy,
        query: &[u8],
        dag: &Dag,
        bound: Option<usize>,
    ) -> Slot<StrandPlacement> {
        self.reverse.selection(
            policy,
            self.mode,
            query,
            |mode, q| self.solver.align(mode, q, dag, bound),
            |p| p.alignment.score,
            |s, p| StrandPlacement::new(s, query.len(), p),
        )
    }
}

impl<'a> Strands<'a> {
    /// Keep the outcomes already computed for the requested orientations.
    /// No additional solve or traceback is performed. A miss has no winner
    /// and still carries the outcomes. A qualifying palindrome ties on
    /// both strands when the complete oriented requests agree.
    ///
    /// ```
    /// use bitfront::{graph::{StrandPolicy, StrandOutcome, batch::Aligner}, poa::Graph};
    /// let g = Graph::from_read(b"ACGT")?;
    /// let mut a = Aligner::new(Default::default())?;
    /// let mut view = a.strands(StrandPolicy::Both).evidence();
    /// let report = view.score("ACGT", g.dag())?;
    /// assert_eq!(report.winner().unwrap().score, 0);
    /// assert_eq!(report.evidence().reverse(), StrandOutcome::Score(0));
    /// assert_eq!(report.evidence().tied(), Some(true));
    /// assert_eq!(report.evidence().margin(), Some(0));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn evidence(self) -> Evidence<'a> {
        Evidence(self)
    }
}

/// A borrowed worker returning [`Selection`] for every successful request.
/// Obtain it with [`Strands::evidence`]. Inputs, ordering, bounds and
/// cancellation follow [`Strands`].
pub struct Evidence<'a>(pub(super) Strands<'a>);

impl Evidence<'_> {
    /// Compare scores without traceback.
    pub fn score(&mut self, query: impl Query, dag: &Dag) -> Slot<StrandScore> {
        let (q, bound) = query.request(self.0.worker.scoring.bound);
        self.0
            .worker
            .first
            .get_mut()
            .unwrap()
            .score_evidence(self.0.policy, q, dag, bound)
    }

    /// Return only the winning placement alongside the strand comparison.
    pub fn align(&mut self, query: impl Query, dag: &Dag) -> Slot<StrandPlacement> {
        let (q, bound) = query.request(self.0.worker.scoring.bound);
        self.0
            .worker
            .first
            .get_mut()
            .unwrap()
            .align_evidence(self.0.policy, q, dag, bound)
    }

    /// Score a caller-bounded slice in order, without traceback.
    pub fn score_batch(&mut self, queries: &[impl Query], dag: &Dag) -> Vec<Slot<StrandScore>> {
        let p = self.0.policy;
        self.0
            .worker
            .compute(queries, dag, move |w, q, d, k| w.score_evidence(p, q, d, k))
    }

    /// Return ordered winners and outcomes for a caller-bounded slice.
    pub fn align_batch(&mut self, queries: &[impl Query], dag: &Dag) -> Vec<Slot<StrandPlacement>> {
        let p = self.0.policy;
        self.0
            .worker
            .compute(queries, dag, move |w, q, d, k| w.align_evidence(p, q, d, k))
    }

    /// Score a stream in bounded chunks. No traceback.
    pub fn scores_against<Q: Query>(
        self,
        queries: impl IntoIterator<Item = Q>,
        dag: &Dag,
    ) -> impl Iterator<Item = Slot<StrandScore>> {
        let p = self.0.policy;
        self.0.worker.stream(
            queries,
            dag,
            move |w, q, d, k| w.score_evidence(p, q, d, k),
            |_| usize::MAX,
        )
    }

    /// Return winners in order within the ordinary [window](super::placement_window).
    pub fn alignments_against<Q: Query>(
        self,
        queries: impl IntoIterator<Item = Q>,
        dag: &Dag,
    ) -> impl Iterator<Item = Slot<StrandPlacement>> {
        let p = self.0.policy;
        self.0.worker.stream(
            queries,
            dag,
            move |w, q, d, k| w.align_evidence(p, q, d, k),
            super::placement_window,
        )
    }
}
