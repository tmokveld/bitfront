//! Select the ordinary winner first. Only explicit walk requests enter
//! the second search or allocate any of its storage.
use super::{DEFAULT_RECORDS, Dag, Engine, Evidence, Mode, Query, Solver, Strands};
use crate::graph::{
    OverlapError, StrandError, StrandPlacement, StrandPolicy, WalkResult, alternative::Exclusion,
};

type Slot = Result<WalkResult, StrandError>;

impl Engine {
    fn walks<const EVIDENCE: bool>(
        &mut self,
        policy: StrandPolicy,
        q: &[u8],
        dag: &Dag,
        bound: Option<usize>,
    ) -> Slot {
        let (winner, strands) = if EVIDENCE {
            let (winner, summary) = self.align_evidence(policy, q, dag, bound)?.into_parts();
            (winner, Some(summary))
        } else {
            (self.strand_align(policy, q, dag, bound)?, None)
        };
        let alternative = if let Some(hit) = &winner {
            self.competitor(policy, q, dag, bound, hit)?
        } else {
            None
        };
        Ok(WalkResult::new(
            policy,
            bound.is_some(),
            winner,
            alternative,
            strands,
        ))
    }

    fn competitor(
        &mut self,
        policy: StrandPolicy,
        q: &[u8],
        dag: &Dag,
        bound: Option<usize>,
        hit: &StrandPlacement,
    ) -> Result<Option<StrandPlacement>, StrandError> {
        // Every non-source rank (including sink) has a predecessor.
        // Equality forces a unique source-to-sink path. Free ends on
        // the very same path can still give many different walks.
        if self.mode == Mode::Global && dag.edge_count() == dag.width()
            || matches!(self.mode, Mode::Local { .. }) && hit.score() == 0
        {
            return Ok(None);
        }
        let excluded = Exclusion::new(dag, &hit.oriented.alignment.walk, self.mode)
            .map_err(OverlapError::from)?;
        let mut search = |limit, band| {
            self.reverse
                .select(
                    policy,
                    self.mode,
                    q,
                    |mode, bytes| {
                        Ok(match &self.solver {
                            Solver::One(w) => excluded.solve(w.prices, mode, bytes, limit, band)?,
                            Solver::Two(w) => excluded.solve(w.prices, mode, bytes, limit, band)?,
                        })
                    },
                    |p| p.alignment.score,
                )
                .map(|answer| {
                    answer.map(|(strand, hit)| StrandPlacement::new(strand, q.len(), hit))
                })
        };
        if self.mode == Mode::Global {
            let trial = match &self.solver {
                Solver::One(w) => excluded.trial(w.prices, q.len(), hit.score(), bound),
                Solver::Two(w) => excluded.trial(w.prices, q.len(), hit.score(), bound),
            };
            if let Some((k, band)) = trial {
                // Both orientations must compete under the same limit.
                // Only the caller's own threshold can certify a miss.
                let answer = search(Some(k), Some(band))?;
                if answer.is_some() || bound == Some(k) {
                    return Ok(answer);
                }
            }
        }
        search(bound, None)
    }
}

/// Maximum number of different-walk requests in one delivery group.
/// Allow two full walks per result under the ordinary 2 MiB ID target
/// per worker, at least one request per worker before capping at 512.
/// With W slots and P workers, at most 2W + min(P, W) walk/run payloads
/// can be live, including a competing orientation per active worker.
/// Multiply by the largest payload capacity in bytes. As with
/// [`super::placement_window`], inputs, headers, scratch and results
/// held by the caller are separate.
pub fn alternative_window(dag: &Dag) -> usize {
    let limit = DEFAULT_RECORDS / 2;
    let ids = (2 << 20) / size_of::<usize>();
    let per_worker = (ids / 2 / dag.nodes().len().max(1)).max(1);
    if per_worker >= limit {
        limit
    } else {
        per_worker
            .saturating_mul(rayon::current_num_threads())
            .min(limit)
    }
}

impl<'a> Strands<'a> {
    /// Find the ordinary winner and the best qualifying placement on a
    /// different ordered walk, on **any** requested strand. All empty
    /// walks are equal. Deletions count, insertions and free clips do not.
    /// Uniqueness of a walk does not imply uniqueness of the edits.
    ///
    /// ```
    /// use bitfront::{graph::{StrandPolicy, batch::{Aligner, Mode, Scoring}}, poa::Graph};
    /// let graph = Graph::from_read(b"AA")?;
    /// let mut a = Aligner::new(Scoring { mode: Mode::Infix, ..Default::default() })?;
    /// let result = a.strands(StrandPolicy::Forward).alternatives().align("A", graph.dag())?;
    /// assert_eq!(result.winner().unwrap().oriented.alignment.walk, [1]);
    /// assert_eq!(result.alternative().unwrap().oriented.alignment.walk, [2]);
    /// assert_eq!(result.walks().tied(), Some(true));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn alternatives(self) -> Alternatives<'a> {
        Alternatives(self)
    }
}

impl<'a> Evidence<'a> {
    /// Request the primary's strand evidence and a different walk together.
    /// The ordinary comparison runs once.
    pub fn alternatives(self) -> Alternatives<'a, true> {
        Alternatives(self.0)
    }
}

/// Borrowed view for exact alternate placements. Obtain it via
/// [`Strands::alternatives`] or [`Evidence::alternatives`]. The latter
/// also returns the primary's strand evidence. Per requested orientation,
/// the second search costs O((m + 1)(V + E)) time and O(V(1 + √m))
/// temporary cells for m query bytes and V cuts. No support is collected.
pub struct Alternatives<'a, const EVIDENCE: bool = false>(Strands<'a>);

impl<const EVIDENCE: bool> Alternatives<'_, EVIDENCE> {
    /// Align one read, using its override for both searches.
    pub fn align(&mut self, query: impl Query, dag: &Dag) -> Slot {
        let (q, bound) = query.request(self.0.worker.scoring.bound);
        self.0
            .worker
            .first
            .get_mut()
            .unwrap()
            .walks::<EVIDENCE>(self.0.policy, q, dag, bound)
    }
    /// Align a caller-bounded slice in order. Owns all results at once.
    pub fn align_batch(&mut self, queries: &[impl Query], dag: &Dag) -> Vec<Slot> {
        let p = self.0.policy;
        self.0.worker.compute(queries, dag, move |w, q, d, k| {
            w.walks::<EVIDENCE>(p, q, d, k)
        })
    }
    /// Stream results in order, draining one [`alternative_window`] at a time.
    pub fn alignments_against<Q: Query>(
        self,
        queries: impl IntoIterator<Item = Q>,
        dag: &Dag,
    ) -> impl Iterator<Item = Slot> {
        let p = self.0.policy;
        self.0.worker.stream(
            queries,
            dag,
            move |w, q, d, k| w.walks::<EVIDENCE>(p, q, d, k),
            alternative_window,
        )
    }
}
