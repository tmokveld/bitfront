//! The best qualifying placement after excluding the entire winning walk.
use super::{StrandEvidence, StrandPlacement, StrandPolicy, StrandScore};

/// Outcome of an explicit search for a different charged walk.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WalkOutcome {
    /// There was no qualifying primary placement.
    NoHit,
    /// No different walk qualified under the same inclusive threshold.
    Miss,
    /// An unbounded search proved there is no other legal walk.
    /// Local competitors must have strictly positive similarity.
    Absent,
    /// Exact objective and orientation of the best different walk.
    Hit(StrandScore),
}

/// Summary of a comparison by ordered, charged byte IDs. Insertions,
/// cuts, free flanks, history and strand do not distinguish walks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WalkEvidence {
    policy: StrandPolicy,
    winner: Option<StrandScore>,
    outcome: WalkOutcome,
}

impl WalkEvidence {
    /// Orientations considered for both the primary and its competitor.
    pub fn policy(self) -> StrandPolicy {
        self.policy
    }
    /// Ordinary winner, or none if neither orientation qualified.
    pub fn winner(self) -> Option<StrandScore> {
        self.winner
    }
    /// Best different walk, or the reason no such placement is reported.
    pub fn outcome(self) -> WalkOutcome {
        self.outcome
    }
    /// Whether a different walk tied the winner. An equal score would
    /// pass the same bound, so a miss rules out a tie. No winner gives
    /// no comparison.
    pub fn tied(self) -> Option<bool> {
        let winner = self.winner?;
        Some(matches!(self.outcome,WalkOutcome::Hit(other) if winner.score==other.score))
    }
    /// Increase in cost or loss in local similarity. Only defined for two hits.
    pub fn margin(self) -> Option<usize> {
        match self.outcome {
            WalkOutcome::Hit(other) => Some(self.winner?.score.abs_diff(other.score)),
            _ => None,
        }
    }
}

/// An ordinary winner, the best qualifying different walk and the
/// comparisons explicitly requested. See
/// [`batch::Strands::alternatives`](super::batch::Strands::alternatives).
#[derive(Debug, PartialEq, Eq)]
pub struct WalkResult {
    winner: Option<StrandPlacement>,
    alternative: Option<StrandPlacement>,
    walks: WalkEvidence,
    strands: Option<StrandEvidence>,
}

impl WalkResult {
    pub(super) fn new(
        policy: StrandPolicy,
        bounded: bool,
        winner: Option<StrandPlacement>,
        alternative: Option<StrandPlacement>,
        strands: Option<StrandEvidence>,
    ) -> Self {
        let summary = |p: &StrandPlacement| StrandScore {
            strand: p.strand,
            score: p.score(),
        };
        let outcome = match (&winner, &alternative) {
            (None, _) => WalkOutcome::NoHit,
            (_, Some(alt)) => WalkOutcome::Hit(summary(alt)),
            _ if bounded => WalkOutcome::Miss,
            _ => WalkOutcome::Absent,
        };
        let walks = WalkEvidence {
            policy,
            winner: winner.as_ref().map(summary),
            outcome,
        };
        Self {
            winner,
            alternative,
            walks,
            strands,
        }
    }

    /// The unmodified canonical winner.
    pub fn winner(&self) -> Option<&StrandPlacement> {
        self.winner.as_ref()
    }
    /// Best qualifying placement consuming a different ordered list of
    /// stable IDs, including deletions. Use [`Self::walks`] for the status.
    pub fn alternative(&self) -> Option<&StrandPlacement> {
        self.alternative.as_ref()
    }
    /// Different-walk status, tie and margin.
    pub fn walks(&self) -> WalkEvidence {
        self.walks
    }
    /// The primary's orientation comparison, only if requested with
    /// [`batch::Strands::evidence`](super::batch::Strands::evidence).
    pub fn strands(&self) -> Option<StrandEvidence> {
        self.strands
    }
    /// Take both placements and their comparison summaries.
    pub fn into_parts(
        self,
    ) -> (
        Option<StrandPlacement>,
        Option<StrandPlacement>,
        WalkEvidence,
        Option<StrandEvidence>,
    ) {
        (self.winner, self.alternative, self.walks, self.strands)
    }
}
