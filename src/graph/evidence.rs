//! Results of an explicit strand comparison, including double misses.

use super::{OverlapError, Strand, StrandError, StrandPolicy, batch::Mode, strand::Reverse};

/// The outcome for one orientation under the original inclusive threshold.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StrandOutcome {
    /// This orientation was outside the requested policy.
    NotRequested,
    /// No score qualified. The exact optimum is unavailable.
    Miss,
    /// An exact qualifying minimum cost or maximum local similarity.
    Score(usize),
}

/// Scores observed while selecting one winner. Use
/// [`batch::Strands::evidence`](super::batch::Strands::evidence) to request them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StrandEvidence {
    forward: StrandOutcome,
    reverse: StrandOutcome,
    selected: Option<Strand>,
}

impl StrandEvidence {
    /// Which query orientations were considered, even on a double miss.
    pub fn policy(self) -> StrandPolicy {
        match (self.forward, self.reverse) {
            (StrandOutcome::NotRequested, _) => StrandPolicy::Reverse,
            (_, StrandOutcome::NotRequested) => StrandPolicy::Forward,
            _ => StrandPolicy::Both,
        }
    }

    /// Outcome on the original read.
    pub fn forward(self) -> StrandOutcome {
        self.forward
    }

    /// Outcome on the reverse complement.
    pub fn reverse(self) -> StrandOutcome {
        self.reverse
    }

    /// The strand and score these outcomes selected, including the forward tie rule.
    pub fn winner(self) -> Option<super::StrandScore> {
        let strand = self.selected?;
        let outcome = match strand {
            Strand::Forward => self.forward,
            Strand::Reverse => self.reverse,
        };
        let StrandOutcome::Score(score) = outcome else {
            unreachable!("selected exact score")
        };
        Some(super::StrandScore { strand, score })
    }

    /// Whether both strands attained the winning score. A hit beats a
    /// miss strictly. With just one requested strand or no winner, there
    /// is no comparison.
    pub fn tied(self) -> Option<bool> {
        use StrandOutcome::{Miss, Score};
        match (self.forward, self.reverse) {
            (Score(f), Score(r)) => Some(f == r),
            (Miss, Score(_)) | (Score(_), Miss) => Some(false),
            _ => None,
        }
    }

    /// Losing cost minus winning cost, or winning similarity minus losing
    /// similarity. Only two exact scores give a margin.
    pub fn margin(self) -> Option<usize> {
        use StrandOutcome::Score;
        match (self.forward, self.reverse) {
            (Score(f), Score(r)) => Some(f.abs_diff(r)),
            _ => None,
        }
    }
}

/// The ordinary winner and both orientation outcomes. A miss still
/// returns this value, with no [winner](Self::winner).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Selection<T> {
    winner: Option<T>,
    evidence: StrandEvidence,
}

impl<T> Selection<T> {
    /// The canonical qualifying score or placement, if any.
    pub fn winner(&self) -> Option<&T> {
        self.winner.as_ref()
    }

    /// Orientation outcomes, tie status and exact margin when available.
    pub fn evidence(&self) -> StrandEvidence {
        self.evidence
    }

    /// Take ownership of the winner and its strand evidence.
    pub fn into_parts(self) -> (Option<T>, StrandEvidence) {
        (self.winner, self.evidence)
    }
}

impl Reverse {
    // Observe the ordinary selector's calls only in this specialization.
    // Both visits forward first. The sole successful one-call shortcut
    // on Both is an equal oriented request, including overlap allowances.
    pub(super) fn selection<T, U>(
        &mut self,
        policy: StrandPolicy,
        mode: Mode,
        query: &[u8],
        mut solve: impl FnMut(Mode, &[u8]) -> Result<Option<T>, OverlapError>,
        value: fn(&T) -> usize,
        finish: impl FnOnce(Strand, T) -> U,
    ) -> Result<Selection<U>, StrandError> {
        use StrandOutcome::{Miss, NotRequested, Score};
        let mut forward = NotRequested;
        let mut reverse = NotRequested;
        let winner = self.select(
            policy,
            mode,
            query,
            |m, q| {
                let answer = solve(m, q)?;
                let outcome = answer.as_ref().map_or(Miss, |v| Score(value(v)));
                if policy == StrandPolicy::Reverse || forward != NotRequested {
                    reverse = outcome;
                } else {
                    forward = outcome;
                }
                Ok(answer)
            },
            value,
        )?;
        if policy == StrandPolicy::Both && reverse == NotRequested {
            reverse = forward;
        }
        let selected = winner.as_ref().map(|(s, _)| *s);
        Ok(Selection {
            winner: winner.map(|(s, v)| finish(s, v)),
            evidence: StrandEvidence {
                forward,
                reverse,
                selected,
            },
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::{FreeEnds, StrandPolicy::*};

    #[test]
    fn observe_only_the_existing_calls() {
        let asymmetric = Mode::Overlap(FreeEnds {
            query_suffix: 1,
            ..Default::default()
        });
        for (policy, mode, q, expected) in [
            (Forward, Mode::Global, "U", 1),
            (Reverse, Mode::Global, "AT", 1),
            (Both, Mode::Global, "AT", 1),
            (Both, Mode::Global, "AG", 2),
            (Both, Mode::Infix, "", 1),
            (Both, asymmetric, "AT", 2),
        ] {
            for answer in [None, Some(0), Some(usize::MAX)] {
                let mut calls = 0;
                let s = super::Reverse::default()
                    .selection(
                        policy,
                        mode,
                        q.as_bytes(),
                        |_, _| {
                            calls += 1;
                            Ok(answer)
                        },
                        |&v| v,
                        |strand, _| strand,
                    )
                    .unwrap();
                assert_eq!(calls, expected);
                assert_eq!(s.evidence().policy(), policy);
                assert_eq!(
                    s.evidence().tied(),
                    (policy == Both && answer.is_some()).then_some(true)
                );
                assert_eq!(
                    s.winner().copied(),
                    answer.map(|_| if policy == Reverse {
                        Strand::Reverse
                    } else {
                        Strand::Forward
                    })
                );
            }
        }
    }
}
