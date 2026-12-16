//! One worker's scratch. Single-pair calls and ordered batches take the same
//! routes, including the distinction between no bound and a bound of MAX.

use super::{Alignment, Error, Location, Scoring};
use crate::{
    affine::{self, Mode},
    alignment, local,
};

// Keep the single-call path allocation-free when the underlying engine is.
#[allow(clippy::large_enum_variant)]
pub(super) enum Engine {
    Unit(alignment::Scratch, Mode, Option<usize>),
    Affine(affine::Aligner, Mode, Option<usize>),
    Local(local::FixedAligner, usize),
    LocalAffine(local::Aligner, usize),
}

impl Engine {
    pub fn new(scoring: Scoring) -> Result<Self, Error> {
        Ok(match scoring {
            Scoring::Levenshtein {
                mode: Mode::EndsFree { .. },
                ..
            } => return Err(Error::InvalidMode),
            Scoring::Levenshtein { mode, max_distance } => {
                Self::Unit(alignment::Scratch::reusable(), mode, max_distance)
            }
            Scoring::Affine {
                mode,
                mismatch,
                gap,
                second_gap,
                max_score,
            } => {
                let a = match second_gap {
                    Some(second) => affine::Aligner::two_piece(mismatch, gap, second)?,
                    None => affine::Aligner::new(mismatch, gap.open, gap.extend)?,
                };
                Self::Affine(a, mode, max_score)
            }
            Scoring::Local { min_score } => Self::Local(local::FixedAligner::reusable(), min_score),
            Scoring::LocalAffine {
                reward,
                mismatch,
                gap,
                second_gap,
                min_score,
            } => {
                let a = match second_gap {
                    Some(second) => local::Aligner::two_piece(reward, mismatch, gap, second)?,
                    None => local::Aligner::new(reward, mismatch, gap.open, gap.extend)?,
                };
                Self::LocalAffine(a, min_score)
            }
        })
    }

    pub fn score(&mut self, q: &[u8], t: &[u8]) -> Result<Option<usize>, Error> {
        Ok(match self {
            Self::Unit(_, mode, limit) => {
                let k = limit.unwrap_or(usize::MAX);
                match mode {
                    Mode::Global if limit.is_none() => Some(crate::distance(q, t)?),
                    Mode::Global => crate::distance_at_most(q, t, k)?,
                    Mode::Prefix => crate::prefix_distance_at_most(q, t, k)?,
                    Mode::Suffix => crate::suffix_distance_at_most(q, t, k)?,
                    Mode::Infix => crate::infix_distance_at_most(q, t, k)?,
                    Mode::EndsFree { .. } => unreachable!(),
                }
            }
            Self::Affine(a, mode, limit) => match limit {
                Some(k) => a.score_at_most(q, t, *mode, *k)?,
                None => Some(a.score(q, t, *mode)?),
            },
            Self::Local(a, min) => a.score_at_least(q, t, *min)?,
            Self::LocalAffine(a, min) => a.score_at_least(q, t, *min)?,
        })
    }

    pub fn locate(&mut self, q: &[u8], t: &[u8]) -> Result<Option<Location>, Error> {
        Ok(match self {
            Self::Unit(_, Mode::Global, _) => self.score(q, t)?.map(|score| Location {
                score,
                query: 0..q.len(),
                target: 0..t.len(),
            }),
            Self::Unit(_, mode, limit) => {
                let locate = match mode {
                    Mode::Prefix => crate::prefix_locate_at_most,
                    Mode::Suffix => crate::suffix_locate_at_most,
                    Mode::Infix => crate::infix_locate_at_most,
                    _ => unreachable!(),
                };
                locate(q, t, limit.unwrap_or(usize::MAX))?.map(|h| Location {
                    score: h.score,
                    query: 0..q.len(),
                    target: h.target,
                })
            }
            Self::Affine(a, mode, limit) => match limit {
                Some(k) => a.locate_at_most(q, t, *mode, *k)?,
                None => Some(a.locate(q, t, *mode)?),
            }
            .map(|h| Location {
                score: h.score,
                query: h.query,
                target: h.target,
            }),
            Self::Local(a, min) => a.locate_at_least(q, t, *min)?.map(|h| Location {
                score: h.score,
                query: h.query,
                target: h.target,
            }),
            Self::LocalAffine(a, min) => a.locate_at_least(q, t, *min)?.map(|h| Location {
                score: h.score,
                query: h.query,
                target: h.target,
            }),
        })
    }

    pub fn align(&mut self, q: &[u8], t: &[u8]) -> Result<Option<Alignment>, Error> {
        Ok(match self {
            Self::Unit(scratch, mode, limit) => {
                let align = match mode {
                    Mode::Global => alignment::search::<false, false>,
                    Mode::Prefix => alignment::search::<true, false>,
                    Mode::Suffix => alignment::search::<true, true>,
                    Mode::Infix => alignment::infix_path,
                    Mode::EndsFree { .. } => unreachable!(),
                };
                align(q, t, *limit, scratch)?.map(|h| Alignment {
                    score: h.score,
                    query: 0..q.len(),
                    target: h.target,
                    runs: h.runs,
                })
            }
            Self::Affine(a, mode, limit) => match limit {
                Some(k) => a.align_at_most(q, t, *mode, *k)?,
                None => Some(a.align(q, t, *mode)?),
            }
            .map(|h| Alignment {
                score: h.score,
                query: h.query,
                target: h.target,
                runs: h.runs,
            }),
            Self::Local(a, min) => a.align_at_least(q, t, *min)?.map(|h| Alignment {
                score: h.score,
                query: h.query,
                target: h.target,
                runs: h.runs,
            }),
            Self::LocalAffine(a, min) => a.align_at_least(q, t, *min)?.map(|h| Alignment {
                score: h.score,
                query: h.query,
                target: h.target,
                runs: h.runs,
            }),
        })
    }
}
