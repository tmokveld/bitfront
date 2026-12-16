//! All pairwise operations use the native scoring and traceback entry points.
//! A worker reuses its affine scratch across the targets in its Rayon job.

use crate::results::{Location, Trace};
use crate::{Error, OK, Result, Status, flag, word};
use bitfront::affine::{self, Gap, Mode};
use bitfront::batch::{self, Aligner, Scoring};
use bitfront::local;
use rayon::prelude::*;

#[repr(C)]
#[derive(Clone, Copy)]
pub(crate) struct Options {
    pub struct_size: u32,
    pub mode: u32,
    pub scoring: u32,
    pub has_cutoff: u32,
    pub cutoff: u64,
    pub reward: u64,
    pub mismatch: u64,
    pub gap_open: u64,
    pub gap_extend: u64,
    pub second_gap_open: u64,
    pub second_gap_extend: u64,
    pub query_prefix: usize,
    pub query_suffix: usize,
    pub target_prefix: usize,
    pub target_suffix: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            struct_size: size_of::<Self>() as u32,
            mode: 0,
            scoring: 0,
            has_cutoff: 0,
            cutoff: 0,
            reward: 2,
            mismatch: 1,
            gap_open: 0,
            gap_extend: 2,
            second_gap_open: 0,
            second_gap_extend: 1,
            query_prefix: 0,
            query_suffix: 0,
            target_prefix: 0,
            target_suffix: 0,
        }
    }
}

#[repr(C)]
pub(crate) struct ScoreResult {
    pub score: u64,
    pub status: Status,
    pub(super) reserved: u32,
}

impl From<Option<usize>> for ScoreResult {
    fn from(hit: Option<usize>) -> Self {
        Self {
            score: hit.unwrap_or_default() as u64,
            status: if hit.is_some() {
                OK
            } else {
                Error::Miss as Status
            },
            reserved: 0,
        }
    }
}

pub(crate) struct Plan(Aligner);

impl Options {
    pub fn plan(&self) -> Result<Plan> {
        let cutoff = if flag(self.has_cutoff)? {
            Some(word(self.cutoff)?)
        } else {
            None
        };
        let mode = match self.mode {
            0 => Some(Mode::Global),
            1 => Some(Mode::Prefix),
            2 => Some(Mode::Suffix),
            3 => Some(Mode::Infix),
            4 => None, // Local similarity
            5 => Some(Mode::EndsFree {
                query_prefix: self.query_prefix,
                query_suffix: self.query_suffix,
                target_prefix: self.target_prefix,
                target_suffix: self.target_suffix,
            }),
            _ => return Err(Error::Options),
        };
        let scoring = match self.scoring {
            0 => match mode {
                Some(mode) => Scoring::Levenshtein {
                    mode,
                    max_distance: cutoff,
                },
                None => Scoring::Local {
                    min_score: cutoff.unwrap_or(0),
                },
            },
            1 | 2 => {
                let mismatch = word(self.mismatch)?;
                let gap = Gap {
                    open: word(self.gap_open)?,
                    extend: word(self.gap_extend)?,
                };
                let second_gap = if self.scoring == 2 {
                    Some(Gap {
                        open: word(self.second_gap_open)?,
                        extend: word(self.second_gap_extend)?,
                    })
                } else {
                    None
                };
                match mode {
                    Some(mode) => Scoring::Affine {
                        mode,
                        mismatch,
                        gap,
                        second_gap,
                        max_score: cutoff,
                    },
                    None => Scoring::LocalAffine {
                        reward: word(self.reward)?,
                        mismatch,
                        gap,
                        second_gap,
                        min_score: cutoff.unwrap_or(0),
                    },
                }
            }
            _ => return Err(Error::Options),
        };
        Ok(Plan(Aligner::new(scoring)?))
    }
}

impl Plan {
    pub fn score(&mut self, q: &[u8], t: &[u8]) -> Result<Option<usize>> {
        Ok(self.0.score(q, t)?)
    }

    pub fn locate(&mut self, q: &[u8], t: &[u8]) -> Result<Option<Location>> {
        Ok(self
            .0
            .locate(q, t)?
            .map(|h| Location::new(h.score, h.query, h.target)))
    }

    pub fn align(&mut self, q: &[u8], t: &[u8]) -> Result<Option<Trace>> {
        Ok(self.0.align(q, t)?.map(|h| Trace {
            location: Location::new(h.score, h.query, h.target),
            runs: h.runs,
        }))
    }
}

type Operation<T> = fn(&mut Plan, &[u8], &[u8]) -> Result<Option<T>>;

pub(crate) fn batch<'a, T: Send + 'a>(
    query: &'a [u8],
    targets: &'a [&[u8]],
    options: Options,
    compute: Operation<T>,
) -> Result<impl IndexedParallelIterator<Item = Result<Option<T>>> + 'a> {
    if targets.is_empty() {
        options.plan()?; // No worker will validate the configuration.
    }
    Ok(targets.par_iter().map_init(
        move || options.plan(),
        move |plan, target| compute(plan.as_mut().map_err(|e| *e)?, query, target),
    ))
}

impl From<bitfront::Error> for Error {
    fn from(_: bitfront::Error) -> Self {
        Self::Overflow
    }
}

impl From<batch::Error> for Error {
    fn from(error: batch::Error) -> Self {
        match error {
            batch::Error::InvalidMode
            | batch::Error::Affine(
                affine::Error::InvalidPenalties | affine::Error::InvalidFreeEnds,
            )
            | batch::Error::Local(local::AffineError::InvalidScoring) => Self::Options,
            batch::Error::Unit(_)
            | batch::Error::Affine(affine::Error::InputTooLong | affine::Error::ScoreOverflow)
            | batch::Error::Local(
                local::AffineError::InputTooLong | local::AffineError::ScoreOverflow,
            ) => Self::Overflow,
        }
    }
}
