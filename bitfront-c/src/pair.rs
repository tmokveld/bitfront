//! All pairwise operations use the native scoring and traceback entry points.
//! A worker reuses its affine scratch across the targets in its Rayon job.

use crate::results::{Location, Trace};
use crate::{Error, OK, Result, Status, flag, word};
use bitfront::affine::{self, Gap, Mode};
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

// Keep the scratch object on the worker's stack, not in another Box per job.
#[allow(clippy::large_enum_variant)]
enum Engine {
    Global,
    Prefix,
    Suffix,
    Infix,
    Local,
    Affine(affine::Aligner, Mode),
    LocalAffine(local::Aligner),
}

pub(crate) struct Plan {
    engine: Engine,
    cutoff: Option<usize>,
}

enum Objective {
    Cost(Mode),
    Local,
}

impl Options {
    pub fn plan(&self) -> Result<Plan> {
        let cutoff = if flag(self.has_cutoff)? {
            Some(word(self.cutoff)?)
        } else {
            None
        };
        let objective = match self.mode {
            0 => Objective::Cost(Mode::Global),
            1 => Objective::Cost(Mode::Prefix),
            2 => Objective::Cost(Mode::Suffix),
            3 => Objective::Cost(Mode::Infix),
            4 => Objective::Local,
            5 => Objective::Cost(Mode::EndsFree {
                query_prefix: self.query_prefix,
                query_suffix: self.query_suffix,
                target_prefix: self.target_prefix,
                target_suffix: self.target_suffix,
            }),
            _ => return Err(Error::Options),
        };
        let engine = match (self.scoring, objective) {
            (0, Objective::Cost(Mode::Global)) => Engine::Global,
            (0, Objective::Cost(Mode::Prefix)) => Engine::Prefix,
            (0, Objective::Cost(Mode::Suffix)) => Engine::Suffix,
            (0, Objective::Cost(Mode::Infix)) => Engine::Infix,
            (0, Objective::Local) => Engine::Local,
            (1 | 2, objective) => self.affine(objective)?,
            _ => return Err(Error::Options),
        };
        Ok(Plan { engine, cutoff })
    }

    fn affine(&self, objective: Objective) -> Result<Engine> {
        let mismatch = word(self.mismatch)?;
        let gap = Gap {
            open: word(self.gap_open)?,
            extend: word(self.gap_extend)?,
        };
        let second = if self.scoring == 2 {
            Some(Gap {
                open: word(self.second_gap_open)?,
                extend: word(self.second_gap_extend)?,
            })
        } else {
            None
        };
        match objective {
            Objective::Cost(mode) => {
                let aligner = match second {
                    Some(other) => affine::Aligner::two_piece(mismatch, gap, other)?,
                    None => affine::Aligner::new(mismatch, gap.open, gap.extend)?,
                };
                Ok(Engine::Affine(aligner, mode))
            }
            Objective::Local => {
                let reward = word(self.reward)?;
                Ok(Engine::LocalAffine(match second {
                    Some(other) => local::Aligner::two_piece(reward, mismatch, gap, other)?,
                    None => local::Aligner::new(reward, mismatch, gap.open, gap.extend)?,
                }))
            }
        }
    }
}

impl Plan {
    pub fn score(&mut self, q: &[u8], t: &[u8]) -> Result<Option<usize>> {
        let k = self.cutoff.unwrap_or(usize::MAX);
        let minimum = self.cutoff.unwrap_or(0);
        Ok(match &mut self.engine {
            Engine::Global => match self.cutoff {
                Some(k) => bitfront::distance_at_most(q, t, k)?,
                None => Some(bitfront::distance(q, t)?),
            },
            Engine::Prefix => bitfront::prefix_distance_at_most(q, t, k)?,
            Engine::Suffix => bitfront::suffix_distance_at_most(q, t, k)?,
            Engine::Infix => bitfront::infix_distance_at_most(q, t, k)?,
            Engine::Local => local::score_at_least(q, t, minimum)?,
            Engine::LocalAffine(a) => a.score_at_least(q, t, minimum)?,
            // An unbounded affine score exceeding usize is OVERFLOW, not MISS.
            Engine::Affine(a, mode) => match self.cutoff {
                Some(k) => a.score_at_most(q, t, *mode, k)?,
                None => Some(a.score(q, t, *mode)?),
            },
        })
    }

    pub fn locate(&mut self, q: &[u8], t: &[u8]) -> Result<Option<Location>> {
        let k = self.cutoff.unwrap_or(usize::MAX);
        let minimum = self.cutoff.unwrap_or(0);
        let unit = |h: bitfront::Location| Location::new(h.score, 0..q.len(), h.target);
        Ok(match &mut self.engine {
            Engine::Global => self
                .score(q, t)?
                .map(|s| Location::new(s, 0..q.len(), 0..t.len())),
            Engine::Prefix => bitfront::prefix_locate_at_most(q, t, k)?.map(unit),
            Engine::Suffix => bitfront::suffix_locate_at_most(q, t, k)?.map(unit),
            Engine::Infix => bitfront::infix_locate_at_most(q, t, k)?.map(unit),
            Engine::Local => local::locate_at_least(q, t, minimum)?
                .map(|h| Location::new(h.score, h.query, h.target)),
            Engine::LocalAffine(a) => a
                .locate_at_least(q, t, minimum)?
                .map(|h| Location::new(h.score, h.query, h.target)),
            Engine::Affine(a, mode) => match self.cutoff {
                Some(k) => a.locate_at_most(q, t, *mode, k)?,
                None => Some(a.locate(q, t, *mode)?),
            }
            .map(|h| Location::new(h.score, h.query, h.target)),
        })
    }

    pub fn align(&mut self, q: &[u8], t: &[u8]) -> Result<Option<Trace>> {
        let k = self.cutoff.unwrap_or(usize::MAX);
        let minimum = self.cutoff.unwrap_or(0);
        let path = |score, query, target, runs| Trace {
            location: Location::new(score, query, target),
            runs,
        };
        let unit = |h: bitfront::Alignment| path(h.score, 0..q.len(), h.target, h.runs);
        Ok(match &mut self.engine {
            Engine::Global => bitfront::align_at_most(q, t, k)?.map(unit),
            Engine::Prefix => bitfront::prefix_align_at_most(q, t, k)?.map(unit),
            Engine::Suffix => bitfront::suffix_align_at_most(q, t, k)?.map(unit),
            Engine::Infix => bitfront::infix_align_at_most(q, t, k)?.map(unit),
            Engine::Local => local::align_at_least(q, t, minimum)?
                .map(|h| path(h.score, h.query, h.target, h.runs)),
            Engine::LocalAffine(a) => a
                .align_at_least(q, t, minimum)?
                .map(|h| path(h.score, h.query, h.target, h.runs)),
            Engine::Affine(a, mode) => match self.cutoff {
                Some(k) => a.align_at_most(q, t, *mode, k)?,
                None => Some(a.align(q, t, *mode)?),
            }
            .map(|h| path(h.score, h.query, h.target, h.runs)),
        })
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

impl From<affine::Error> for Error {
    fn from(error: affine::Error) -> Self {
        match error {
            affine::Error::InvalidPenalties | affine::Error::InvalidFreeEnds => Self::Options,
            affine::Error::InputTooLong | affine::Error::ScoreOverflow => Self::Overflow,
        }
    }
}

impl From<local::AffineError> for Error {
    fn from(error: local::AffineError) -> Self {
        match error {
            local::AffineError::InvalidScoring => Self::Options,
            local::AffineError::InputTooLong | local::AffineError::ScoreOverflow => Self::Overflow,
        }
    }
}
