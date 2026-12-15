use crate::{Error, Result, flag, word};
use bitfront::search::{self, Alphabet, Mode, Options};

pub(crate) type Searcher = search::Searcher<'static>;

#[repr(C)]
#[derive(Clone, Copy)]
pub(crate) struct SearchOptions {
    pub struct_size: u32,
    pub alphabet: u32,
    pub mode: u32,
    pub strands: u32,
    pub ignore_case: u32,
    pub max_n_frac: f32,
    pub max_distance: u64,
}

impl Default for SearchOptions {
    fn default() -> Self {
        Self {
            struct_size: size_of::<Self>() as u32,
            alphabet: 0,
            mode: 0,
            strands: 0,
            ignore_case: 0,
            max_n_frac: 0.2,
            max_distance: 0,
        }
    }
}

impl SearchOptions {
    pub fn compile(self, patterns: &[&[u8]]) -> Result<Searcher> {
        let alphabet = match self.alphabet {
            0 => Alphabet::Iupac,
            1 => Alphabet::Dna,
            2 => Alphabet::Literal,
            _ => return Err(Error::Options),
        };
        let options = Options {
            alphabet,
            mode: match self.mode {
                0 => Mode::Minima,
                1 => Mode::Best,
                2 => Mode::All,
                3 => Mode::Alignments,
                _ => return Err(Error::Options),
            },
            reverse_complement: match self.strands {
                0 => alphabet != Alphabet::Literal,
                1 => false,
                2 => true,
                _ => return Err(Error::Options),
            },
            ignore_case: flag(self.ignore_case)?,
            max_n_frac: self.max_n_frac,
            overhang: None,
        };
        let panel = search::Searcher::new(patterns, word(self.max_distance)?, options)?;
        Ok(panel.into_owned())
    }
}

impl From<search::Error> for Error {
    fn from(error: search::Error) -> Self {
        use search::Error::*;
        match error {
            Alignment(_) => Self::Overflow,
            InvalidMaxNFrac | InvalidOverhangCost => Self::Options,
            EmptyPanel
            | InvalidCutoff { .. }
            | InvalidPattern { .. }
            | InvalidReverseComplement { .. } => Self::Pattern,
        }
    }
}
