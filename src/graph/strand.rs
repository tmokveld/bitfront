//! Compare complete oriented requests. Only the query changes direction.

use super::{Error, OverlapError, Placement, Strand, batch::Mode, io};
use std::{borrow::Cow, fmt, ops::Range};

/// Query orientations to consider on a fixed, forward graph.
/// See [`batch::Aligner::strands`](super::batch::Aligner::strands).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum StrandPolicy {
    /// Compare the supplied bytes literally, with no alphabet restriction.
    #[default]
    Forward,
    /// Compare the case-preserving DNA reverse complement, even for a palindrome.
    Reverse,
    /// Compare both. A tie on cost or similarity always goes to forward.
    Both,
}

/// Winning objective and actual orientation, without a walk or traceback.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StrandScore {
    /// Minimum cost or maximum local similarity.
    pub score: usize,
    /// Orientation of the query relative to the forward graph.
    pub strand: Strand,
}

/// One canonical placement. [`Self::query`] indexes the original read.
/// The ordinary [`Placement`] indexes the oriented read, so its existing
/// replay contract holds even for clipped reverse hits.
#[derive(Debug, PartialEq, Eq)]
pub struct StrandPlacement {
    /// Orientation of the query relative to the forward graph.
    pub strand: Strand,
    /// Half-open interval in the **original** query, including for empty hits.
    pub query: Range<usize>,
    /// Unmodified solver result. Its query range indexes the reverse
    /// complement for a reverse hit. Cuts, walk and runs follow the graph.
    pub oriented: Placement,
}

impl From<Placement> for StrandPlacement {
    fn from(oriented: Placement) -> Self {
        Self {
            strand: Strand::Forward,
            query: oriented.alignment.query.clone(),
            oriented,
        }
    }
}

impl StrandPlacement {
    pub(super) fn new(strand: Strand, len: usize, oriented: Placement) -> Self {
        Self {
            strand,
            query: strand.original(len, oriented.alignment.query.clone()),
            oriented,
        }
    }

    /// Minimum cost or maximum local similarity.
    pub fn score(&self) -> usize {
        self.oriented.alignment.score
    }

    /// Format the charged edits in forward graph order.
    pub fn cigar(&self, format: crate::CigarFormat) -> crate::Cigar<'_> {
        self.oriented.cigar(format)
    }

    /// Recover the query bytes consumed by the edits from the full original read.
    /// Borrows a forward slice or copies and reverse-complements a reverse slice.
    /// Checks both ranges and the reverse alphabet, including clipped bytes.
    /// Use [`io::Target::replay_stranded`] to also check graph transitions and edits.
    pub fn oriented_slice<'a>(&self, original: &'a [u8]) -> Result<Cow<'a, [u8]>, io::Error> {
        let slice = self.checked_slice(original)?;
        match self.strand {
            Strand::Forward => Ok(Cow::Borrowed(slice)),
            Strand::Reverse => {
                let mut bytes = Vec::new();
                bytes.try_reserve_exact(slice.len())?;
                bytes.extend(slice.iter().rev().map(|&b| complement(b)));
                Ok(Cow::Owned(bytes))
            }
        }
    }

    pub(super) fn checked_slice<'a>(&self, original: &'a [u8]) -> Result<&'a [u8], io::Error> {
        let slice = original
            .get(self.query.clone())
            .ok_or(io::Error::Alignment("invalid query range"))?;
        if self.strand.original(original.len(), self.query.clone()) != self.oriented.alignment.query
        {
            return Err(io::Error::Alignment(
                "original and oriented query ranges disagree",
            ));
        }
        if self.strand == Strand::Reverse && original.iter().any(|&b| complement(b) == 0) {
            return Err(io::Error::Alignment(
                "reverse query requires DNA IUPAC bytes (no U)",
            ));
        }
        Ok(slice)
    }
}

/// A query could not be evaluated on all requested strands.
/// Threshold misses are `Ok(None)` and carry no strand.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StrandError {
    /// Reverse and both require DNA IUPAC letters. Case is significant.
    InvalidDna {
        /// Zero-based byte offset in the original input.
        index: usize,
        /// First invalid byte.
        byte: u8,
    },
    /// The underlying alignment failed, including invalid overlap allowances.
    Alignment(OverlapError),
}

impl From<OverlapError> for StrandError {
    fn from(error: OverlapError) -> Self {
        Self::Alignment(error)
    }
}

impl fmt::Display for StrandError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDna { index, byte } => write!(
                f,
                "invalid DNA byte 0x{byte:02X} at query offset {index} (expected IUPAC DNA, no U)"
            ),
            Self::Alignment(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for StrandError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::InvalidDna { .. } => None,
            Self::Alignment(e) => Some(e),
        }
    }
}

// Search accepts U and produces capitals. Restrict its table to DNA
// and preserve the case of each byte. Zero is never a legal complement.
pub(super) fn complement(byte: u8) -> u8 {
    // Keep the ASCII letters together in one aligned 64-byte block.
    // Otherwise unrelated additions to read-only data can split them.
    #[repr(align(64))]
    struct Table([u8; 256]);
    static DNA: Table = {
        let mut table = [0; 256];
        let mut b = b'A';
        while b <= b'Z' {
            if b != b'U'
                && let Some(c) = crate::search::complement(b)
            {
                table[b as usize] = c;
                table[b.to_ascii_lowercase() as usize] = c.to_ascii_lowercase();
            }
            b += 1;
        }
        Table(table)
    };
    DNA.0[byte as usize]
}

fn reverse_mode(mode: Mode) -> Mode {
    match mode {
        Mode::Overlap(mut free) => {
            std::mem::swap(&mut free.query_prefix, &mut free.query_suffix);
            Mode::Overlap(free)
        }
        _ => mode,
    }
}

#[derive(Default)]
pub(super) struct Reverse(Vec<u8>);

impl Reverse {
    // One retained read per worker up to 64 KiB. Drop larger outliers
    // before the next call, including on validation and solver errors.
    pub(super) fn select<T>(
        &mut self,
        policy: StrandPolicy,
        mode: Mode,
        query: &[u8],
        mut solve: impl FnMut(Mode, &[u8]) -> Result<Option<T>, OverlapError>,
        value: fn(&T) -> usize,
    ) -> Result<Option<(Strand, T)>, StrandError> {
        if policy == StrandPolicy::Forward {
            return Ok(solve(mode, query)?.map(|v| (Strand::Forward, v)));
        }
        let mut spill = Vec::new();
        let rc = if query.len() <= 64 * 1024 {
            &mut self.0
        } else {
            &mut spill
        };
        rc.clear();
        rc.try_reserve_exact(query.len())
            .map_err(|_| OverlapError::Alignment(Error::InputTooLong))?;
        // Fill in solver order without a branch per byte. Zero marks an
        // invalid byte. Only the error path needs its first input offset.
        rc.extend(query.iter().rev().map(|&b| complement(b)));
        if rc.contains(&0) {
            let index = rc.iter().rev().position(|&b| b == 0).unwrap();
            return Err(StrandError::InvalidDna {
                index,
                byte: query[index],
            });
        }
        let reverse = reverse_mode(mode);
        if policy == StrandPolicy::Reverse {
            return Ok(solve(reverse, rc)?.map(|v| (Strand::Reverse, v)));
        }
        let f = solve(mode, query)?;
        // Same graph, prices, threshold and operation by construction.
        // Sequence equality alone would miss asymmetric overlaps.
        if mode == reverse && query == rc {
            return Ok(f.map(|v| (Strand::Forward, v)));
        }
        let r = solve(reverse, rc)?;
        let take_reverse = match (&f, &r) {
            (Some(a), Some(b)) => match mode {
                Mode::Local { .. } => value(b) > value(a),
                _ => value(b) < value(a),
            },
            (None, Some(_)) => true,
            _ => false,
        };
        Ok(if take_reverse {
            r.map(|v| (Strand::Reverse, v))
        } else {
            f.map(|v| (Strand::Forward, v))
        })
    }
}
