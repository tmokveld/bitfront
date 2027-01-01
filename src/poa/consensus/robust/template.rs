//! Collect before building. Ignore untrusted length hints, count empty
//! reads, and check the budget before copying even the first observation.

use super::{ConsensusError, Graph, InputTooLong, MAX_LENGTH, MAX_READS, MAX_VOLUME, Result, limit};
use crate::graph::{Aligner, Error};

/// Estimate one unknown byte string from a nonempty iterable of noisy copies.
///
/// Supply already oriented observations in order. All bytes are literal.
/// Empty reads and duplicates count. The result owns just the estimated
/// bytes. It can differ from every read and from every path in the graph.
/// Order and multiplicity can affect ties. Shared errors, repeats and
/// mixtures can give a wrong or ambiguous estimate.
///
/// This collects the reads once, builds a temporary progressive graph
/// with mismatch 2 and gap cost 5 + length, then uses the draft described
/// by [`Graph::estimate_template`]. To set the construction penalties use
/// [`TemplateReads::estimate`]. For a supported walk with traversal counts,
/// use [`Graph::consensus_with`] instead.
///
/// # Errors
/// Returns [`ConsensusError::NoReads`] for an empty iterator. Stops at the
/// first read exceeding 512 reads, 18,432 bytes per read or 131,072 bytes
/// in total. Graph and draft limits apply even to unanimous inputs.
/// See [`TemplateReads::estimate`] for construction and resource errors.
///
/// ```
/// let reads = ["AA", "AB", "BC", "CC"];
/// assert_eq!(bitfront::estimate_template(reads)?, b"AC");
/// # Ok::<(), bitfront::poa::ConsensusError>(())
/// ```
pub fn estimate_template<I>(reads: I) -> Result<Vec<u8>>
where
    I: IntoIterator,
    I::Item: AsRef<[u8]>,
{
    let mut batch = TemplateReads::default();
    for read in reads {
        batch.push(read.as_ref())?;
    }
    batch.estimate(&mut Aligner::new(2, 5, 1).map_err(ConsensusError::Construction)?)
}

/// A bounded collection for [`estimate_template`]. Use this when reading
/// fallible records one at a time or setting construction penalties.
///
/// ```
/// use bitfront::{graph::Aligner, poa::TemplateReads};
/// let mut batch = TemplateReads::default();
/// batch.push(b"AB")?;
/// batch.push(b"AB")?;
/// assert_eq!(batch.estimate(&mut Aligner::new(3, 2, 1)?)?, b"AB");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Default)]
pub struct TemplateReads {
    reads: Vec<Vec<u8>>,
    bytes: usize,
}

impl TemplateReads {
    /// Maximum byte length of an individual observation, before other limits.
    pub const MAX_READ_BYTES: usize = MAX_LENGTH;

    /// Append one copy. On error the observations are unchanged.
    ///
    /// # Errors
    /// Returns [`ConsensusError::RobustLimit`] above 512 reads, 18,432 bytes
    /// in one read or 131,072 total bytes, or [`ConsensusError::InputTooLong`]
    /// if storage is unavailable.
    pub fn push(&mut self, read: &[u8]) -> Result<()> {
        limit(self.reads.len() + 1, MAX_READS, "reads")?;
        limit(read.len(), MAX_LENGTH, "bytes per read")?;
        let bytes = self.bytes + read.len();
        limit(bytes, MAX_VOLUME, "input bytes")?;
        self.reads.try_reserve(1).map_err(|_| InputTooLong)?;
        self.reads.push(super::copy(read)?);
        self.bytes = bytes;
        Ok(())
    }

    /// Build a temporary graph in input order and return its estimated
    /// word. Each call rebuilds the graph with the supplied aligner.
    ///
    /// # Errors
    /// Returns [`ConsensusError::NoReads`] before the first push,
    /// [`ConsensusError::InputTooLong`] on storage failure, or
    /// [`ConsensusError::Construction`] for other graph errors. Propagates
    /// [`Graph::estimate_template`] errors.
    pub fn estimate(&self, aligner: &mut Aligner) -> Result<Vec<u8>> {
        if self.reads.is_empty() {
            return Err(ConsensusError::NoReads);
        }
        let g = Graph::from_reads(&self.reads, aligner).map_err(|error| match error {
            Error::InputTooLong => InputTooLong,
            other => ConsensusError::Construction(other),
        })?;
        let (incoming, longest) = super::checked(&g)?;
        Ok(super::draft(&g, incoming, longest, &self.reads)?.into_word())
    }
}

impl Graph {
    /// Estimate a template from this graph's observations without adding
    /// evidence. The owned bytes need not follow a supported walk.
    ///
    /// This is the draft used by [`Robust`](crate::poa::ConsensusMethod::Robust)
    /// before final projection, tie resolution and acceptance. It still
    /// uses Incoming, a supported baseline and intermediate alignments.
    /// Unanimous reads return their shared bytes. If no new word is formed,
    /// the estimate uses the retained spelling. A stopped revision keeps
    /// its draft even when Robust retains a different walk.
    ///
    /// The detailed models require at most 128 reads, eight distinct byte
    /// values, longest read or incoming path L ≤ 16,384 and V × L ≤ 160
    /// million for V byte nodes. Outside that domain the estimate uses the
    /// supported baseline. The heuristic may change between releases.
    ///
    /// # Errors
    /// [`ConsensusError::RobustLimit`] applies above 512 reads, 131,072
    /// input bytes, 18,432 bytes per read, incoming path, baseline or draft,
    /// 32 million read × column cells, or 300 million vertex × row pairs.
    /// Check L + 1 rows and the draft length + 5, as well as intermediate
    /// projections. Storage failures return [`ConsensusError::InputTooLong`].
    pub fn estimate_template(&self) -> Result<Vec<u8>> {
        Ok(super::from_graph(self)?.0.into_word())
    }
}
