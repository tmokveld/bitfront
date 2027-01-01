//! Collect before building. Ignore untrusted length hints, count empty
//! reads, and check the budget before copying even the first observation.

use super::{
    Consensus, ConsensusError, Draft, Graph, InputTooLong, MAX_LENGTH, MAX_READS, MAX_VOLUME,
    Reads, Result, Workers, limit,
};
use crate::graph::{Aligner, Error};
use std::{io, num::NonZeroUsize};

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
/// use [`Graph::consensus_with`] instead. To give the fitting passes
/// more workers, see [`TemplateEstimator`].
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
    TemplateEstimator::default().estimate_template(reads)
}

/// A bounded collection for [`estimate_template`]. Use this for fallible
/// input streams, custom penalties or [`Self::build_diverse`]. Collect
/// at most 512 reads, 18,432 bytes per read and 131,072 bytes in total.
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

fn construction_error(error: Error) -> ConsensusError {
    match error {
        Error::InputTooLong => InputTooLong,
        other => ConsensusError::Construction(other),
    }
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
        TemplateEstimator::default().estimate_batch(self, aligner)
    }

    /// Build a graph in a deterministic order derived from the observations.
    ///
    /// Rank reads by length, then bytes, then input index. Seed the graph
    /// with the lower median. Add remaining reads in order of decreasing
    /// unit edit distance to the seed, breaking ties by bytes and then
    /// index. The supplied aligner prices the additions.
    ///
    /// Paths and multiple alignment rows retain **input** order, including
    /// duplicate and empty reads. Node IDs reflect construction order.
    /// Subsequent additions append normally. No selector changes the graph.
    /// A selector that consults the observations in their original order
    /// can still be sensitive to permutations.
    ///
    /// This requires a complete bounded batch. An outlier added early can
    /// introduce misleading alternatives or make the desired path impossible.
    /// The ordering uses one distance per read plus two sorts. The graph
    /// itself retains each read once. The batch can be used again.
    ///
    /// ```
    /// use bitfront::{graph::Aligner, poa::{ConsensusMethod, TemplateReads}};
    /// let mut batch = TemplateReads::default();
    /// for read in [b"AAC".as_slice(), b"ABCC", b"CABC"] {
    ///     batch.push(read)?;
    /// }
    /// let mut a = Aligner::new(2, 2, 1)?;
    /// let mut g = batch.build_diverse(&mut a)?;
    /// let c = g.consensus_with(ConsensusMethod::Robust)?;
    /// assert_eq!(g.consensus_from_walk(&c.walk)?, c);
    /// assert_eq!(c.sequence, b"ABC");
    /// g.add(&mut a, b"ABC")?;
    /// assert_eq!(g.paths().len(), 4);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`ConsensusError::NoReads`] for an empty batch,
    /// [`ConsensusError::InputTooLong`] for storage failures
    /// and [`ConsensusError::Construction`] for other alignment
    /// errors. No graph is returned on failure.
    pub fn build_diverse(&self, aligner: &mut Aligner) -> Result<Graph> {
        let reads = &self.reads;
        if reads.is_empty() {
            return Err(ConsensusError::NoReads);
        }
        let n = reads.len();
        let mut order = super::buffer(n)?;
        order.extend(0..n);
        order.sort_unstable_by_key(|&i| (reads[i].len(), &reads[i], i));
        order.swap(0, (n - 1) / 2);
        let first = &reads[order[0]];
        let mut distances = super::buffer(n)?;
        for read in reads {
            distances.push(super::distance(first, read)?);
        }
        order[1..].sort_unstable_by_key(|&i| (std::cmp::Reverse(distances[i]), &reads[i], i));

        // Restore only the row descriptors before exposing the graph.
        // Every path retains its node IDs, edges and support.
        let mut paths = super::buffer(n)?;
        paths.resize_with(n, Vec::new);
        let mut g = Graph::from_reads(order.iter().map(|&i| &reads[i]), aligner)
            .map_err(construction_error)?;
        for (i, path) in order.into_iter().zip(g.paths) {
            paths[i] = path;
        }
        g.paths = paths;
        Ok(g)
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
        TemplateEstimator::default().estimate_graph(self)
    }
}

/// Execution settings for estimating one template or choosing a Robust walk.
///
/// The default is serial, just like [`estimate_template`] and the methods on
/// [`Graph`]. [`Self::with_threads`] creates a private pool for reuse across
/// calls. It shares work across observations during fitting. Construction
/// and graph traversal stay ordered. Workers can use considerably more
/// memory for temporary scores. Small inputs can be faster in serial.
///
/// ```no_run
/// use bitfront::poa::TemplateEstimator;
/// let estimator = TemplateEstimator::with_threads(4.try_into()?)?;
/// let bytes = estimator.estimate_template(["AA", "AB", "BC", "CC"])?;
/// assert_eq!(bytes, b"AC");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Default)]
pub struct TemplateEstimator {
    pool: Option<rayon::ThreadPool>,
}

impl TemplateEstimator {
    /// Use up to the requested number of threads, capped at eight.
    /// One uses the calling thread. Individual passes may use fewer
    /// workers to limit scratch space or avoid scheduling small jobs.
    ///
    /// # Errors
    /// Returns an I/O error if a requested pool cannot be created, for
    /// example on a platform without thread support.
    pub fn with_threads(threads: NonZeroUsize) -> io::Result<Self> {
        if threads.get() == 1 {
            return Ok(Self::default());
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads.get().min(8))
            .build()
            .map_err(io::Error::other)?;
        Ok(Self { pool: Some(pool) })
    }

    /// Estimate from a nonempty iterable using the default construction prices.
    ///
    /// # Errors
    /// The same input limits and errors as [`crate::estimate_template`] apply.
    pub fn estimate_template<I>(&self, reads: I) -> Result<Vec<u8>>
    where
        I: IntoIterator,
        I::Item: AsRef<[u8]>,
    {
        let mut batch = TemplateReads::default();
        for read in reads {
            batch.push(read.as_ref())?;
        }
        self.estimate_batch(
            &batch,
            &mut Aligner::new(2, 5, 1).map_err(ConsensusError::Construction)?,
        )
    }

    /// Estimate with an input-order temporary graph and caller-supplied aligner.
    ///
    /// # Errors
    /// Propagates the errors described by [`TemplateReads::estimate`].
    pub fn estimate_batch(&self, batch: &TemplateReads, aligner: &mut Aligner) -> Result<Vec<u8>> {
        if batch.reads.is_empty() {
            return Err(ConsensusError::NoReads);
        }
        let g = Graph::from_reads(&batch.reads, aligner).map_err(construction_error)?;
        let (incoming, longest) = super::checked(&g)?;
        Ok(self.draft(&g, incoming, longest, &batch.reads)?.into_word())
    }

    /// Estimate bytes from an existing graph without requiring a supported path.
    ///
    /// # Errors
    /// Propagates the errors described by [`Graph::estimate_template`].
    pub fn estimate_graph(&self, graph: &Graph) -> Result<Vec<u8>> {
        Ok(super::from_graph(graph, self)?.0.into_word())
    }

    /// Select a supported [`Robust`](crate::poa::ConsensusMethod::Robust)
    /// walk and return its original traversal counts.
    ///
    /// # Errors
    /// The same resource limits and errors as [`Graph::consensus_with`]
    /// with the Robust method apply.
    pub fn robust(&self, graph: &Graph) -> Result<Consensus> {
        let (draft, reads) = super::from_graph(graph, self)?;
        draft.into_consensus(graph, &reads)
    }

    pub(super) fn draft(
        &self,
        g: &Graph,
        incoming: Consensus,
        longest: usize,
        reads: &Reads,
    ) -> Result<Draft> {
        // The unanimous branch has no fitting work to schedule.
        if reads.iter().all(|x| *x == incoming.sequence) {
            super::product(g.dag().nodes().len(), longest + 5)?;
            return Ok(Draft::held(incoming));
        }
        let run = |n| super::draft(g, incoming, longest, reads, Workers(n));
        if let Some(pool) = &self.pool
            && Workers::worthwhile(longest, reads.len())
        {
            pool.install(|| run(pool.current_num_threads()))
        } else {
            run(1)
        }
    }
}
