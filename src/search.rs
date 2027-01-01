//! Compiled searches across independent targets. Matches are ordered by target,
//! pattern, forward before reverse, then by end within the oriented pattern.
//! Neither search nor clipping joins adjacent records.
//!
//! ```
//! use bitfront::search::{Mode, Options, Searcher, Strand};
//! let options = Options { mode: Mode::Best, ..Options::default() };
//! let searcher = Searcher::new(&[b"AAC", b"GAAC"], 0, options)?;
//! let hits = searcher.search_many(&[b"ggtt", b"gaac"])?;
//! assert_eq!(hits[0].strand, Strand::Reverse);
//! assert_eq!(hits[0].alignment.target, 1..4);
//! assert_eq!((hits[2].text_index, hits[2].pattern_index), (1, 1));
//! # Ok::<(), bitfront::search::Error>(())
//! ```

mod alternatives;
mod batch;
mod dna;
mod error;
mod hits;
mod overhang;
mod prepare;
#[cfg(test)]
mod tests;

use crate::Alignment;
use alternatives::Alternatives;
use batch::{Hit, Panels, Plan};
use std::borrow::Cow;
use std::convert::Infallible;
use std::ops::{ControlFlow, Range};

pub use batch::Buffers;
pub use dna::{Alphabet, complement};
pub use error::{Error, VisitError};
pub use hits::Mode;

// Private protocol between the library and the package's CLI binary.
// Keep selection here so only winning endpoints pay for traceback.
#[cfg(feature = "cli")]
#[doc(hidden)]
#[derive(Default)]
pub struct WindowSearch {
    minima: Vec<hits::Minima>,
    after: usize,
}

#[cfg(feature = "cli")]
impl WindowSearch {
    /// Visit a prepared FASTA window with bounds `(cut, advance)`.
    /// This window owns new match ends up to and including `cut`.
    /// A continuation starts at byte `advance` and must retain m+k bytes
    /// before the cut because a rise can select the cut itself.
    /// Pass `None` at EOF. Ends increase per lane and strands may interleave.
    /// Returns whether this part selected any hits. The caller emits the
    /// single record-level `End` after the last part, even for presence.
    pub fn visit(
        &mut self,
        searcher: &Searcher<'_>,
        record: &impl PreparedText,
        buffers: &mut Buffers,
        (cut, advance): (usize, Option<usize>),
        detail: Detail,
        mut emit: impl FnMut(Event) -> std::io::Result<()>,
    ) -> std::io::Result<bool> {
        debug_assert!(matches!(searcher.options.mode, Mode::All | Mode::Minima));
        debug_assert!(searcher.options.overhang.is_none());
        let plan = searcher.plan(Some(Mode::All));
        let reports = plan.search(std::slice::from_ref(record), buffers)?;
        let target = plan.target(record);
        let after = self.after;
        self.after = advance.map_or(0, |step| cut - step);
        if detail == Detail::Presence {
            // A truncated overlap can have different optimal spans and pass
            // the N filter incorrectly. Only newly owned ends prove presence.
            return match plan.deliver(&target, reports.first(), |hit| {
                if hit.end > after && hit.end <= cut {
                    return Err(VisitError::Visitor(()));
                }
                Ok(())
            }) {
                Ok(_) => Ok(false),
                Err(VisitError::Visitor(())) => Ok(true),
                Err(VisitError::Search(e)) => Err(e.into()),
            };
        }
        let mut found = false;
        let mut report = |hit: Hit| {
            found = true;
            emit(if detail == Detail::Endpoints {
                hit.endpoint(target.text.len())
            } else {
                Event::Match(searcher.trace(&target, 0, hit, None)?)
            })
        };
        let lanes = if searcher.options.mode == Mode::Minima { 2 * searcher.queries.len() } else { 0 };
        self.minima.resize(lanes, hits::Minima::default());
        plan.deliver(&target, reports.first(), |hit| {
            if hit.end <= after || hit.end > cut {
                return Ok(());
            }
            if self.minima.is_empty() {
                return report(hit);
            }
            if let Some((end, score)) = self.minima[hit.lane].push(hit.end, hit.end, hit.score) {
                report(Hit { end, score, ..hit })?;
            }
            Ok(())
        })?;
        // A gap closes the last plateau. Only a lane reaching the cut
        // needs to carry its slope and score into the next window.
        for (lane, state) in self.minima.iter_mut().enumerate() {
            if let Some((end, score)) = state.advance(cut, advance) {
                report(Hit { lane, end, score })?;
            }
        }
        Ok(found)
    }
}

/// Discount query bytes beyond either actual target boundary. Each side
/// contributes `floor(cost * clipped_bytes)` independently. A hit must still
/// consume at least one target byte and one unclipped query byte.
#[derive(Debug, Clone, Copy)]
pub struct Overhang {
    /// Cost per clipped byte in 0..=1.
    pub cost: f32,
    /// Maximum number of clipped bytes per side. Extra insertions cost one.
    pub max: Option<usize>,
}

impl Overhang {
    fn limit(self, m: usize) -> usize {
        self.max.unwrap_or(m).min(m - 1)
    }

    fn penalty(self, n: usize) -> usize {
        // Keep the same product rounding as ShortOverhang while every
        // integer is representable. Beyond that, even a unit cost would
        // skip or double-charge individual bytes if we rounded n to f32.
        if n <= 1 << f32::MANTISSA_DIGITS {
            return (n as f32 * self.cost).floor() as usize;
        }
        // For normal costs, cost = significand * 2^(exponent - 127 - 23).
        // The product fits in 64 + 24 bits. A shift >= 128 yields zero,
        // also the correct penalty for zero and every subnormal cost.
        let bits = self.cost.to_bits();
        let exponent = (bits >> 23) & 0xff;
        let significand = (bits & 0x7f_ffff) | 0x80_0000;
        let product = n as u128 * u128::from(significand);
        product.checked_shr(127 + 23 - exponent).unwrap_or(0) as usize
    }
}

/// Search settings. Defaults match the CLI's FASTA and FASTQ searches.
#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub alphabet: Alphabet,
    /// Search the reverse complement of each non-palindromic pattern too.
    pub reverse_complement: bool,
    /// Fold ASCII case for literal searches. DNA and IUPAC always fold case.
    pub ignore_case: bool,
    /// Maximum fraction of N bytes in the actual target span (IUPAC only).
    /// Ordinary modes test the chosen optimal path at each end before hit
    /// selection. [`Mode::Alignments`] tests each complete path separately.
    pub max_n_frac: f32,
    pub mode: Mode,
    pub overhang: Option<Overhang>,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            alphabet: Alphabet::Iupac,
            reverse_complement: true,
            ignore_case: false,
            max_n_frac: 0.2,
            mode: Mode::Minima,
            overhang: None,
        }
    }
}

impl Options {
    /// Forward, case-sensitive, arbitrary byte matching.
    pub fn literal() -> Self {
        Self {
            alphabet: Alphabet::Literal,
            reverse_complement: false,
            ..Self::default()
        }
    }

    fn normalize(self, bytes: &[u8]) -> Cow<'_, [u8]> {
        if (self.ignore_case || self.alphabet != Alphabet::Literal)
            && bytes.iter().any(u8::is_ascii_lowercase)
        {
            Cow::Owned(bytes.to_ascii_uppercase())
        } else {
            Cow::Borrowed(bytes)
        }
    }
}

/// Actual orientation of the query against a forward target.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    /// Query as supplied.
    Forward,
    /// Reverse complement of the query.
    Reverse,
}

impl Strand {
    fn from_lane(lane: usize) -> Self {
        if lane.is_multiple_of(2) {
            Self::Forward
        } else {
            Self::Reverse
        }
    }

    pub(crate) fn original(self, len: usize, span: Range<usize>) -> Range<usize> {
        match self {
            Self::Forward => span,
            Self::Reverse => len - span.end..len - span.start,
        }
    }
}

/// A path in forward target order. Both indices are zero-based. `pattern`
/// is the aligned half-open range in the **original** pattern, even on the
/// reverse strand. Runs consume its oriented slice; the total score includes
/// any clip costs, but clips are not part of the CIGAR.
#[derive(Debug, Clone)]
pub struct Match<A = Alignment> {
    pub pattern_index: usize,
    pub text_index: usize,
    pub strand: Strand,
    pub pattern: Range<usize>,
    pub alignment: A,
}

/// How to continue a depth-first traceback from a partial or completed path.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Continuation {
    Continue,
    /// Skip descendants of this suffix, not its siblings.
    Prune,
    /// Stop the entire search, including later patterns and strands.
    Break,
}

/// Amount of output requested by [`Searcher::visit_batch`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Detail {
    /// Only emit [`Event::End`].
    Presence,
    /// Avoid tracing paths unless required for filtering or enumeration.
    Endpoints,
    /// Emit a complete alignment for each match.
    Alignments,
}

/// Events arrive on the calling thread. On success every record, even a
/// miss, ends with exactly one `End`. An error can interrupt a record.
#[derive(Debug)]
pub enum Event {
    Match(Match),
    Endpoint {
        pattern_index: usize,
        strand: Strand,
        /// Exclusive end in forward target coordinates, never past the record.
        end: usize,
        /// Number of query bytes extending past the right target boundary.
        right_clip: usize,
        score: usize,
    },
    End {
        found: bool,
    },
}

impl Hit {
    fn endpoint(self, len: usize) -> Event {
        Event::Endpoint {
            pattern_index: self.lane / 2,
            strand: Strand::from_lane(self.lane),
            end: self.end.min(len),
            right_clip: self.end.saturating_sub(len),
            score: self.score,
        }
    }
}

/// Already normalized input for [`Searcher::search_prepared`] or
/// [`Searcher::visit_batch`]. Implement this on
/// a decoder's record type to reuse its buffers without copying or folding
/// the input again. For raw slices use [`Searcher::search_many`] instead.
pub trait PreparedText: Sync {
    /// Must be ASCII uppercase when case folding is enabled.
    fn bytes(&self) -> &[u8];
    /// Optional sorted, disjoint ranges proven to contain only A/C/G/T.
    fn canonical_spans(&self) -> &[Range<usize>] {
        &[]
    }
}

impl PreparedText for Cow<'_, [u8]> {
    fn bytes(&self) -> &[u8] {
        self
    }
}

impl PreparedText for &[u8] {
    fn bytes(&self) -> &[u8] {
        self
    }
}

impl PreparedText for Vec<u8> {
    fn bytes(&self) -> &[u8] {
        self
    }
}

impl<const N: usize> PreparedText for [u8; N] {
    fn bytes(&self) -> &[u8] {
        self
    }
}

struct Query<'a> {
    bytes: Cow<'a, [u8]>,
    reverse: Option<Vec<u8>>,
}

impl Query<'_> {
    fn oriented(&self, reverse: bool) -> &[u8] {
        if reverse {
            self.reverse.as_deref().unwrap()
        } else {
            &self.bytes
        }
    }
}

/// Reusable, shareable pattern panel. Mixed lengths and duplicate patterns
/// retain their input indices. Searches use the current Rayon pool.
/// Patterns may be borrowed for `'a`; collected matches own their paths.
///
/// [`Error`] distinguishes invalid settings from failures during alignment.
/// [`Self::visit_batch`] keeps errors from the visitor separate.
pub struct Searcher<'a> {
    queries: Vec<Query<'a>>,
    panels: Panels,
    k: usize,
    options: Options,
}

impl<'a> Searcher<'a> {
    /// Compile a nonempty panel. The inclusive cutoff must be strictly less
    /// than every pattern length. Pattern errors include the zero-based
    /// index in the original panel. Both fractions must be in `0..=1`.
    pub fn new(patterns: &[&'a [u8]], k: usize, mut options: Options) -> Result<Self, Error> {
        if patterns.is_empty() {
            return Err(Error::EmptyPanel);
        }
        if !(0.0..=1.0).contains(&options.max_n_frac) {
            return Err(Error::InvalidMaxNFrac);
        }
        if options.overhang.is_some_and(|o| !(0.0..=1.0).contains(&o.cost)) {
            return Err(Error::InvalidOverhangCost);
        }
        options.overhang = options.overhang.filter(|o| o.max != Some(0));
        let mut queries = Vec::with_capacity(patterns.len());
        for (i, &pattern) in patterns.iter().enumerate() {
            if pattern.len() <= k {
                return Err(Error::InvalidCutoff {
                    pattern_index: i,
                    pattern_len: pattern.len(),
                    cutoff: k,
                });
            }
            let bytes = options.normalize(pattern);
            if !options.alphabet.valid(&bytes) {
                return Err(Error::InvalidPattern {
                    pattern_index: i,
                    alphabet: options.alphabet,
                });
            }
            let reverse = if options.reverse_complement {
                let rc = bytes
                    .iter()
                    .rev()
                    .map(|&b| complement(b))
                    .collect::<Option<Vec<_>>>()
                    .ok_or(Error::InvalidReverseComplement { pattern_index: i })?;
                (rc != *bytes).then_some(rc)
            } else {
                None
            };
            queries.push(Query { bytes, reverse });
        }
        let iupac = options.alphabet == Alphabet::Iupac;
        let panels = Panels::new(&queries, k, iupac, options.overhang);
        Ok(Self {
            queries,
            panels,
            k,
            options,
        })
    }

    /// Keep the compiled panel independently of its input patterns.
    /// Only pattern bytes that are still borrowed are copied.
    pub fn into_owned(self) -> Searcher<'static> {
        Searcher {
            queries: self
                .queries
                .into_iter()
                .map(|query| Query {
                    bytes: Cow::Owned(query.bytes.into_owned()),
                    reverse: query.reverse,
                })
                .collect(),
            panels: self.panels,
            k: self.k,
            options: self.options,
        }
    }

    /// The normalized bytes for a searched orientation. Palindromes are
    /// searched forward only. Unknown indices and absent strands return `None`.
    pub fn pattern(&self, index: usize, strand: Strand) -> Option<&[u8]> {
        let query = self.queries.get(index)?;
        match strand {
            Strand::Forward => Some(&query.bytes),
            Strand::Reverse => query.reverse.as_deref(),
        }
    }

    /// Whether a decoder can accelerate this panel by certifying A/C/G/T spans.
    pub fn uses_canonical_spans(&self) -> bool {
        self.panels.classify
    }

    /// Search one record. For very dense results use [`Self::visit_batch`].
    pub fn search(&self, text: &[u8]) -> Result<Vec<Match>, Error> {
        self.search_prepared(&[prepare::one(self.options, self.uses_canonical_spans(), text)])
    }

    /// Search the Cartesian product in record order. Does not concatenate targets.
    pub fn search_many(&self, texts: &[impl AsRef<[u8]>]) -> Result<Vec<Match>, Error> {
        self.search_prepared(&prepare::many(self.options, self.uses_canonical_spans(), texts))
    }

    /// Search already normalized records without another case-folding pass.
    /// DNA and IUPAC inputs, and literal inputs when `ignore_case` is set,
    /// must already be uppercase. Ambiguous bases are still supported.
    ///
    /// ```
    /// use bitfront::search::{Options, Searcher};
    /// let searcher = Searcher::new(&[b"AAC"], 0, Options::default())?;
    /// let hits = searcher.search_prepared(&[b"GTT".as_slice(), b"AAY"])?;
    /// assert_eq!(hits[1].text_index, 1);
    /// # Ok::<(), bitfront::search::Error>(())
    /// ```
    pub fn search_prepared(&self, records: &[impl PreparedText]) -> Result<Vec<Match>, Error> {
        let plan = self.plan(Some(self.options.mode));
        let mut buffers = Buffers::default();
        let reports = plan.search(records, &mut buffers)?;
        // Each buffered endpoint yields one owned match, except when
        // enumerating alternative paths. Streaming records grow on demand.
        let capacity = if self.options.mode == Mode::Alignments {
            0
        } else {
            reports.iter().map(batch::Report::buffered_len).sum()
        };
        let mut matches = Vec::with_capacity(capacity);
        self.deliver_batch(&plan, records, reports, Detail::Alignments, |_, event| {
            if let Event::Match(hit) = event {
                matches.push(hit);
            }
            Ok::<_, Error>(())
        })?;
        Ok(matches)
    }

    /// Test for a match without constructing a list of hits.
    pub fn contains(&self, text: &[u8]) -> Result<bool, Error> {
        let mut any = false;
        self.visit_batch(
            &[prepare::one(self.options, self.uses_canonical_spans(), text)],
            &mut Buffers::default(),
            Detail::Presence,
            |_, event| {
                if let Event::End { found } = event {
                    any = found;
                }
                Ok::<_, Infallible>(())
            },
        )?;
        Ok(any)
    }

    /// Collect distinct paths at every qualifying end, regardless of the
    /// configured mode. Output can grow exponentially with the edit bound.
    pub fn search_all_alignments(&self, text: &[u8]) -> Result<Vec<Match>, Error> {
        let mut hits = Vec::new();
        let _ = self.visit_alignments(text, false, |_, hit| {
            hits.push(hit.into_owned());
            Continuation::Continue
        })?;
        Ok(hits)
    }

    /// Walk traceback alternatives, including nonoptimal paths within `k`.
    /// Ignore the configured selection mode. With `partial` enabled, the
    /// callback also sees incomplete suffixes (first argument `false`) before
    /// extension to the left. Their score is the cost so far. Prune branches
    /// with [`Continuation::Prune`], or stop globally with [`Continuation::Break`].
    /// Runs are borrowed just for the callback. N filtering is per complete path.
    /// Paths do not add target-only gaps at either end, replace substitutions
    /// with opposing gaps or break an admissible exact match into extra edits.
    ///
    /// ```
    /// use bitfront::search::{Continuation, Options, Searcher};
    /// let panel = Searcher::new(&[b"GATTC"], 1, Options::literal())?;
    /// let mut paths = 0;
    /// let _ = panel.visit_alignments(b"GATC", true, |complete, hit| {
    ///     if complete { paths += 1; }
    ///     Continuation::Continue
    /// })?;
    /// assert_eq!(paths, 2);
    /// # Ok::<(), bitfront::search::Error>(())
    /// ```
    pub fn visit_alignments(
        &self,
        text: &[u8],
        partial: bool,
        mut visit: impl FnMut(bool, Match<&Alignment>) -> Continuation,
    ) -> Result<ControlFlow<()>, Error> {
        let record = prepare::one(self.options, self.uses_canonical_spans(), text);
        let plan = self.plan(Some(Mode::Alignments));
        self.walk(&plan, &record, None, 0, partial, &mut visit)
    }

    fn plan(&self, mode: Option<Mode>) -> Plan<'_> {
        // Filtering an optimal path must not suppress a different, admissible
        // path to that end. Defer N filtering to each leaf in this mode.
        let max_n = (self.options.alphabet == Alphabet::Iupac).then_some(if mode == Some(Mode::Alignments) {
            1.0
        } else {
            self.options.max_n_frac
        });
        Plan {
            queries: &self.queries,
            panels: &self.panels,
            k: self.k,
            overhang: self.options.overhang,
            mode: if mode == Some(Mode::Alignments) {
                Some(Mode::All)
            } else {
                mode
            },
            max_n,
        }
    }

    fn walk(
        &self,
        plan: &Plan<'_>,
        record: &impl PreparedText,
        report: Option<&batch::Report>,
        text_index: usize,
        partial: bool,
        mut visit: impl FnMut(bool, Match<&Alignment>) -> Continuation,
    ) -> Result<ControlFlow<()>, Error> {
        let candidate = plan.target(record);
        let target = dna::Target {
            max_n: candidate.max_n.map(|_| self.options.max_n_frac),
            ..candidate
        };
        let mut traversal = Alternatives::default();
        let mut lane = None;
        let result = plan.deliver(&candidate, report, |hit| {
            if lane.replace(hit.lane) != Some(hit.lane) {
                traversal = Alternatives::default();
            }
            let strand = Strand::from_lane(hit.lane);
            let pattern_index = hit.lane / 2;
            let query = self.queries[pattern_index].oriented(strand == Strand::Reverse);
            let control = traversal
                .visit(
                    query,
                    &target,
                    self.k,
                    self.options.overhang,
                    hit.end,
                    partial,
                    |complete, span, alignment| {
                        visit(
                            complete,
                            Match {
                                pattern_index,
                                text_index,
                                strand,
                                pattern: strand.original(query.len(), span),
                                alignment,
                            },
                        )
                    },
                )
                .map_err(Error::from)?;
            // The endpoint visitor can stop the stream without fabricating
            // an I/O failure or discarding an alignment error.
            if control.is_break() {
                return Err(VisitError::Visitor(()));
            }
            Ok(())
        });
        match result {
            Ok(_) => Ok(ControlFlow::Continue(())),
            Err(VisitError::Visitor(())) => Ok(ControlFlow::Break(())),
            Err(VisitError::Search(error)) => Err(error),
        }
    }

    /// Stream results and record boundaries in input order. The visitor receives
    /// the zero-based record index and can stop the scan by returning an error.
    /// The reader owns normalization; `buffers` may be reused across batches.
    ///
    /// [`VisitError::Search`] reports a search failure. [`VisitError::Visitor`]
    /// holds the first error returned by `emit`; no later events are delivered.
    /// For an infallible visitor, return `Ok::<_, std::convert::Infallible>(())`
    /// and use `?` to propagate only [`Error`]. For a visitor returning
    /// `std::io::Result<()>`, `?` in an I/O context preserves the visitor's
    /// original error and converts search failures to `std::io::Error`.
    ///
    /// ```
    /// use bitfront::search::{Buffers, Detail, Event, Options, Searcher, VisitError};
    /// let panel = Searcher::new(&[b"AC"], 0, Options::literal())?;
    /// let records = [*b"TT", *b"AC"];
    /// let result = panel.visit_batch(&records, &mut Buffers::default(), Detail::Presence,
    ///     |index, event| match event {
    ///         Event::End { found: true } => Err(index),
    ///         _ => Ok(()),
    ///     });
    /// assert_eq!(result, Err(VisitError::Visitor(1)));
    /// # Ok::<(), bitfront::search::Error>(())
    /// ```
    pub fn visit_batch<E>(
        &self,
        records: &[impl PreparedText],
        buffers: &mut Buffers,
        detail: Detail,
        mut emit: impl FnMut(usize, Event) -> Result<(), E>,
    ) -> Result<(), VisitError<E>> {
        let mode = self.options.mode;
        let plan = self.plan((detail != Detail::Presence || mode == Mode::Alignments).then_some(mode));
        let reports = plan.search(records, buffers)?;
        self.deliver_batch(&plan, records, reports, detail, |i, event| {
            emit(i, event).map_err(VisitError::Visitor)
        })
    }

    fn deliver_batch<E: From<Error>>(
        &self,
        plan: &Plan<'_>,
        records: &[impl PreparedText],
        reports: &[batch::Report],
        detail: Detail,
        mut emit: impl FnMut(usize, Event) -> Result<(), E>,
    ) -> Result<(), E> {
        if self.options.mode == Mode::Alignments {
            return self.visit_alternatives(plan, records, reports, detail, emit);
        }
        for (i, record) in records.iter().enumerate() {
            let report = reports.get(i);
            let target = plan.target(record);
            // Choose the sink once per record. In particular, ordinary paths
            // don't need to construct or adjust clipped pattern coordinates.
            let found = match detail {
                Detail::Presence => plan.deliver(&target, report, |_| Ok::<_, Error>(()))?,
                Detail::Endpoints => plan.deliver(&target, report, |hit| {
                    emit(i, hit.endpoint(target.text.len()))
                })?,
                Detail::Alignments => match plan.overhang {
                    None => plan.deliver(&target, report, |hit| {
                        emit(i, Event::Match(self.trace(&target, i, hit, None)?))
                    })?,
                    Some(edge) => plan.deliver(&target, report, |hit| {
                        emit(i, Event::Match(self.trace(&target, i, hit, Some(edge))?))
                    })?,
                },
            };
            emit(i, Event::End { found })?;
        }
        Ok(())
    }

    #[inline]
    fn trace(
        &self,
        target: &dna::Target<'_>,
        text_index: usize,
        hit: Hit,
        edge: Option<Overhang>,
    ) -> Result<Match, Error> {
        let pattern_index = hit.lane / 2;
        let strand = Strand::from_lane(hit.lane);
        let query = self.queries[pattern_index].oriented(strand == Strand::Reverse);
        let (pattern, alignment) = if let Some(o) = edge
            && (hit.end <= query.len() + self.k || hit.end > target.text.len())
        {
            let (span, alignment) = overhang::traceback(query, target, hit.end, hit.score, o)?;
            (strand.original(query.len(), span), alignment)
        } else {
            (0..query.len(), target.traceback(query, hit.end, hit.score)?)
        };
        Ok(Match {
            pattern_index,
            text_index,
            strand,
            pattern,
            alignment,
        })
    }

    fn visit_alternatives<E: From<Error>>(
        &self,
        plan: &Plan<'_>,
        records: &[impl PreparedText],
        reports: &[batch::Report],
        detail: Detail,
        mut emit: impl FnMut(usize, Event) -> Result<(), E>,
    ) -> Result<(), E> {
        for (i, record) in records.iter().enumerate() {
            let report = reports.get(i);
            let mut any = false;
            let mut output = Ok(());
            let _ = self.walk(plan, record, report, i, false, |_, hit| {
                any = true;
                output = match detail {
                    Detail::Presence => return Continuation::Break,
                    Detail::Endpoints => {
                        let right_clip = match hit.strand {
                            Strand::Forward => self.queries[hit.pattern_index].bytes.len() - hit.pattern.end,
                            Strand::Reverse => hit.pattern.start,
                        };
                        emit(
                            i,
                            Event::Endpoint {
                                pattern_index: hit.pattern_index,
                                strand: hit.strand,
                                end: hit.alignment.target.end,
                                right_clip,
                                score: hit.alignment.score,
                            },
                        )
                    }
                    Detail::Alignments => emit(i, Event::Match(hit.into_owned())),
                };
                if output.is_err() {
                    Continuation::Break
                } else {
                    Continuation::Continue
                }
            })?;
            output?;
            emit(i, Event::End { found: any })?;
        }
        Ok(())
    }
}

impl Match<&Alignment> {
    fn into_owned(self) -> Match {
        Match {
            pattern_index: self.pattern_index,
            text_index: self.text_index,
            strand: self.strand,
            pattern: self.pattern,
            alignment: self.alignment.clone(),
        }
    }
}
