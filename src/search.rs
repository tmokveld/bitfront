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
//! # Ok::<(), std::io::Error>(())
//! ```

mod alternatives;
mod batch;
mod dna;
mod hits;
mod overhang;
mod prepare;
#[cfg(test)]
mod tests;

use crate::Alignment;
use alternatives::Alternatives;
use batch::{Hit, Panels, Plan};
use std::borrow::Cow;
use std::io;
use std::ops::{ControlFlow, Range};

pub use batch::Buffers;
pub use dna::{Alphabet, complement};
pub use hits::Mode;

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
        (n as f32 * self.cost).floor() as usize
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    Forward,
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

    fn original(self, len: usize, span: Range<usize>) -> Range<usize> {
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

/// Events arrive on the calling thread. Every record, even a miss, ends
/// with exactly one `End`, unless the visitor returns an error.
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
pub struct Searcher<'a> {
    queries: Vec<Query<'a>>,
    panels: Panels,
    classify: bool,
    k: usize,
    options: Options,
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}

impl<'a> Searcher<'a> {
    /// Compile a nonempty panel. The inclusive cutoff must be strictly less
    /// than every pattern length. Invalid alphabets, reverse complements,
    /// cutoffs and fractions return [`io::ErrorKind::InvalidInput`].
    pub fn new(patterns: &[&'a [u8]], k: usize, mut options: Options) -> io::Result<Self> {
        if patterns.is_empty() {
            return Err(invalid("empty pattern panel"));
        }
        if !(0.0..=1.0).contains(&options.max_n_frac)
            || options.overhang.is_some_and(|o| !(0.0..=1.0).contains(&o.cost))
        {
            return Err(invalid("fractions must be between 0 and 1"));
        }
        options.overhang = options.overhang.filter(|o| o.max != Some(0));
        let mut queries = Vec::with_capacity(patterns.len());
        for (i, &pattern) in patterns.iter().enumerate() {
            if pattern.len() <= k {
                return Err(invalid(format!(
                    "pattern {i}: cutoff must be less than pattern length"
                )));
            }
            let bytes = options.normalize(pattern);
            if !options.alphabet.valid(&bytes) {
                return Err(invalid(format!(
                    "pattern {i}: invalid sequence for alphabet; use literal for byte matching"
                )));
            }
            let reverse = if options.reverse_complement {
                let rc = bytes
                    .iter()
                    .rev()
                    .map(|&b| complement(b))
                    .collect::<Option<Vec<_>>>()
                    .ok_or_else(|| {
                        invalid(format!("pattern {i}: cannot reverse-complement non-DNA bytes"))
                    })?;
                (rc != *bytes).then_some(rc)
            } else {
                None
            };
            queries.push(Query { bytes, reverse });
        }
        let iupac = options.alphabet == Alphabet::Iupac;
        let classify = iupac
            && queries
                .iter()
                .any(|q| dna::canonical(&q.bytes) || q.reverse.as_deref().is_some_and(dna::canonical));
        let panels = Panels::new(&queries, k, iupac, options.overhang);
        Ok(Self {
            queries,
            panels,
            classify,
            k,
            options,
        })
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
        self.classify
    }

    /// Search one record. For very dense results use [`Self::visit_batch`].
    pub fn search(&self, text: &[u8]) -> io::Result<Vec<Match>> {
        self.search_prepared(&[prepare::one(self.options, self.classify, text)])
    }

    /// Search the Cartesian product in record order. Does not concatenate targets.
    pub fn search_many(&self, texts: &[impl AsRef<[u8]>]) -> io::Result<Vec<Match>> {
        self.search_prepared(&prepare::many(self.options, self.classify, texts))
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
    /// # Ok::<(), std::io::Error>(())
    /// ```
    pub fn search_prepared(&self, records: &[impl PreparedText]) -> io::Result<Vec<Match>> {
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
            Ok(())
        })?;
        Ok(matches)
    }

    /// Test for a match without constructing a list of hits.
    pub fn contains(&self, text: &[u8]) -> io::Result<bool> {
        let mut any = false;
        self.visit_batch(
            &[prepare::one(self.options, self.classify, text)],
            &mut Buffers::default(),
            Detail::Presence,
            |_, event| {
                if let Event::End { found } = event {
                    any = found;
                }
                Ok(())
            },
        )?;
        Ok(any)
    }

    /// Collect distinct paths at every qualifying end, regardless of the
    /// configured mode. Output can grow exponentially with the edit bound.
    pub fn search_all_alignments(&self, text: &[u8]) -> io::Result<Vec<Match>> {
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
    /// # Ok::<(), std::io::Error>(())
    /// ```
    pub fn visit_alignments(
        &self,
        text: &[u8],
        partial: bool,
        mut visit: impl FnMut(bool, Match<&Alignment>) -> Continuation,
    ) -> io::Result<ControlFlow<()>> {
        let record = prepare::one(self.options, self.classify, text);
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
    ) -> io::Result<ControlFlow<()>> {
        let candidate = plan.target(record);
        let target = dna::Target {
            max_n: candidate.max_n.map(|_| self.options.max_n_frac),
            ..candidate
        };
        let mut traversal = Alternatives::default();
        let mut lane = None;
        let mut control = ControlFlow::Continue(());
        let result = plan.deliver(&candidate, report, |hit| {
            if lane.replace(hit.lane) != Some(hit.lane) {
                traversal = Alternatives::default();
            }
            let strand = Strand::from_lane(hit.lane);
            let pattern_index = hit.lane / 2;
            let query = self.queries[pattern_index].oriented(strand == Strand::Reverse);
            control = traversal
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
                .map_err(io::Error::other)?;
            // Cancel the fallible endpoint stream immediately; distinguish our
            // request from real errors by the explicit traversal result.
            if control.is_break() {
                return Err(io::ErrorKind::Interrupted.into());
            }
            Ok(())
        });
        if control.is_continue() {
            result?;
        }
        Ok(control)
    }

    /// Stream results and record boundaries in input order. The visitor receives
    /// the zero-based record index and can stop the scan by returning an error.
    /// The reader owns normalization; `buffers` may be reused across batches.
    pub fn visit_batch(
        &self,
        records: &[impl PreparedText],
        buffers: &mut Buffers,
        detail: Detail,
        emit: impl FnMut(usize, Event) -> io::Result<()>,
    ) -> io::Result<()> {
        let mode = self.options.mode;
        let plan = self.plan((detail != Detail::Presence || mode == Mode::Alignments).then_some(mode));
        let reports = plan.search(records, buffers)?;
        self.deliver_batch(&plan, records, reports, detail, emit)
    }

    fn deliver_batch(
        &self,
        plan: &Plan<'_>,
        records: &[impl PreparedText],
        reports: &[batch::Report],
        detail: Detail,
        mut emit: impl FnMut(usize, Event) -> io::Result<()>,
    ) -> io::Result<()> {
        if self.options.mode == Mode::Alignments {
            return self.visit_alternatives(plan, records, reports, detail, emit);
        }
        for (i, record) in records.iter().enumerate() {
            let report = reports.get(i);
            let target = plan.target(record);
            // Choose the sink once per record. In particular, ordinary paths
            // don't need to construct or adjust clipped pattern coordinates.
            let found = match detail {
                Detail::Presence => plan.deliver(&target, report, |_| Ok(()))?,
                Detail::Endpoints => plan.deliver(&target, report, |hit| {
                    emit(
                        i,
                        Event::Endpoint {
                            pattern_index: hit.lane / 2,
                            strand: Strand::from_lane(hit.lane),
                            end: hit.end.min(target.text.len()),
                            right_clip: hit.end.saturating_sub(target.text.len()),
                            score: hit.score,
                        },
                    )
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
    ) -> io::Result<Match> {
        let pattern_index = hit.lane / 2;
        let strand = Strand::from_lane(hit.lane);
        let query = self.queries[pattern_index].oriented(strand == Strand::Reverse);
        let (pattern, alignment) = if let Some(o) = edge
            && (hit.end <= query.len() + self.k || hit.end > target.text.len())
        {
            let (span, alignment) =
                overhang::traceback(query, target, hit.end, hit.score, o).map_err(io::Error::other)?;
            (strand.original(query.len(), span), alignment)
        } else {
            (
                0..query.len(),
                target
                    .traceback(query, hit.end, hit.score)
                    .map_err(io::Error::other)?,
            )
        };
        Ok(Match {
            pattern_index,
            text_index,
            strand,
            pattern,
            alignment,
        })
    }

    fn visit_alternatives(
        &self,
        plan: &Plan<'_>,
        records: &[impl PreparedText],
        reports: &[batch::Report],
        detail: Detail,
        mut emit: impl FnMut(usize, Event) -> io::Result<()>,
    ) -> io::Result<()> {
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
