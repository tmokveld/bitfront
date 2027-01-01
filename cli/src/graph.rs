//! One immutable graph per invocation. Only independent queries enter Rayon.

use crate::{
    args::{HitFormat, at, numbers},
    diagnostic::record,
    input::{Format, Record, Records, Source},
};
use bitfront::{
    affine::Gap,
    graph::{
        FreeEnds, StrandError, StrandPolicy,
        batch::{Aligner, Mode, Scoring, placement_window},
        io::{Error, Target},
    },
};
use clap::{Args, Subcommand, ValueEnum};
use output::{Answer, Output};
use std::{
    io::{self, Write},
    num::NonZeroUsize,
    path::{Path, PathBuf},
};

mod output;
pub(crate) mod report;
pub(crate) mod support;
use report::Report;
use support::FilterOption;

#[derive(Subcommand)]
pub enum Command {
    /// Print one score or miss per query without computing a path.
    #[command(
        after_help = "Example: bitfront graph score ref.bfg reads.fa --mode local --min-score 12 --strand both --strand-evidence --output-format jsonl"
    )]
    Score {
        #[command(flatten)]
        batch: Batch,
        /// Include each requested strand's status and score, tie and margin. No traceback.
        #[arg(long)]
        strand_evidence: bool,
        /// One row per query in input order, including misses.
        #[arg(long, value_enum, default_value_t = HitFormat::Tsv)]
        output_format: HitFormat,
    },
    /// Report scores, query ranges, stable graph cuts, walks and extended CIGARs.
    #[command(after_help = "\
Examples:
  bitfront graph align ref.gfa reads.fq --mode infix --strand both --output-format gaf -j 4
  bitfront graph align reads.bfg queries.fa --mode local --min-score 12 --output-format jsonl
  bitfront graph align ref.gfa reads.fa --strand reverse --free-ends 0,2,0,0
  bitfront graph align ref.gfa reads.fa --strand both --strand-evidence --alternative")]
    Align {
        #[command(flatten)]
        batch: Batch,
        /// Add per-strand status and score, tie and margin. TSV and JSONL only.
        #[arg(long)]
        strand_evidence: bool,
        /// Also find the best different charged walk, including on the winning strand.
        /// This runs an additional exact search. TSV and JSONL only.
        #[arg(long)]
        alternative: bool,
        /// TSV and JSONL keep all queries. GAF omits misses and hits without paired residues.
        #[arg(long, value_enum, default_value_t = Output::Tsv)]
        output_format: Output,
    },
    /// Count one placement per read on the fixed graph. Report totals, vertices and edges.
    #[command(
        after_help = "Example: bitfront graph support ref.gfa reads.fa --mode infix --strand both --filter exclude-ties --output-format jsonl"
    )]
    Support {
        #[command(flatten)]
        batch: Batch,
        /// Count paired winners or exclude ties. Strand filters require --strand both.
        /// Walk filters request a separate exact search for a different walk.
        #[arg(long, value_enum, default_value_t = FilterOption::Canonical)]
        filter: FilterOption,
        /// Print one summary, then all byte vertices and edges in stable ID order.
        #[arg(long, value_enum, default_value_t = HitFormat::Tsv)]
        output_format: HitFormat,
    },
    /// Convert a forward GFA1 graph or frozen binary target to stdout.
    #[command(
        after_help = "Example: bitfront graph convert ref.gfa --output-format snapshot > ref.bfg"
    )]
    Convert {
        #[command(flatten)]
        input: GraphInput,
        /// Use a snapshot for arbitrary labels, internal endpoints or empty paths.
        #[arg(long, value_enum)]
        output_format: GraphFormat,
    },
}

#[derive(Clone, Copy, ValueEnum)]
pub enum GraphFormat {
    Gfa,
    Snapshot,
}

#[derive(Clone, Copy, ValueEnum)]
enum Detection {
    Auto,
    Gfa,
    Snapshot,
}

#[derive(Args)]
pub struct GraphInput {
    /// Forward GFA1 (+/+ links with 0M) or BFG snapshot, optionally gzipped. Use - for stdin.
    graph: PathBuf,
    /// Graph input encoding. Auto recognizes snapshots by the first byte after decompression.
    #[arg(long, value_enum, default_value_t = Detection::Auto)]
    graph_format: Detection,
}

#[derive(Clone, Copy, PartialEq, ValueEnum)]
enum Objective {
    Global,
    Prefix,
    Infix,
    Overlap,
    Local,
}

#[derive(Clone, Copy, ValueEnum)]
enum QueryStrand {
    Forward,
    Reverse,
    Both,
}

impl From<QueryStrand> for StrandPolicy {
    fn from(value: QueryStrand) -> Self {
        match value {
            QueryStrand::Forward => Self::Forward,
            QueryStrand::Reverse => Self::Reverse,
            QueryStrand::Both => Self::Both,
        }
    }
}

#[derive(Args)]
pub struct Batch {
    #[command(flatten)]
    input: GraphInput,
    /// FASTA, FASTQ or text files, optionally gzipped. Use - for stdin once. Quality is ignored.
    #[arg(required = true, value_name = "READS")]
    reads: Vec<PathBuf>,
    /// Record format for queries. Auto detects each file separately.
    #[arg(long, value_enum, default_value_t = Format::Auto)]
    input_format: Format,
    /// Minimize cost (default global), or maximize similarity in local mode.
    #[arg(long, value_enum)]
    mode: Option<Objective>,
    /// Query strand. Omit for forward. Explicit values or reports add strand to
    /// per-query TSV and JSONL. Reverse and both require IUPAC DNA (no U), preserve
    /// case and compare literally. Forward wins ties. The graph always runs forward.
    #[arg(long, value_enum)]
    strand: Option<QueryStrand>,
    /// Overlap allowances in original query and forward graph bytes. Implies --mode overlap.
    #[arg(long, value_name = "QPRE,QPOST,GPRE,GPOST", value_parser = numbers::<4>)]
    free_ends: Option<[usize; 4]>,
    /// Mismatch and OPEN + length * EXTEND per gap. Default 2,5,1 or 1,0,2 for local.
    #[arg(long, group = "penalties", value_name = "MISMATCH,OPEN,EXTEND", value_parser = numbers::<3>)]
    affine: Option<[usize; 3]>,
    /// Charge the cheaper price per whole gap. Mismatch and extensions must be positive.
    #[arg(long, group = "penalties", value_name = "MISMATCH,OPEN1,EXTEND1,OPEN2,EXTEND2", value_parser = numbers::<5>)]
    two_piece: Option<[usize; 5]>,
    /// Positive reward per match, local only (default 2).
    #[arg(long = "match", value_name = "REWARD")]
    reward: Option<usize>,
    /// Inclusive maximum cost for all modes except local.
    #[arg(short = 'k', long, value_name = "N", conflicts_with = "min_score")]
    max_cost: Option<usize>,
    /// Inclusive minimum similarity, local only.
    #[arg(long, value_name = "N")]
    min_score: Option<usize>,
    /// Maximum queries per batch.
    #[arg(long, value_name = "N", default_value = "1024")]
    batch_size: NonZeroUsize,
    /// Query buffer storage target per batch, excluding the shared graph.
    #[arg(long, value_name = "N", default_value = "1048576")]
    batch_bytes: NonZeroUsize,
}

pub fn codec_error(error: Error) -> io::Error {
    match error {
        Error::Io(e) => e,
        _ => io::Error::new(io::ErrorKind::InvalidData, error),
    }
}

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message)
}

impl Command {
    pub fn run(self, threads: Option<NonZeroUsize>) -> io::Result<bool> {
        let mut out = crate::batch_stdout()?;
        match self {
            Self::Score {
                batch,
                strand_evidence,
                output_format,
            } => {
                let output = match output_format {
                    HitFormat::Tsv => Output::Tsv,
                    HitFormat::Jsonl => Output::Jsonl,
                };
                if strand_evidence {
                    batch.report(&mut out, threads, output, Report::Scores)?;
                } else {
                    batch.run(&mut out, threads, output, false)?;
                }
            }
            Self::Align {
                batch,
                output_format,
                strand_evidence,
                alternative,
            } => match (strand_evidence, alternative) {
                (false, false) => batch.run(&mut out, threads, output_format, true)?,
                (true, false) => batch.report(&mut out, threads, output_format, Report::Paths)?,
                (false, true) => {
                    batch.report(&mut out, threads, output_format, Report::Alternative)?
                }
                (true, true) => batch.report(&mut out, threads, output_format, Report::Both)?,
            },
            Self::Support {
                batch,
                filter,
                output_format,
            } => batch.support(&mut out, threads, filter, output_format)?,

            Self::Convert {
                input,
                output_format,
            } => {
                let target = input.read()?;
                match output_format {
                    GraphFormat::Gfa => target.write_gfa(&mut out),
                    GraphFormat::Snapshot => target.write_snapshot(&mut out),
                }
                .map_err(codec_error)?;
            }
        }
        out.flush()?;
        Ok(true)
    }
}

// Keep the typed location for --error-format json even after adding the path.
#[derive(Debug)]
pub(crate) struct ReadError {
    pub(crate) path: PathBuf,
    pub(crate) error: Error,
}

impl std::fmt::Display for ReadError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.path.display(), self.error)
    }
}

impl std::error::Error for ReadError {}

impl GraphInput {
    fn read(&self) -> io::Result<Target> {
        let input = Source::open(&self.graph)
            .and_then(Source::bytes)
            .map_err(|e| at(&self.graph, e))?;
        match self.graph_format {
            Detection::Auto => Target::read(input),
            Detection::Gfa => Target::read_gfa(input),
            Detection::Snapshot => Target::read_snapshot(input),
        }
        .map_err(|error| match error {
            Error::Io(e) => at(&self.graph, e),
            _ => io::Error::new(
                io::ErrorKind::InvalidData,
                ReadError {
                    path: self.graph.clone(),
                    error,
                },
            ),
        })
    }
}

impl AsRef<[u8]> for Record {
    fn as_ref(&self) -> &[u8] {
        &self.data
    }
}

impl Batch {
    fn scoring(&self) -> io::Result<Scoring> {
        let mode = match (self.mode, self.free_ends) {
            (None | Some(Objective::Global), None) => Mode::Global,
            (Some(Objective::Prefix), None) => Mode::Prefix,
            (Some(Objective::Infix), None) => Mode::Infix,
            (Some(Objective::Local), None) => Mode::Local {
                reward: self.reward.unwrap_or(2),
            },
            (
                None | Some(Objective::Overlap),
                Some([query_prefix, query_suffix, graph_prefix, graph_suffix]),
            ) => Mode::Overlap(FreeEnds {
                query_prefix,
                query_suffix,
                graph_prefix,
                graph_suffix,
            }),
            (Some(Objective::Overlap), None) => {
                return Err(invalid("--mode overlap requires --free-ends"));
            }
            (_, Some(_)) => return Err(invalid("--free-ends requires overlap or no --mode")),
        };
        let local = matches!(mode, Mode::Local { .. });
        if local && self.max_cost.is_some() {
            return Err(invalid(
                "--mode local uses --min-score instead of --max-cost",
            ));
        }
        if !local && (self.reward.is_some() || self.min_score.is_some()) {
            return Err(invalid("--match and --min-score require --mode local"));
        }
        let [mismatch, open, extend] = self
            .affine
            .or_else(|| self.two_piece.map(|[m, o, e, _, _]| [m, o, e]))
            .unwrap_or(if local { [1, 0, 2] } else { [2, 5, 1] });
        Ok(Scoring {
            mode,
            mismatch,
            gap: Gap { open, extend },
            second_gap: self
                .two_piece
                .map(|[_, _, _, open, extend]| Gap { open, extend }),
            bound: self.max_cost.or(self.min_score),
        })
    }

    fn prepare(&self, threads: Option<NonZeroUsize>) -> io::Result<(Scoring, Aligner, Target)> {
        let stdin = Path::new("-");
        if self
            .reads
            .iter()
            .chain([&self.input.graph])
            .filter(|p| *p == stdin)
            .count()
            > 1
        {
            return Err(invalid("stdin can be read only once"));
        }
        let scoring = self.scoring()?;
        let aligner =
            Aligner::new(scoring).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        if self.input.graph == stdin {
            // Diagnose a missing first query file even if the graph pipe is idle.
            let first = &self.reads[0];
            first.metadata().map_err(|e| record(first, "query", 0, e))?;
        }
        let target = self.input.read()?;
        crate::configure_threads(threads)?;
        Ok((scoring, aligner, target))
    }

    fn run(
        &self,
        out: &mut impl Write,
        threads: Option<NonZeroUsize>,
        output: Output,
        paths: bool,
    ) -> io::Result<()> {
        let (scoring, mut aligner, target) = self.prepare(threads)?;
        let policy = self.strand.map(StrandPolicy::from);
        output.header(out, paths, policy.is_some())?;
        self.records(out, |out, slots, index| {
            let emit = |i: usize, answer: Answer| {
                output.row(out, scoring.mode, &target, *index, &slots[i], &answer)?;
                *index = index
                    .checked_add(1)
                    .ok_or_else(|| invalid("too many queries"))?;
                Ok::<_, io::Error>(())
            };
            let dag = target.dag();
            let groups = || slots.chunks(placement_window(dag));
            match (paths, policy) {
                (true, None) => deliver(
                    groups().flat_map(|q| aligner.align_batch(q, dag)),
                    Answer::Path,
                    emit,
                ),
                (false, None) => deliver(aligner.score_batch(slots, dag), Answer::Score, emit),
                (true, Some(p)) => deliver(
                    groups().flat_map(|q| aligner.strands(p).align_batch(q, dag)),
                    Answer::StrandPath,
                    emit,
                ),
                (false, Some(p)) => deliver(
                    aligner.strands(p).score_batch(slots, dag),
                    Answer::StrandScore,
                    emit,
                ),
            }
        })
    }

    // Every consumer drains a valid prefix and flushes before a later
    // input failure can be reported. Keep one input buffer across files.
    fn records<W: Write>(
        &self,
        out: &mut W,
        mut consume: impl FnMut(&mut W, &[Record], &mut u64) -> io::Result<()>,
    ) -> io::Result<()> {
        let mut index = 0u64;
        let mut slots = Vec::new();
        for path in &self.reads {
            let mut reader = Records::open(path, self.input_format)
                .map_err(|e| record(path, "query", index, e))?;
            loop {
                let mut n = 0;
                let mut bytes = 0usize;
                let end = loop {
                    if n == slots.len() {
                        slots.push(Record::default());
                    }
                    match reader.next(&mut slots[n], false) {
                        Ok(true) => {}
                        end => break end,
                    }
                    bytes = bytes.saturating_add(slots[n].storage());
                    n += 1;
                    if n == self.batch_size.get() || bytes >= self.batch_bytes.get() {
                        break Ok(true);
                    }
                };
                // Drain the valid prefix in order. A compute or GAF error at
                // an earlier index takes precedence over a late parse failure.
                slots.truncate(n);
                if n != 0 {
                    let result = consume(out, &slots, &mut index);
                    out.flush()?;
                    result.map_err(|e| record(path, "query", index, e))?;
                    if slots[n - 1].storage() >= self.batch_bytes.get() {
                        slots.pop();
                    }
                }
                if !end.map_err(|e| record(path, "query", index, e))? {
                    break;
                }
            }
        }
        Ok(())
    }
}

fn alignment_error(error: StrandError) -> io::Error {
    match error {
        e @ StrandError::InvalidDna { .. } => io::Error::new(io::ErrorKind::InvalidData, e),
        StrandError::Alignment(e) => io::Error::other(e),
    }
}

fn deliver<T, E: Into<StrandError>>(
    results: impl IntoIterator<Item = Result<Option<T>, E>>,
    answer: fn(Option<T>) -> Answer,
    mut emit: impl FnMut(usize, Answer) -> io::Result<()>,
) -> io::Result<()> {
    for (i, result) in results.into_iter().enumerate() {
        let hit = result.map_err(|e| alignment_error(e.into()))?;
        emit(i, answer(hit))?;
    }
    Ok(())
}
