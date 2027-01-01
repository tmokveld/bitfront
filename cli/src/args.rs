use crate::diagnostic::ErrorFormat;
use crate::input::{Format, Record, Records};
use crate::pair::Pair;
use bitfront::search::{Alphabet, Mode};
use clap::builder::{PossibleValuesParser, TypedValueParser};
use clap::{Args, Parser, Subcommand, ValueEnum};
use std::io;
use std::path::{Path, PathBuf};

const SEARCH_TASKS: &str = "\
Common tasks:
  Count lines containing any listed literal, ignoring ASCII case:
    bitfront search --input-format text -i -l patterns.txt --count records input.txt
  Count all occurrences, including overlaps:
    bitfront search -p PATTERN --all --count hits input.txt
  Count occurrences per record, including records with no hits:
    bitfront search -p PATTERN --all --count hits-per-record --output-format jsonl input.txt
  Preview the first five hits without collecting the rest:
    bitfront search -p PATTERN --all --limit 5 --output-format jsonl input.txt
  Summarize the best hit per pattern per record within two edits:
    bitfront search -p PATTERN -k 2 --best --summary --output-format json input.txt";

#[derive(Parser)]
#[command(
    name = "bitfront",
    version,
    about = "Align pairs and graphs, build consensus or search FASTA, FASTQ and text",
    after_help = "\
Common tasks:
  Measure edit distance:        bitfront distance color colour
  Locate a query in a target:   bitfront align --mode infix ACGT TTACGTAA
  Estimate one byte string:     bitfront estimate reads.txt --output-format json
  Build consensus and a graph:  bitfront consensus reads.fq --graph-out reads.bfg
  Align to a graph:             bitfront graph align ref.gfa reads.fq --mode infix -j 4
  Score lines against a word:   bitfront distance --reference-string color --input-format text words.txt
  Count matching records:       bitfront search -p ACGT --count records reads.fq
  Count hits per record:        bitfront search -p ACGT --all --count hits-per-record reads.fq

Use bitfront COMMAND --help for examples or bitfront schema COMMAND for JSON options."
)]
pub struct Cli {
    /// Workers for batch alignment and search (defaults to available CPUs).
    /// Estimation and robust consensus default to one and use at most eight.
    /// Graph construction stays sequential.
    #[arg(short = 'j', long, global = true, value_name = "N")]
    pub threads: Option<std::num::NonZeroUsize>,
    /// Suppress the edit-distance histogram on stderr.
    #[arg(long, global = true)]
    pub no_stats: bool,
    /// Report usage and runtime errors on stderr as text or one JSON object.
    #[arg(long, global = true, value_enum, default_value_t = ErrorFormat::Text)]
    pub error_format: ErrorFormat,
    #[command(subcommand)]
    pub command: Command,
}

#[derive(Subcommand)]
pub enum Command {
    /// Align literal strings or record pairs and print scores, ranges and edit paths.
    #[command(after_help = "\
Common tasks:
  Locate a query and report its edit path:
    bitfront align --mode infix --output-format json ACGTAC TTACGATACGG
  Align each read to a literal target:
    bitfront align --mode infix --reference-string TTACGATACGG reads.fq
  Align files in record order:
    bitfront align --pairs queries.fa targets.fa --output-format jsonl")]
    Align {
        #[command(flatten)]
        pair: Pair,
        /// Report scores without computing edit paths.
        #[arg(long, conflicts_with = "stats")]
        score_only: bool,
        /// Append path statistics to TSV, JSON or JSONL.
        #[arg(long)]
        stats: bool,
        /// Highlight edits in pretty output. Auto respects NO_COLOR.
        #[arg(long, value_enum, default_value_t = Color::Auto)]
        color: Color,
    },
    /// Print the minimum edit cost, or maximum similarity in local mode, without traceback.
    #[command(after_help = "\
Common tasks:
  Measure the distance between two strings:
    bitfront distance color colour
  Score each text line against one word, keeping the input strings:
    bitfront distance --input-format text --reference-string color --include-sequences --output-format jsonl words.txt
  Score tab-separated pairs, reporting misses above two edits:
    bitfront distance --pairs-tsv pairs.tsv -k 2 --output-format jsonl")]
    Distance(Pair),
    /// Score or align independent reads against a fixed DAG, or convert graph files.
    #[command(subcommand)]
    Graph(crate::graph::Command),
    /// Estimate one byte string from noisy copies. It can leave the graph.
    ///
    /// The temporary graph uses input order by default. Empty reads and duplicates
    /// count. Supply 1 to 512 reads, up to 18432 bytes each, 131072 total, and up
    /// to 4 MiB of decoded input including headers and quality. Graph size limits
    /// also apply. Use consensus for a supported walk and traversal counts.
    #[command(after_help = "\
Examples:
  bitfront estimate reads.txt --output-format json
  bitfront estimate reads.fq --affine 2,2,1 > estimate.fa
  bitfront estimate reads.txt --order diverse -j 4

Shared errors, repeats and conflicting copies can mislead the estimate.")]
    Estimate(crate::consensus::Estimate),
    /// Build a progressive graph and report a supported consensus.
    ///
    /// Add each read once. The diverse order buffers up to 512 reads, 18432 bytes
    /// each, 131072 total and 4 MiB of decoded input. Only robust uses -j to fit
    /// observations. Graph construction stays sequential.
    #[command(after_help = "\
Examples:
  bitfront consensus reads.fq --msa-out alignment.fa --graph-out reads.bfg > consensus.fa
  bitfront consensus reads.fq --paths-out paths.jsonl --output-format json
  bitfront consensus reads.fq --order diverse --affine 2,2,1 --method robust
  bitfront consensus reads.fq --method heaviest_path
  bitfront consensus reads.txt --method robust --output-format json
  bitfront consensus reads.fq --method weighted --edge-weight 2 --node-weight -1 --min-edge-support 3

Read order matters. Early outliers can distort the graph.
Use a distinct new path for each side file. For a literal dash, select --msa-format jsonl.")]
    Consensus(crate::consensus::Consensus),
    /// Write ordered hits, per-record counts or totals across all input records.
    #[command(after_help = SEARCH_TASKS)]
    Search {
        #[command(flatten)]
        search: Search,
        /// Count selected hits, matching records, or hits per input record (including zeros).
        #[arg(long, value_enum, conflicts_with_all = ["summary", "matches", "output", "invert", "limit", "sam"])]
        count: Option<Count>,
        /// Report total records, matched records, hits and hits by edit cost.
        #[arg(long, conflicts_with_all = ["matches", "output", "invert", "limit", "sam"])]
        summary: bool,
        /// Hits and hits-per-record: tsv (default) or jsonl. Totals and summaries: text (default) or json.
        #[arg(long, value_enum)]
        output_format: Option<SearchFormat>,
    },
    /// Show matches in context on stderr, optionally saving hits and records.
    Grep {
        #[command(flatten)]
        search: Search,
        /// Format of --matches output (default: tsv).
        #[arg(long, value_enum, requires = "matches")]
        output_format: Option<HitFormat>,
        /// Number of flanking bytes on each side of a hit.
        #[arg(short = 'C', long, default_value_t = 20)]
        context: usize,
        /// Highlight edits on stderr. Auto respects NO_COLOR.
        #[arg(long, value_enum, default_value_t = Color::Auto)]
        color: Color,
    },
    /// Copy selected records to stdout or -o FILE, preserving input formatting.
    Filter {
        #[command(flatten)]
        search: Search,
        /// Format of --matches output (default: tsv).
        #[arg(long, value_enum, requires = "matches")]
        output_format: Option<HitFormat>,
    },
    /// Filter plain text lines by edit distance, even when lines start with > or @.
    Agrep {
        pattern: String,
        /// Inclusive edit cutoff, less than the pattern length in bytes.
        k: usize,
        /// Ignore ASCII case.
        #[arg(short = 'i', long)]
        ignore_case: bool,
        #[command(flatten)]
        selection: Selection,
        /// Text files, optionally gzipped. Omit or use - for stdin.
        paths: Vec<PathBuf>,
    },
    /// Print the CLI schema as JSON, optionally restricted to one subcommand.
    Schema {
        /// Subcommand name, such as search or align.
        command: Option<String>,
        /// Nested action, for example align in schema graph align.
        action: Option<String>,
    },
}

#[derive(Clone, Copy, ValueEnum)]
pub enum Count {
    Hits,
    Records,
    HitsPerRecord,
}

#[derive(Clone, Copy, ValueEnum)]
pub enum SearchFormat {
    Tsv,
    Jsonl,
    Text,
    Json,
}

#[derive(Clone, Copy, Default, PartialEq, Eq, ValueEnum)]
pub enum HitFormat {
    #[default]
    Tsv,
    Jsonl,
}

#[derive(Clone, Copy, ValueEnum)]
pub enum Color {
    Auto,
    Always,
    Never,
}

impl Color {
    pub fn enabled(self, stream: &impl io::IsTerminal) -> bool {
        match self {
            Self::Always => true,
            Self::Never => false,
            Self::Auto => stream.is_terminal() && std::env::var_os("NO_COLOR").is_none(),
        }
    }
}

#[derive(Args)]
#[group(skip)]
pub struct Search {
    #[command(flatten)]
    pub input: Input,
    #[command(flatten)]
    pub hits: Hits,
    #[command(flatten)]
    pub selection: Selection,
    /// Write hits to a new file or "-" for stdout.
    #[arg(long, num_args = 0..=1, default_missing_value = "-", value_name = "FILE")]
    pub matches: Option<PathBuf>,
    /// Orient hit regions and CIGARs along the reference instead of the pattern.
    #[arg(long)]
    pub sam: bool,
}

#[derive(Args)]
pub struct Selection {
    /// Keep only records with no matching pattern.
    #[arg(short = 'v', long)]
    pub invert: bool,
    /// Write selected records to a new file or "-" for stdout.
    #[arg(short, long, num_args = 0..=1, default_missing_value = "-", value_name = "FILE")]
    pub output: Option<PathBuf>,
    /// Stop after N hits (search/grep) or selected records (filter/agrep), across files.
    #[arg(long, value_name = "N")]
    pub limit: Option<std::num::NonZeroUsize>,
}

#[derive(Args, Default)]
pub struct Hits {
    /// Report one best hit per pattern and record, preferring forward on ties.
    #[arg(long, conflicts_with_all = ["all", "all_alignments"])]
    best: bool,
    /// Report every qualifying end, including overlaps. Default: rightmost end of each local minimum.
    #[arg(long)]
    all: bool,
    /// Enumerate distinct alignment paths within the cutoff (potentially exponential).
    #[arg(long, conflicts_with = "all")]
    all_alignments: bool,
}

impl Hits {
    pub fn mode(&self) -> Mode {
        if self.best {
            Mode::Best
        } else if self.all_alignments {
            Mode::Alignments
        } else if self.all {
            Mode::All
        } else {
            Mode::Minima
        }
    }
}

#[derive(Args)]
#[group(required = true, multiple = false)]
struct Source {
    /// Inline pattern. Repeat for multiple queries.
    #[arg(short, long)]
    pattern: Vec<String>,
    /// Read one pattern per line.
    #[arg(short = 'l', long, value_name = "FILE")]
    pattern_file: Option<PathBuf>,
    /// Read named patterns from FASTA.
    #[arg(short = 'f', long, value_name = "FILE")]
    pattern_fasta: Option<PathBuf>,
}

#[derive(Args)]
pub struct Input {
    #[command(flatten)]
    source: Source,
    /// Inclusive edit cutoff, less than every pattern length in bytes.
    #[arg(short = 'k', long, default_value_t = 0)]
    pub k: usize,
    /// Input format. Auto recognizes > and @ headers; otherwise reads lines.
    #[arg(long = "input-format", value_enum, default_value_t = Format::Auto)]
    pub format: Format,
    /// FASTA/FASTQ matching: IUPAC ambiguity codes, ACGT-only queries or literal bytes.
    #[arg(short = 'a', long, default_value = "iupac", value_parser = alphabet())]
    pub alphabet: Alphabet,
    /// Allow pattern overhangs at record edges. Charge floor(COST * bytes) per side, 0 to 1.
    #[arg(long, value_name = "COST", value_parser = fraction)]
    pub overhang: Option<f32>,
    /// Maximum number of clipped pattern bytes per side.
    #[arg(long, value_name = "N", requires = "overhang")]
    pub max_overhang: Option<usize>,
    /// Maximum fraction of N bases in a matched target span (IUPAC only).
    #[arg(long, default_value_t = 0.2, value_parser = fraction)]
    pub max_n_frac: f32,
    /// Search only the forward strand in FASTA/FASTQ. Text is always forward.
    #[arg(long)]
    pub no_rc: bool,
    /// Ignore ASCII case in text. FASTA/FASTQ always ignore ASCII case.
    #[arg(short = 'i', long)]
    pub ignore_case: bool,
    /// Input files, optionally gzipped. Omit or use - for stdin.
    pub paths: Vec<PathBuf>,
}

fn alphabet() -> impl TypedValueParser<Value = Alphabet> {
    PossibleValuesParser::new(["iupac", "dna", "literal"]).map(|name| match name.as_str() {
        "iupac" => Alphabet::Iupac,
        "dna" => Alphabet::Dna,
        "literal" => Alphabet::Literal,
        _ => unreachable!(),
    })
}

fn fraction(s: &str) -> Result<f32, &'static str> {
    s.parse::<f32>()
        .ok()
        .filter(|n| (0.0..=1.0).contains(n))
        .ok_or("expected a fraction from 0 to 1")
}

pub struct Pattern {
    pub id: String,
    pub bytes: Vec<u8>,
}

impl Input {
    pub fn text(pattern: String, k: usize, ignore_case: bool, paths: Vec<PathBuf>) -> Self {
        Self {
            source: Source {
                pattern: vec![pattern],
                pattern_file: None,
                pattern_fasta: None,
            },
            k,
            format: Format::Text,
            alphabet: Alphabet::Literal,
            overhang: None,
            max_overhang: None,
            max_n_frac: 1.0,
            no_rc: true,
            ignore_case,
            paths,
        }
    }

    pub fn patterns(&mut self) -> io::Result<Vec<Pattern>> {
        if self.paths.is_empty() {
            self.paths.push("-".into());
        }
        let source = &mut self.source;
        let file = source
            .pattern_fasta
            .as_ref()
            .map(|p| (p, Format::Fasta))
            .or_else(|| source.pattern_file.as_ref().map(|p| (p, Format::Text)));
        let stdin = Path::new("-");
        if self.paths.iter().filter(|p| p.as_path() == stdin).count()
            + usize::from(file.is_some_and(|(p, _)| p == stdin))
            > 1
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "stdin can be read only once",
            ));
        }
        let mut patterns = Vec::new();
        if let Some((path, format)) = file {
            let mut records = Records::open(path, format).map_err(|e| at(path, e))?;
            let mut record = Record::default();
            while records.next(&mut record, false).map_err(|e| at(path, e))? {
                patterns.push(Pattern {
                    id: record.id,
                    bytes: record.data,
                });
                record = Record::default();
            }
        } else {
            let single = source.pattern.len() == 1;
            for (i, text) in source.pattern.drain(..).enumerate() {
                let id = if single {
                    "pattern".into()
                } else {
                    format!("pattern{}", i + 1)
                };
                patterns.push(Pattern {
                    id,
                    bytes: text.into_bytes(),
                });
            }
        }
        if patterns.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "pattern file is empty",
            ));
        }
        for p in &patterns {
            if p.bytes.len() <= self.k {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "pattern {}: -k must be less than pattern length ({} bytes)",
                        p.id,
                        p.bytes.len()
                    ),
                ));
            }
        }
        Ok(patterns)
    }
}

pub fn numbers<const N: usize>(s: &str) -> Result<[usize; N], String> {
    let invalid = || format!("expected {N} comma-separated nonnegative integers");
    let mut fields = s.split(',');
    let mut values = [0; N];
    for value in &mut values {
        *value = fields.next().and_then(|s| s.parse().ok()).ok_or_else(invalid)?;
    }
    if fields.next().is_some() {
        return Err(invalid());
    }
    Ok(values)
}

pub fn at(path: &Path, error: io::Error) -> io::Error {
    io::Error::new(error.kind(), format!("{}: {error}", path.display()))
}

#[test]
fn skill_inline_options_are_public() {
    use clap::CommandFactory;

    // Console examples run in the integration suite. Inline commands use
    // bare arguments so Clap can also check option placement and conflicts.
    let mut cli = Cli::command();
    cli.build();
    let mut names = std::collections::HashSet::new();
    for command in std::iter::once(&cli)
        .chain(cli.get_subcommands())
        .chain(cli.get_subcommands().flat_map(|c| c.get_subcommands()))
    {
        for arg in command.get_arguments().filter(|arg| !arg.is_hide_set()) {
            if let Some(long) = arg.get_long() {
                names.insert(format!("--{long}"));
            }
            if let Some(short) = arg.get_short() {
                names.insert(format!("-{short}"));
            }
        }
    }
    let skill = include_str!("../../skills/bitfront/SKILL.md");
    for prose in skill.split("```").step_by(2) {
        for code in prose.split('`').skip(1).step_by(2) {
            for part in code.split(" | ") {
                if part.starts_with("bitfront ") {
                    Cli::try_parse_from(part.split_ascii_whitespace())
                        .unwrap_or_else(|error| panic!("invalid skill command `{part}`: {error}"));
                } else if part != code {
                    continue; // Options of other pipeline stages belong to those tools.
                }
                for word in part.split_ascii_whitespace() {
                    if word.starts_with('-') && word != "-" {
                        assert!(names.contains(word), "unknown skill option: {word} in `{code}`");
                    }
                }
            }
        }
    }
}
