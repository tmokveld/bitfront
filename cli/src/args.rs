use crate::input::{Format, Record, Records};
use crate::pair::{Pair, PairFormat};
use bitfront::search::{Alphabet, Mode};
use clap::builder::{PossibleValuesParser, TypedValueParser};
use clap::{Args, Parser, Subcommand, ValueEnum};
use std::io;
use std::path::{Path, PathBuf};

#[derive(Parser)]
#[command(
    name = "bitfront",
    version,
    about = "Align two strings or search FASTA, FASTQ and text for approximate matches"
)]
pub struct Cli {
    /// Search workers (default: available CPUs). Use 1 for a serial reader and search.
    #[arg(short = 'j', long, global = true, value_name = "N")]
    pub threads: Option<std::num::NonZeroUsize>,
    /// Suppress the edit-distance histogram on stderr.
    #[arg(long, global = true)]
    pub no_stats: bool,
    #[command(subcommand)]
    pub command: Command,
}

#[derive(Subcommand)]
pub enum Command {
    /// Align two literal strings and print their score, ranges and edit path.
    Align {
        #[command(flatten)]
        pair: Pair,
        /// Output format. CIGAR uses =, X, I and D.
        #[arg(long, value_enum, default_value_t = PairFormat::Pretty)]
        format: PairFormat,
        /// Print just the score without computing an edit path.
        #[arg(long, conflicts_with = "format")]
        score_only: bool,
        /// Highlight edits in pretty output. Auto respects NO_COLOR.
        #[arg(long, value_enum, default_value_t = Color::Auto)]
        color: Color,
    },
    /// Print the minimum edit cost, or maximum similarity in local mode, without traceback.
    Distance(Pair),
    /// Write a TSV of matches to stdout or --matches FILE.
    Search(Search),
    /// Show matches in context on stderr, optionally saving TSV and records.
    Grep {
        #[command(flatten)]
        search: Search,
        /// Number of flanking bytes on each side of a hit.
        #[arg(short = 'C', long, default_value_t = 20)]
        context: usize,
        /// Highlight edits on stderr. Auto respects NO_COLOR.
        #[arg(long, value_enum, default_value_t = Color::Auto)]
        color: Color,
    },
    /// Copy selected records to stdout or -o FILE, preserving input formatting.
    Filter(Search),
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
pub struct Search {
    #[command(flatten)]
    pub input: Input,
    #[command(flatten)]
    pub hits: Hits,
    #[command(flatten)]
    pub selection: Selection,
    /// Write match TSV to a new file or "-" for stdout.
    #[arg(long, num_args = 0..=1, default_missing_value = "-", value_name = "FILE")]
    pub matches: Option<PathBuf>,
    /// Orient TSV regions and CIGARs along the reference instead of the pattern.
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
    #[arg(long, value_enum, default_value_t = Format::Auto)]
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

pub fn at(path: &Path, error: io::Error) -> io::Error {
    io::Error::new(error.kind(), format!("{}: {error}", path.display()))
}
