use crate::{args::Color, input::Format, render};
use bitfront::CigarFormat;
use bitfront::affine::{self, Gap};
use bitfront::batch::{Aligner, Scoring};
use clap::{Args, ValueEnum};
use output::{Answer, Encoding, Output};
use std::ffi::OsString;
use std::io::{self, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::PathBuf;

mod batch;
mod output;
mod tsv;

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum PairFormat {
    Pretty,
    Tsv,
    Json,
    Jsonl,
    Paf,
    Cigar,
    Score,
}

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Mode {
    Global,
    Prefix,
    Suffix,
    Infix,
    Local,
}

#[derive(Args)]
pub struct Pair {
    /// Literal QUERY TARGET, or input files with a batch option. Use - for stdin once.
    #[arg(required = true, value_name = "INPUT")]
    inputs: Vec<OsString>,
    /// Pair corresponding records in two files: QUERIES TARGETS.
    #[arg(long, group = "batch")]
    pairs: bool,
    /// Compare each query in FILE... to one target record from REF.
    #[arg(long, group = "batch", value_name = "REF")]
    reference: Option<PathBuf>,
    /// Compare each query in FILE... to this literal UTF-8 target. Use - for queries on stdin.
    #[arg(long, group = "batch", value_name = "TARGET")]
    reference_string: Option<String>,
    /// Read FILE... as raw query TAB target or query_id TAB query TAB target_id TAB target.
    #[arg(long, group = "batch")]
    pairs_tsv: bool,
    /// Record format for all inputs (default: auto, separately per file).
    #[arg(long, value_enum, requires = "batch", conflicts_with = "pairs_tsv")]
    input_format: Option<Format>,
    /// Append full query and target sequences to batch TSV or JSONL, including misses.
    #[arg(long, requires = "batch")]
    include_sequences: bool,
    /// Maximum pairs per batch (default: 1024).
    #[arg(long, value_name = "N", requires = "batch")]
    batch_size: Option<NonZeroUsize>,
    /// Input storage target per batch, excluding a shared reference (default: 1048576).
    #[arg(long, value_name = "N", requires = "batch")]
    batch_bytes: Option<NonZeroUsize>,
    /// Batches: tsv (default), jsonl or paf (paths only). Literal align: pretty (default), tsv, json, cigar or score.
    #[arg(long = "output-format", value_enum)]
    format: Option<PairFormat>,
    /// Minimize cost for the full query, or maximize similarity between substrings in local mode.
    #[arg(long, value_enum, default_value_t = Mode::Global)]
    mode: Mode,
    /// Charge OPEN + length * EXTEND per gap. Mismatch and extension must be positive.
    #[arg(long, group = "penalties", value_name = "MISMATCH,OPEN,EXTEND", value_parser = numbers::<3>)]
    affine: Option<[usize; 3]>,
    /// Use the cheaper of two affine costs for each whole gap.
    #[arg(long, group = "penalties", value_name = "MISMATCH,OPEN1,EXTEND1,OPEN2,EXTEND2", value_parser = numbers::<5>)]
    two_piece: Option<[usize; 5]>,
    /// Free prefix and suffix limits for each input instead of --mode. Requires affine costs.
    #[arg(long, requires = "penalties", conflicts_with = "mode", value_name = "QPRE,QPOST,TPRE,TPOST", value_parser = numbers::<4>)]
    free_ends: Option<[usize; 4]>,
    /// Match reward for local alignment (default 2). Local penalties default to 1,0,2.
    #[arg(long = "match", value_name = "REWARD")]
    reward: Option<usize>,
    /// Inclusive maximum edit cost, except in local mode.
    #[arg(short = 'k', long, value_name = "N", conflicts_with = "min_score")]
    max_cost: Option<usize>,
    /// Inclusive minimum similarity for local alignment.
    #[arg(long, value_name = "N")]
    min_score: Option<usize>,
}

fn numbers<const N: usize>(s: &str) -> Result<[usize; N], String> {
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

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message)
}

impl Pair {
    pub fn run(
        mut self,
        score_only: bool,
        stats: bool,
        color: Color,
        threads: Option<NonZeroUsize>,
    ) -> io::Result<bool> {
        let batch = self.pairs || self.reference.is_some() || self.reference_string.is_some() || self.pairs_tsv;
        let format = self.format.unwrap_or(if batch {
            PairFormat::Tsv
        } else if score_only {
            PairFormat::Score
        } else {
            PairFormat::Pretty
        });
        if stats && !matches!(format, PairFormat::Tsv | PairFormat::Json | PairFormat::Jsonl) {
            return Err(invalid("--stats requires TSV, JSON or JSONL path output"));
        }
        if self.include_sequences && !matches!(format, PairFormat::Tsv | PairFormat::Jsonl) {
            return Err(invalid("--include-sequences requires TSV or JSONL batch output"));
        }
        let mut aligner = Aligner::new(self.scoring()?).map_err(io::Error::other)?;
        if batch {
            let format = match format {
                PairFormat::Tsv => Encoding::Tsv,
                PairFormat::Jsonl => Encoding::Json,
                PairFormat::Paf if !score_only => Encoding::Paf,
                _ => return Err(invalid("use --output-format tsv or jsonl for batches, or paf for paths")),
            };
            let output = Output {
                format,
                score_only,
                stats,
                include_sequences: self.include_sequences,
            };
            // Stdout silently discards Unix EBADF writes. A File reports a
            // misdirected read-only descriptor, including on the final flush.
            #[cfg(unix)]
            let stdout = {
                use std::os::fd::AsFd;
                std::fs::File::from(io::stdout().as_fd().try_clone_to_owned()?)
            };
            #[cfg(not(unix))]
            let stdout = io::stdout().lock();
            let mut out = BufWriter::new(stdout);
            self.stream(&mut aligner, &output, &mut out, threads)?;
            out.flush()?;
        } else {
            let [query, target] = self.inputs.as_slice() else {
                return Err(invalid("expected two literal strings: QUERY TARGET"));
            };
            let (Some(query), Some(target)) = (query.to_str(), target.to_str()) else {
                return Err(invalid("literal strings must be valid UTF-8"));
            };
            if score_only && self.format.is_some() {
                return Err(invalid("literal score-only commands do not accept --output-format"));
            }
            if matches!(format, PairFormat::Jsonl | PairFormat::Paf) {
                return Err(invalid("JSONL and PAF require a batch input"));
            }
            let (q, t) = (query.as_bytes(), target.as_bytes());
            let mut out = BufWriter::new(io::stdout().lock());
            if format == PairFormat::Score {
                let Some(score) = aligner.score(q, t).map_err(io::Error::other)? else {
                    return Ok(false);
                };
                writeln!(out, "{score}")?;
            } else {
                let Some(hit) = aligner.align(q, t).map_err(io::Error::other)? else {
                    return Ok(false);
                };
                match format {
                    PairFormat::Pretty => {
                        writeln!(
                            out,
                            "score={}  query={}..{}  target={}..{}  cigar={}",
                            hit.score,
                            hit.query.start,
                            hit.query.end,
                            hit.target.start,
                            hit.target.end,
                            hit.cigar(CigarFormat::Extended)
                        )?;
                        render::pair_rows(
                            &mut out,
                            &q[hit.query],
                            &t[hit.target],
                            &hit.runs,
                            color.enabled(&io::stdout()),
                        )?;
                    }
                    PairFormat::Cigar => writeln!(out, "{}", hit.cigar(CigarFormat::Extended))?,
                    PairFormat::Tsv | PairFormat::Json => {
                        let output = Output {
                            format: if format == PairFormat::Json { Encoding::Json } else { Encoding::Tsv },
                            score_only,
                            stats,
                            include_sequences: false,
                        };
                        output.header(&mut out, false)?;
                        output.row(&mut out, None, (q, t), &Answer::Path(Some(hit)))?;
                    }
                    _ => unreachable!(),
                }
            }
            out.flush()?;
        }
        Ok(true)
    }

    fn scoring(&self) -> io::Result<Scoring> {
        let second_gap = self.two_piece.map(|[_, _, _, open, extend]| Gap { open, extend });
        let penalties = self.affine.or_else(|| self.two_piece.map(|[m, o, e, _, _]| [m, o, e]));
        if self.mode == Mode::Local {
            if self.max_cost.is_some() {
                return Err(invalid("use --min-score instead of --max-cost in local mode"));
            }
            let min_score = self.min_score.unwrap_or(0);
            if penalties.is_none() && self.reward.is_none() {
                return Ok(Scoring::Local { min_score });
            }
            let [mismatch, open, extend] = penalties.unwrap_or([1, 0, 2]);
            return Ok(Scoring::LocalAffine {
                reward: self.reward.unwrap_or(2),
                mismatch,
                gap: Gap { open, extend },
                second_gap,
                min_score,
            });
        }
        if self.min_score.is_some() || self.reward.is_some() {
            return Err(invalid("--min-score and --match require --mode local"));
        }
        let mode = match (self.free_ends, self.mode) {
            (Some([query_prefix, query_suffix, target_prefix, target_suffix]), _) => affine::Mode::EndsFree {
                query_prefix,
                query_suffix,
                target_prefix,
                target_suffix,
            },
            (_, Mode::Global) => affine::Mode::Global,
            (_, Mode::Prefix) => affine::Mode::Prefix,
            (_, Mode::Suffix) => affine::Mode::Suffix,
            (_, Mode::Infix) => affine::Mode::Infix,
            (_, Mode::Local) => unreachable!(),
        };
        Ok(match penalties {
            None => Scoring::Levenshtein {
                mode,
                max_distance: self.max_cost,
            },
            Some([mismatch, open, extend]) => Scoring::Affine {
                mode,
                mismatch,
                gap: Gap { open, extend },
                second_gap,
                max_score: self.max_cost,
            },
        })
    }
}
