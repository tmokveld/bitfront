use crate::{args::Color, render};
use bitfront::affine::{self, Gap};
use bitfront::{Cigar, CigarFormat, Run, local};
use clap::{Args, ValueEnum};
use std::io::{self, BufWriter, Write};
use std::ops::Range;

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum PairFormat {
    Pretty,
    Tsv,
    Json,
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
    /// Literal query string (case-sensitive bytes).
    query: String,
    /// Literal target string (case-sensitive bytes).
    target: String,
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
    /// Inclusive maximum edit cost, except in local mode. Exit 1 on a miss.
    #[arg(short = 'k', long, value_name = "N", conflicts_with = "min_score")]
    max_cost: Option<usize>,
    /// Inclusive minimum similarity for local alignment. Exit 1 on a miss.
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

enum Answer {
    Score(usize),
    Path {
        score: usize,
        query: Range<usize>,
        target: Range<usize>,
        runs: Vec<Run>,
    },
}

impl Pair {
    pub fn run(&self, format: PairFormat, color: Color) -> io::Result<bool> {
        let Some(answer) = self.solve(format == PairFormat::Score)? else {
            return Ok(false);
        };
        let mut out = BufWriter::new(io::stdout().lock());
        match answer {
            Answer::Score(score) => writeln!(out, "{score}")?,
            Answer::Path {
                score,
                query,
                target,
                runs,
            } => {
                let (qs, qe) = (query.start, query.end);
                let (ts, te) = (target.start, target.end);
                let cigar = Cigar::from_runs(&runs, CigarFormat::Extended);
                match format {
                    PairFormat::Pretty => {
                        writeln!(out, "score={score}  query={qs}..{qe}  target={ts}..{te}  cigar={cigar}")?;
                        render::pair_rows(
                            &mut out,
                            &self.query.as_bytes()[query],
                            &self.target.as_bytes()[target],
                            &runs,
                            color.enabled(&io::stdout()),
                        )?;
                    }
                    PairFormat::Tsv => {
                        writeln!(out, "score\tquery_start\tquery_end\ttarget_start\ttarget_end\tcigar")?;
                        writeln!(out, "{score}\t{qs}\t{qe}\t{ts}\t{te}\t{cigar}")?;
                    }
                    // Only integers and extended CIGAR operations; no input text to escape.
                    PairFormat::Json => writeln!(
                        out,
                        r#"{{"score":{score},"query_start":{qs},"query_end":{qe},"target_start":{ts},"target_end":{te},"cigar":"{cigar}"}}"#
                    )?,
                    PairFormat::Cigar => writeln!(out, "{cigar}")?,
                    PairFormat::Score => unreachable!(),
                }
            }
        }
        out.flush()?;
        Ok(true)
    }

    fn solve(&self, score_only: bool) -> io::Result<Option<Answer>> {
        let (q, t) = (self.query.as_bytes(), self.target.as_bytes());
        let second = self.two_piece.map(|[_, _, _, open, extend]| Gap { open, extend });
        let penalties = self.affine.or_else(|| self.two_piece.map(|[m, o, e, _, _]| [m, o, e]));
        if self.mode == Mode::Local {
            if self.max_cost.is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "use --min-score instead of --max-cost in local mode",
                ));
            }
            let min = self.min_score.unwrap_or(0);
            if penalties.is_none() && self.reward.is_none() {
                return fixed_local(q, t, min, score_only).map_err(io::Error::other);
            }
            let [mismatch, open, extend] = penalties.unwrap_or([1, 0, 2]);
            let reward = self.reward.unwrap_or(2);
            let mut a = match second {
                Some(gap) => local::Aligner::two_piece(reward, mismatch, Gap { open, extend }, gap),
                None => local::Aligner::new(reward, mismatch, open, extend),
            }
            .map_err(io::Error::other)?;
            if score_only {
                return Ok(a
                    .score_at_least(q, t, min)
                    .map_err(io::Error::other)?
                    .map(Answer::Score));
            }
            return Ok(a
                .align_at_least(q, t, min)
                .map_err(io::Error::other)?
                .map(|h| Answer::Path {
                    score: h.score,
                    query: h.query,
                    target: h.target,
                    runs: h.runs,
                }));
        }
        if self.min_score.is_some() || self.reward.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "--min-score and --match require --mode local",
            ));
        }
        let Some([mismatch, open, extend]) = penalties else {
            return levenshtein(q, t, self.mode, self.max_cost, score_only).map_err(io::Error::other);
        };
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
        let mut a = match second {
            Some(gap) => affine::Aligner::two_piece(mismatch, Gap { open, extend }, gap),
            None => affine::Aligner::new(mismatch, open, extend),
        }
        .map_err(io::Error::other)?;
        let answer = affine_pair(&mut a, q, t, mode, self.max_cost, score_only);
        answer.map_err(io::Error::other)
    }
}

fn fixed_local(q: &[u8], t: &[u8], min: usize, score_only: bool) -> Result<Option<Answer>, bitfront::Error> {
    if score_only {
        return Ok(local::score_at_least(q, t, min)?.map(Answer::Score));
    }
    Ok(local::align_at_least(q, t, min)?.map(|h| Answer::Path {
        score: h.score,
        query: h.query,
        target: h.target,
        runs: h.runs,
    }))
}

fn affine_pair(
    a: &mut affine::Aligner,
    q: &[u8],
    t: &[u8],
    mode: affine::Mode,
    limit: Option<usize>,
    score_only: bool,
) -> Result<Option<Answer>, affine::Error> {
    // Without a cutoff an unrepresentable cost is an error, not a miss.
    if score_only {
        let score = match limit {
            Some(k) => a.score_at_most(q, t, mode, k)?,
            None => Some(a.score(q, t, mode)?),
        };
        return Ok(score.map(Answer::Score));
    }
    let path = match limit {
        Some(k) => a.align_at_most(q, t, mode, k)?,
        None => Some(a.align(q, t, mode)?),
    };
    Ok(path.map(|h| Answer::Path {
        score: h.score,
        query: h.query,
        target: h.target,
        runs: h.runs,
    }))
}

fn levenshtein(
    q: &[u8],
    t: &[u8],
    mode: Mode,
    limit: Option<usize>,
    score_only: bool,
) -> Result<Option<Answer>, bitfront::Error> {
    // A substitution for each shared position plus the length gap always fits.
    let k = limit.unwrap_or(q.len().max(t.len()));
    if score_only {
        let score = match mode {
            Mode::Global => bitfront::distance_at_most(q, t, k),
            Mode::Prefix => bitfront::prefix_distance_at_most(q, t, k),
            Mode::Suffix => bitfront::suffix_distance_at_most(q, t, k),
            Mode::Infix => bitfront::infix_distance_at_most(q, t, k),
            Mode::Local => unreachable!(),
        }?;
        return Ok(score.map(Answer::Score));
    }
    let path = match mode {
        Mode::Global => bitfront::align_at_most(q, t, k),
        Mode::Prefix => bitfront::prefix_align_at_most(q, t, k),
        Mode::Suffix => bitfront::suffix_align_at_most(q, t, k),
        Mode::Infix => bitfront::infix_align_at_most(q, t, k),
        Mode::Local => unreachable!(),
    }?;
    Ok(path.map(|h| Answer::Path {
        score: h.score,
        query: 0..q.len(),
        target: h.target,
        runs: h.runs,
    }))
}
