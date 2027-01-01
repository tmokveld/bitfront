use super::codec_error;
use crate::{input::Record, line};
use bitfront::{
    CigarFormat,
    graph::{Placement, Strand, StrandPlacement, StrandScore, batch::Mode, io::Target},
};
use clap::ValueEnum;
use std::io::{self, Write};

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Output {
    Tsv,
    Jsonl,
    Gaf,
}

pub(super) enum Answer {
    Score(Option<usize>),
    Path(Option<Placement>),
    StrandScore(Option<StrandScore>),
    StrandPath(Option<StrandPlacement>),
}

impl Output {
    pub(super) fn header(
        self,
        out: &mut impl Write,
        paths: bool,
        stranded: bool,
    ) -> io::Result<()> {
        self.columns(out, paths, stranded)?;
        if self == Self::Tsv {
            writeln!(out)?;
        }
        Ok(())
    }

    pub(super) fn columns(
        self,
        out: &mut impl Write,
        paths: bool,
        stranded: bool,
    ) -> io::Result<()> {
        if self == Self::Tsv {
            write!(
                out,
                "query_index\tquery_id\tquery_length\tobjective\tstatus\tscore"
            )?;
            if stranded {
                out.write_all(b"\tstrand")?;
            }
            if paths {
                write!(
                    out,
                    "\tquery_start\tquery_end\tstart_cut\tend_cut\twalk\tcigar"
                )?;
            }
        }
        Ok(())
    }

    pub(super) fn row(
        self,
        out: &mut impl Write,
        mode: Mode,
        target: &Target,
        index: u64,
        query: &Record,
        answer: &Answer,
    ) -> io::Result<()> {
        if self == Self::Gaf {
            let wrote = match answer {
                Answer::Path(p) => target.write_gaf(out, &query.id, &query.data, p.as_ref()),
                Answer::StrandPath(p) => {
                    target.write_stranded_gaf(out, &query.id, &query.data, p.as_ref())
                }
                _ => unreachable!("GAF requires graph align"),
            };
            return wrote.map(|_| ()).map_err(codec_error);
        }
        self.fields(out, mode, index, query, answer)?;
        self.finish(out)
    }

    pub(super) fn fields(
        self,
        out: &mut impl Write,
        mode: Mode,
        index: u64,
        query: &Record,
        answer: &Answer,
    ) -> io::Result<()> {
        // The ordinary placement always stays in its solver frame. Use the
        // wrapper's original interval for both tabular formats.
        let (score, hit, range) = match answer {
            Answer::Score(score) => (*score, None, None),
            Answer::StrandScore(s) => (s.map(|s| s.score), None, None),
            Answer::Path(p) => {
                let p = p.as_ref();
                (
                    p.map(|p| p.alignment.score),
                    p,
                    p.map(|p| &p.alignment.query),
                )
            }
            Answer::StrandPath(p) => {
                let p = p.as_ref();
                (
                    p.map(StrandPlacement::score),
                    p.map(|p| &p.oriented),
                    p.map(|p| &p.query),
                )
            }
        };
        let objective = match mode {
            Mode::Global => "global",
            Mode::Prefix => "prefix",
            Mode::Infix => "infix",
            Mode::Overlap(_) => "overlap",
            Mode::Local { .. } => "local",
        };
        let status = if score.is_some() { "ok" } else { "miss" };
        let length = query.data.len();
        let json = self == Self::Jsonl;
        if json {
            write!(out, r#"{{"query_index":{index},"query_id":"#)?;
            line::json_string(out, &query.id)?;
            write!(
                out,
                r#","query_length":{length},"objective":"{objective}","status":"{status}""#
            )?;
        } else {
            write!(out, "{index}\t")?;
            line::field(out, query.id.as_bytes())?;
            write!(out, "\t{length}\t{objective}\t{status}")?;
        }
        line::nullable(out, json, "score", score)?;
        let sign = |strand| match (json, strand) {
            (true, Strand::Forward) => r#""+""#,
            (true, Strand::Reverse) => r#""-""#,
            (false, Strand::Forward) => "+",
            (false, Strand::Reverse) => "-",
        };
        match answer {
            Answer::StrandScore(s) => {
                line::nullable(out, json, "strand", s.map(|s| sign(s.strand)))?
            }
            Answer::StrandPath(p) => {
                line::nullable(out, json, "strand", p.as_ref().map(|p| sign(p.strand)))?
            }
            _ => {}
        }
        if matches!(answer, Answer::Path(_) | Answer::StrandPath(_)) {
            line::nullable(out, json, "query_start", range.map(|q| q.start))?;
            line::nullable(out, json, "query_end", range.map(|q| q.end))?;
            line::nullable(out, json, "start_cut", hit.map(|p| p.start))?;
            line::nullable(out, json, "end_cut", hit.map(|p| p.end))?;
            if let Some(p) = hit {
                out.write_all(if json { b",\"walk\":" } else { b"\t" })?;
                serde_json::to_writer(&mut *out, &p.alignment.walk)?;
                let cigar = p.cigar(CigarFormat::Extended);
                if json {
                    write!(out, ",\"cigar\":\"{cigar}\"")?;
                } else {
                    write!(out, "\t{cigar}")?;
                }
            } else {
                line::nullable(out, json, "walk", None::<usize>)?;
                line::nullable(out, json, "cigar", None::<usize>)?;
            }
        }
        Ok(())
    }

    pub(super) fn finish(self, out: &mut impl Write) -> io::Result<()> {
        if self == Self::Jsonl {
            out.write_all(b"}")?;
        }
        writeln!(out)
    }
}
