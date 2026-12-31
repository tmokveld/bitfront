use super::codec_error;
use crate::{input::Record, line};
use bitfront::{
    CigarFormat,
    graph::{Placement, batch::Mode, io::Target},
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
}

impl Output {
    pub(super) fn header(self, out: &mut impl Write, paths: bool) -> io::Result<()> {
        if self == Self::Tsv {
            write!(
                out,
                "query_index\tquery_id\tquery_length\tobjective\tstatus\tscore"
            )?;
            if paths {
                write!(
                    out,
                    "\tquery_start\tquery_end\tstart_cut\tend_cut\twalk\tcigar"
                )?;
            }
            writeln!(out)?;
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
        let (score, hit) = match answer {
            Answer::Score(score) => (*score, None),
            Answer::Path(p) => (p.as_ref().map(|p| p.alignment.score), p.as_ref()),
        };
        if self == Self::Gaf {
            target
                .write_gaf(out, &query.id, &query.data, hit)
                .map_err(codec_error)?;
            return Ok(());
        }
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
        if matches!(answer, Answer::Path(_)) {
            line::nullable(
                out,
                json,
                "query_start",
                hit.map(|p| p.alignment.query.start),
            )?;
            line::nullable(out, json, "query_end", hit.map(|p| p.alignment.query.end))?;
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
        if json {
            out.write_all(b"}")?;
        }
        writeln!(out)
    }
}
