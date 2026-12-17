use crate::line;
use bitfront::batch::Alignment;
use bitfront::{AlignmentSteps, CigarFormat};
use std::fmt::Display;
use std::io::{self, Write};

pub(super) enum Answer {
    Score(Option<usize>),
    Path(Option<Alignment>),
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Encoding {
    Tsv,
    Json,
    Paf,
}

pub(super) struct Output {
    pub format: Encoding,
    pub score_only: bool,
    pub stats: bool,
    pub include_sequences: bool,
}

// One wire order for the TSV header and both row encodings. Keep integer
// counts and optional fractions in their native types for Display.
macro_rules! stat_columns {
    (counts: $($count:ident),+; fractions: $($fraction:ident),+ $(,)?) => {
        const STATS_HEADER: &str = concat!(
            $("\t", stringify!($count),)+
            $("\t", stringify!($fraction),)+
        );

        fn write_stats(
            out: &mut impl Write,
            json: bool,
            stats: Option<&bitfront::AlignmentStats>,
        ) -> io::Result<()> {
            $(field(out, json, stringify!($count), stats.map(|s| s.$count))?;)+
            $(field(out, json, stringify!($fraction), stats.and_then(|s| s.$fraction))?;)+
            Ok(())
        }
    };
}

stat_columns! {
    counts: matches, mismatches, insertions, deletions, edits, aligned_columns,
            gap_opens, insertion_runs, deletion_runs;
    fractions: identity, query_coverage, target_coverage,
}

impl Output {
    pub(super) fn header(&self, out: &mut impl Write, batch: bool) -> io::Result<()> {
        if self.format != Encoding::Tsv {
            return Ok(());
        }
        if batch {
            write!(
                out,
                "pair_index\tquery_id\ttarget_id\tquery_length\ttarget_length\tstatus\t"
            )?;
        }
        write!(out, "score")?;
        if !self.score_only {
            write!(
                out,
                "\tquery_start\tquery_end\ttarget_start\ttarget_end\tcigar"
            )?;
        }
        if self.stats {
            out.write_all(STATS_HEADER.as_bytes())?;
        }
        if self.include_sequences {
            out.write_all(b"\tquery\ttarget")?;
        }
        writeln!(out)
    }

    pub(super) fn row(
        &self,
        out: &mut impl Write,
        ids: Option<(u64, &str, &str)>,
        sequences: (&[u8], &[u8]),
        answer: &Answer,
    ) -> io::Result<()> {
        let (qlen, tlen) = (sequences.0.len(), sequences.1.len());
        let (score, hit) = match answer {
            Answer::Score(score) => (*score, None),
            Answer::Path(hit) => (hit.as_ref().map(|a| a.score), hit.as_ref()),
        };
        if self.format == Encoding::Paf {
            return match hit {
                Some(hit) => paf(out, ids.unwrap(), (qlen, tlen), hit),
                None => Ok(()),
            };
        }
        let json = self.format == Encoding::Json;
        if json {
            out.write_all(b"{")?;
        }
        if let Some((index, query, target)) = ids {
            let status = if score.is_some() { "ok" } else { "miss" };
            if json {
                write!(out, r#""pair_index":{index},"query_id":"#)?;
                json_string(out, query)?;
                write!(out, r#","target_id":"#)?;
                json_string(out, target)?;
                write!(
                    out,
                    r#","query_length":{qlen},"target_length":{tlen},"status":"{status}","#
                )?;
            } else {
                write!(out, "{index}\t")?;
                line::field(out, query.as_bytes())?;
                out.write_all(b"\t")?;
                line::field(out, target.as_bytes())?;
                write!(out, "\t{qlen}\t{tlen}\t{status}\t")?;
            }
        }
        if json {
            out.write_all(b"\"score\":")?;
        }
        number(out, json, score)?;
        if !self.score_only {
            field(out, json, "query_start", hit.map(|h| h.query.start))?;
            field(out, json, "query_end", hit.map(|h| h.query.end))?;
            field(out, json, "target_start", hit.map(|h| h.target.start))?;
            field(out, json, "target_end", hit.map(|h| h.target.end))?;
            match hit {
                Some(h) => {
                    let cigar = h.cigar(CigarFormat::Extended);
                    if json {
                        write!(out, r#","cigar":"{cigar}""#)?;
                    } else {
                        write!(out, "\t{cigar}")?;
                    }
                }
                None => field(out, json, "cigar", None::<usize>)?,
            }
        }
        if self.stats {
            let stats = hit.map(|h| h.stats(qlen, tlen));
            write_stats(out, json, stats.as_ref())?;
        }
        if self.include_sequences {
            sequence(out, json, "query", sequences.0)?;
            sequence(out, json, "target", sequences.1)?;
        }
        if json {
            out.write_all(b"}")?;
        }
        writeln!(out)
    }
}

fn sequence(out: &mut impl Write, json: bool, name: &str, bytes: &[u8]) -> io::Result<()> {
    if !json {
        out.write_all(b"\t")?;
        return line::field(out, bytes);
    }
    write!(out, r#","{name}":"#)?;
    match str::from_utf8(bytes) {
        Ok(text) => json_string(out, text),
        Err(_) => {
            write!(out, r#"null,"{name}_hex":""#)?;
            line::hex(out, bytes)?;
            out.write_all(b"\"")
        }
    }
}

fn field(
    out: &mut impl Write,
    json: bool,
    name: &str,
    value: Option<impl Display>,
) -> io::Result<()> {
    if json {
        write!(out, ",\"{name}\":")?;
    } else {
        out.write_all(b"\t")?;
    }
    number(out, json, value)
}

fn number(out: &mut impl Write, json: bool, value: Option<impl Display>) -> io::Result<()> {
    match value {
        Some(n) => write!(out, "{n}"),
        None if json => out.write_all(b"null"),
        None => out.write_all(b"."),
    }
}

fn json_string(out: &mut impl Write, value: &str) -> io::Result<()> {
    out.write_all(b"\"")?;
    let mut start = 0;
    for (i, c) in value.char_indices() {
        if c.is_control() || matches!(c, '"' | '\\' | '\u{2028}' | '\u{2029}') {
            out.write_all(&value.as_bytes()[start..i])?;
            match c {
                '"' | '\\' => write!(out, "\\{c}")?,
                _ => write!(out, "\\u{:04x}", c as u32)?,
            }
            start = i + c.len_utf8();
        }
    }
    out.write_all(&value.as_bytes()[start..])?;
    out.write_all(b"\"")
}

// Keep each name one printable ASCII token; escape the escape marker too.
fn paf_id(out: &mut impl Write, id: &str) -> io::Result<()> {
    let mut start = 0;
    for (i, b) in id.bytes().enumerate() {
        if !b.is_ascii_graphic() || matches!(b, b'%' | b'*') {
            out.write_all(&id.as_bytes()[start..i])?;
            write!(out, "%{b:02X}")?;
            start = i + 1;
        }
    }
    out.write_all(&id.as_bytes()[start..])
}

fn paf(
    out: &mut impl Write,
    (index, query, target): (u64, &str, &str),
    (qlen, tlen): (usize, usize),
    hit: &Alignment,
) -> io::Result<()> {
    let stats = hit.stats(qlen, tlen);
    // A pure gap or even two opposing gaps don't map a single residue pair.
    if stats.matches + stats.mismatches == 0 {
        return Ok(());
    }
    paf_id(out, query)?;
    write!(out, "\t{qlen}\t{}\t{}\t+\t", hit.query.start, hit.query.end)?;
    paf_id(out, target)?;
    write!(
        out,
        "\t{tlen}\t{}\t{}\t{}\t{}\t255\tcg:Z:{}",
        hit.target.start,
        hit.target.end,
        stats.matches,
        stats.aligned_columns,
        hit.cigar(CigarFormat::Extended),
    )?;
    if let Ok(edits) = u32::try_from(stats.edits) {
        write!(out, "\tNM:i:{edits}")?;
    }
    writeln!(out, "\tpi:Z:{index}")
}

#[cfg(all(test, target_pointer_width = "64"))]
mod tests {
    use super::*;
    use bitfront::{Op, Run};

    #[test]
    fn paf_keeps_large_indices_and_omits_unrepresentable_integer_tags() {
        let n = 1usize << 32;
        let path = Alignment {
            score: n,
            query: 0..n,
            target: 0..n,
            runs: vec![Run {
                op: Op::Mismatch,
                len: n,
            }],
        };
        let mut row = Vec::new();
        paf(&mut row, (u64::MAX, "q", "t"), (n, n), &path).unwrap();
        assert!(row.ends_with(b"\tcg:Z:4294967296X\tpi:Z:18446744073709551615\n"));
    }
}
