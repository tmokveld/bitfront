use crate::line::{escape, field};
use bitfront::search::complement;
use bitfront::{Alignment, AlignmentSteps, Cigar, CigarFormat, Op, Run, Steps};
use owo_colors::Style;
use std::io::{self, Write};

pub struct Hit<'a> {
    pub pattern_id: &'a str,
    pub record_id: &'a str,
    pub pattern: &'a [u8],
    pub span: std::ops::Range<usize>,
    pub oriented: &'a [u8],
    pub strand: char,
    pub text: &'a [u8],
    /// Reference coordinate of text[0]. Alignment steps index the local slice.
    pub offset: usize,
    pub alignment: &'a Alignment,
}

pub fn diagnostic(error: &io::Error) -> io::Result<()> {
    // Parse errors can include untrusted record IDs, just like hits.
    let mut out = io::stderr().lock();
    field(&mut out, format!("bitfront: {error}").as_bytes())?;
    writeln!(out)
}

// Quote non-ASCII here too: alignments are byte-based, not character-based.
fn quoted(b: u8) -> bool {
    !b.is_ascii() || escape(b)
}

// A gap occupies one column. An escaped byte occupies four on *both* rows.
fn cells(out: &mut impl Write, row: &[u8], other: &[u8]) -> io::Result<usize> {
    let columns = row.len().max(other.len());
    let mut width = columns;
    for i in 0..columns {
        let b = row.get(i).copied().unwrap_or(b'-');
        if quoted(b) {
            write!(out, "\\x{b:02x}")?;
            width += 3;
        } else {
            out.write_all(&[b])?;
            if other.get(i).copied().is_some_and(quoted) {
                out.write_all(b"   ")?;
                width += 3;
            }
        }
    }
    Ok(width)
}

fn edit_style(op: Op) -> Style {
    let style = Style::new().bold();
    match op {
        Op::Match => style.green(),
        Op::Mismatch => style.yellow(),
        Op::Insert => style.red(),
        Op::Delete => style.cyan(),
    }
}

fn styled_cells(out: &mut impl Write, style: Style, row: &[u8], other: &[u8]) -> io::Result<usize> {
    write!(out, "{}", style.prefix_formatter())?;
    let width = cells(out, row, other)?;
    write!(out, "{}", style.suffix_formatter())?;
    Ok(width)
}

fn pair_line(out: &mut impl Write, row: &[u8], other: &[u8], ops: &[Op], color: bool) -> io::Result<()> {
    if !color {
        cells(out, row, other)?;
        return Ok(());
    }
    let mut start = 0;
    for run in ops.chunk_by(|a, b| a == b) {
        let end = start + run.len();
        styled_cells(out, edit_style(run[0]), &row[start..end], &other[start..end])?;
        start = end;
    }
    Ok(())
}

/// Display only the aligned slices. Wrap before an escape, never within one.
pub fn pair_rows(out: &mut impl Write, query: &[u8], target: &[u8], runs: &[Run], color: bool) -> io::Result<()> {
    const WIDTH: usize = 72;
    let mut qrow = [0; WIDTH];
    let mut trow = [0; WIDTH];
    let mut ops = [Op::Match; WIDTH];
    let mut marks = [b' '; WIDTH];
    let (mut n, mut width) = (0, 0);
    let mut block = |q: &[u8], t: &[u8], ops: &[Op], m: &[u8]| -> io::Result<()> {
        out.write_all(b"\nquery   ")?;
        pair_line(out, q, t, ops, color)?;
        out.write_all(b"\n        ")?;
        out.write_all(m)?;
        out.write_all(b"\ntarget  ")?;
        pair_line(out, t, q, ops, color)?;
        writeln!(out)
    };
    for step in Steps::from_runs(runs, 0, 0) {
        let q = &query[step.query];
        let t = &target[step.target];
        for i in 0..q.len().max(t.len()) {
            let a = q.get(i).copied().unwrap_or(b'-');
            let b = t.get(i).copied().unwrap_or(b'-');
            let size = if quoted(a) || quoted(b) { 4 } else { 1 };
            if width + size > WIDTH {
                block(&qrow[..n], &trow[..n], &ops[..n], &marks[..width])?;
                marks.fill(b' ');
                n = 0;
                width = 0;
            }
            qrow[n] = a;
            trow[n] = b;
            ops[n] = step.op;
            n += 1;
            marks[width] = match step.op {
                Op::Match => b'|',
                Op::Mismatch => b'.',
                Op::Insert | Op::Delete => b' ',
            };
            width += size;
        }
    }
    if width > 0 {
        block(&qrow[..n], &trow[..n], &ops[..n], &marks[..width])?;
    }
    Ok(())
}

fn flank(out: &mut impl Write, bytes: &[u8]) -> io::Result<usize> {
    if bytes.is_empty() {
        return Ok(0);
    }
    styled_cells(out, Style::new().dimmed(), bytes, &[])
}

// Visit the bytes in output order without building a reversed copy. Keep UTF-8
// code points together so JSON can validate each chunk independently.
fn region_chunks<E>(
    mut bytes: &[u8],
    reverse: bool,
    mut visit: impl FnMut(&[u8]) -> Result<(), E>,
) -> Result<(), E> {
    if !reverse {
        return visit(bytes);
    }
    let mut buf = [0; 256];
    while !bytes.is_empty() {
        let mut split = bytes.len().saturating_sub(buf.len());
        if split > 0 {
            // At most three continuation bytes can belong to one code point.
            for _ in 0..3 {
                if bytes[split - 1] & 0xc0 != 0x80 {
                    break;
                }
                split += 1;
            }
        }
        let chunk = &bytes[split..];
        for (dest, &b) in buf.iter_mut().zip(chunk.iter().rev()) {
            *dest = complement(b).unwrap_or(b);
        }
        visit(&buf[..chunk.len()])?;
        bytes = &bytes[..split];
    }
    Ok(())
}

// Write inside a JSON string; a reverse hit can span several fragments.
fn json_fragment(out: &mut impl Write, bytes: &[u8]) -> io::Result<()> {
    let mut start = 0;
    for (i, &b) in bytes.iter().enumerate() {
        if b.is_ascii_control() || matches!(b, b'"' | b'\\') {
            out.write_all(&bytes[start..i])?;
            match b {
                b'"' | b'\\' => out.write_all(&[b'\\', b])?,
                _ => write!(out, "\\u{b:04x}")?,
            }
            start = i + 1;
        }
    }
    out.write_all(&bytes[start..])
}

fn json_region(out: &mut impl Write, key: &str, bytes: &[u8], reverse: bool) -> io::Result<()> {
    write!(out, r#","{key}":"#)?;
    // Reversing can change UTF-8 validity, but complementing ASCII never does.
    let utf8 = (reverse && bytes.is_ascii())
        || region_chunks(bytes, reverse, |chunk| str::from_utf8(chunk).map(|_| ())).is_ok();
    if utf8 {
        out.write_all(b"\"")?;
        region_chunks(bytes, reverse, |chunk| json_fragment(out, chunk))?;
    } else {
        write!(out, r#"null,"{key}_hex":""#)?;
        region_chunks(bytes, reverse, |chunk| crate::line::hex(out, chunk))?;
    }
    out.write_all(b"\"")
}

impl Hit<'_> {
    fn row(&self, out: &mut impl Write, query: bool) -> io::Result<()> {
        out.write_all(b"[")?;
        for step in self.alignment.steps() {
            let q = &self.oriented[step.query];
            let t = &self.text[step.target];
            let (row, other) = if query { (q, t) } else { (t, q) };
            styled_cells(out, edit_style(step.op), row, other)?;
        }
        out.write_all(b"]")
    }

    pub fn grep(&self, out: &mut impl Write, context: usize, color: bool) -> io::Result<()> {
        let hit = self.alignment;
        let (start, end) = (hit.target.start, hit.target.end);
        let left = &self.text[start.saturating_sub(context)..start];
        let right = &self.text[end..end.saturating_add(context).min(self.text.len())];
        field(out, self.record_id.as_bytes())?;
        write!(out, ":{}-{} {} ", self.offset + start, self.offset + end, self.strand)?;
        field(out, self.pattern_id.as_bytes())?;
        write!(out, " cost={} {}", hit.score, hit.cigar(CigarFormat::Extended))?;
        if self.span.len() != self.pattern.len() {
            write!(out, " pattern={}-{}", self.span.start, self.span.end)?;
        }
        if color {
            out.write_all(b"\n  text  ")?;
            let indent = flank(out, left)?;
            self.row(out, false)?;
            flank(out, right)?;
            out.write_all(b"\n  query ")?;
            for _ in 0..indent {
                out.write_all(b" ")?;
            }
            self.row(out, true)?;
        } else {
            out.write_all(b"  ")?;
            field(out, left)?;
            out.write_all(b"[")?;
            field(out, &self.text[start..end])?;
            out.write_all(b"]")?;
            field(out, right)?;
        }
        writeln!(out)
    }

    pub fn tsv(&self, out: &mut impl Write, sam: bool) -> io::Result<()> {
        let hit = self.alignment;
        let (start, end) = (hit.target.start, hit.target.end);
        field(out, self.pattern_id.as_bytes())?;
        out.write_all(b"\t")?;
        field(out, self.record_id.as_bytes())?;
        write!(
            out,
            "\t{}\t{}\t{}\t{}\t",
            hit.score, self.strand, self.offset + start, self.offset + end
        )?;
        self.match_fields(out, sam, false)?;
        write!(out, "\t{}\t{}\t", self.span.start, self.span.end)?;
        field(out, &self.pattern[self.span.clone()])?;
        writeln!(out)
    }

    pub fn jsonl(&self, out: &mut impl Write, sam: bool) -> io::Result<()> {
        let hit = self.alignment;
        out.write_all(br#"{"pat_id":""#)?;
        json_fragment(out, self.pattern_id.as_bytes())?;
        out.write_all(br#"","text_id":""#)?;
        json_fragment(out, self.record_id.as_bytes())?;
        write!(
            out,
            r#"","cost":{},"strand":"{}","start":{},"end":{}"#,
            hit.score, self.strand, self.offset + hit.target.start, self.offset + hit.target.end
        )?;
        self.match_fields(out, sam, true)?;
        write!(
            out,
            r#","pattern_start":{},"pattern_end":{}"#,
            self.span.start, self.span.end
        )?;
        json_region(out, "pattern_match_region", &self.pattern[self.span.clone()], false)?;
        out.write_all(b"}\n")
    }

    fn match_fields(&self, out: &mut impl Write, sam: bool, json: bool) -> io::Result<()> {
        let hit = self.alignment;
        let region = &self.text[hit.target.clone()];
        // Reverse the aligned slice and the path, never the reference coordinates.
        let reverse = self.strand == '-' && !sam;
        if json {
            json_region(out, "match_region", region, reverse)?;
            out.write_all(br#","cigar":""#)?;
        } else {
            region_chunks(region, reverse, |chunk| field(out, chunk))?;
            out.write_all(b"\t")?;
        }
        if reverse {
            for run in hit.runs.iter().rev() {
                let cigar = Cigar::from_runs(std::slice::from_ref(run), CigarFormat::Extended);
                write!(out, "{cigar}")?;
            }
        } else {
            write!(out, "{}", hit.cigar(CigarFormat::Extended))?;
        }
        if json {
            out.write_all(b"\"")?;
        }
        Ok(())
    }
}

pub fn header(out: &mut impl Write) -> io::Result<()> {
    out.write_all(
        b"pat_id\ttext_id\tcost\tstrand\tstart\tend\tmatch_region\tcigar\t\
          pattern_start\tpattern_end\tpattern_match_region\n",
    )
}

pub fn statistics(out: &mut impl Write, counts: &[u64]) -> io::Result<()> {
    let mut total = 0u128;
    let mut largest = counts.len().saturating_sub(1) as u64;
    for &n in counts {
        total += u128::from(n);
        largest = largest.max(n);
    }
    let width = largest.checked_ilog10().unwrap_or(0) as usize + 1;
    write!(out, "\nStatistics: total {total}\ndist: ")?;
    for i in 0..counts.len() {
        write!(out, "{i:>width$} ")?;
    }
    write!(out, "\ncnt:  ")?;
    for n in counts {
        write!(out, "{n:>width$} ")?;
    }
    writeln!(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use bitfront::Run;

    #[test]
    fn reverse_hit_reorients_only_the_tsv_region_and_path() {
        let hit = Hit {
            offset: 0,
            pattern_id: "p",
            record_id: "r",
            pattern: b"TCAYTA",
            span: 0..6,
            oriented: b"TARTGA",
            strand: '-',
            text: b"xxARTGG?z",
            alignment: &Alignment {
                score: 3,
                target: 2..8,
                runs: vec![
                    Run {
                        op: Op::Insert,
                        len: 1,
                    },
                    Run {
                        op: Op::Match,
                        len: 4,
                    },
                    Run {
                        op: Op::Mismatch,
                        len: 1,
                    },
                    Run {
                        op: Op::Delete,
                        len: 1,
                    },
                ],
            },
        };
        let mut out = Vec::new();
        hit.tsv(&mut out, false).unwrap();
        assert_eq!(out, b"p\tr\t3\t-\t2\t8\t?CCAYT\t1D1X4=1I\t0\t6\tTCAYTA\n");
        out.clear();
        hit.tsv(&mut out, true).unwrap();
        assert_eq!(out, b"p\tr\t3\t-\t2\t8\tARTGG?\t1I4=1X1D\t0\t6\tTCAYTA\n");
        out.clear();
        hit.grep(&mut out, 1, true).unwrap();
        let pretty = String::from_utf8(out).unwrap();
        assert!(pretty.starts_with("r:2-8 - p cost=3 1I4=1X1D\n"));
        let bold = Style::new().bold();
        for (insert, mismatch, delete) in [("-", "G", "?"), ("T", "A", "-")] {
            assert!(pretty.contains(&format!(
                "{}{}{}{}",
                bold.red().style(insert),
                bold.green().style("ARTG"),
                bold.yellow().style(mismatch),
                bold.cyan().style(delete)
            )));
        }
    }

    #[test]
    fn plain_and_tsv_escape_ids_context_and_sequences() {
        let hit = Hit {
            offset: 0,
            pattern_id: "p\\",
            record_id: "r\t",
            pattern: b"\t\\\x7f",
            span: 0..3,
            oriented: b"\t\\\x7f",
            strand: '+',
            text: b"\x1b\t\\\x7f\n",
            alignment: &Alignment {
                score: 0,
                target: 1..4,
                runs: vec![Run {
                    op: Op::Match,
                    len: 3,
                }],
            },
        };
        let mut out = Vec::new();
        hit.grep(&mut out, usize::MAX, false).unwrap();
        assert_eq!(
            out,
            b"r\\x09:1-4 + p\\x5c cost=0 3=  \\x1b[\\x09\\x5c\\x7f]\\x0a\n"
        );
        out.clear();
        hit.tsv(&mut out, false).unwrap();
        assert_eq!(
            out,
            b"p\\x5c\tr\\x09\t0\t+\t1\t4\t\\x09\\x5c\\x7f\t3=\t0\t3\t\\x09\\x5c\\x7f\n"
        );
    }

    #[test]
    fn escaped_columns_keep_gaps_and_substitutions_aligned() {
        let mut out = Vec::new();
        cells(&mut out, b"AB", b"\tC").unwrap();
        cells(&mut out, b"", b"\\").unwrap();
        assert_eq!(out, b"A   B-   ");
    }

    #[test]
    fn histogram_includes_zero_bins_and_aligns_distances() {
        let mut out = Vec::new();
        statistics(&mut out, &[0, 12, 1]).unwrap();
        assert_eq!(out, b"\nStatistics: total 13\ndist:  0  1  2 \ncnt:   0 12  1 \n");
    }
}
