use bitfront::search::complement;
use bitfront::{Alignment, AlignmentSteps, Cigar, CigarFormat, Op};
use std::io::{self, Write};

pub struct Hit<'a> {
    pub pattern_id: &'a str,
    pub record_id: &'a str,
    pub pattern: &'a [u8],
    pub span: std::ops::Range<usize>,
    pub oriented: &'a [u8],
    pub strand: char,
    pub text: &'a [u8],
    pub alignment: &'a Alignment,
}

// Keep tabs, backslashes and terminal control bytes out of unquoted fields.
fn escape(b: u8) -> bool {
    b.is_ascii_control() || b == b'\\'
}

fn field(out: &mut impl Write, bytes: &[u8]) -> io::Result<()> {
    let mut start = 0;
    for (i, &b) in bytes.iter().enumerate() {
        if escape(b) {
            out.write_all(&bytes[start..i])?;
            write!(out, "\\x{b:02x}")?;
            start = i + 1;
        }
    }
    out.write_all(&bytes[start..])
}

pub fn diagnostic(error: &io::Error) -> io::Result<()> {
    // Parse errors can include untrusted record IDs, just like hits.
    let mut out = io::stderr().lock();
    field(&mut out, format!("bitfront: {error}").as_bytes())?;
    writeln!(out)
}

// A gap occupies one column. An escaped byte occupies four on *both* rows.
// Quote non-ASCII here too: alignments are byte-based, not character-based.
fn cells(out: &mut impl Write, row: &[u8], other: &[u8]) -> io::Result<usize> {
    let quoted = |b: u8| !b.is_ascii() || escape(b);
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

fn flank(out: &mut impl Write, bytes: &[u8]) -> io::Result<usize> {
    if bytes.is_empty() {
        return Ok(0);
    }
    out.write_all(b"\x1b[2m")?;
    let width = cells(out, bytes, &[])?;
    out.write_all(b"\x1b[0m")?;
    Ok(width)
}

impl Hit<'_> {
    fn row(&self, out: &mut impl Write, query: bool) -> io::Result<()> {
        out.write_all(b"[")?;
        for step in self.alignment.steps() {
            out.write_all(match step.op {
                Op::Match => b"\x1b[1;32m",
                Op::Mismatch => b"\x1b[1;33m",
                Op::Insert => b"\x1b[1;31m",
                Op::Delete => b"\x1b[1;36m",
            })?;
            let q = &self.oriented[step.query];
            let t = &self.text[step.target];
            let (row, other) = if query { (q, t) } else { (t, q) };
            cells(out, row, other)?;
        }
        out.write_all(b"\x1b[0m]")
    }

    pub fn grep(&self, out: &mut impl Write, context: usize, color: bool) -> io::Result<()> {
        let hit = self.alignment;
        let (start, end) = (hit.target.start, hit.target.end);
        let left = &self.text[start.saturating_sub(context)..start];
        let right = &self.text[end..end.saturating_add(context).min(self.text.len())];
        field(out, self.record_id.as_bytes())?;
        write!(out, ":{start}-{end} {} ", self.strand)?;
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
        let region = &self.text[start..end];
        field(out, self.pattern_id.as_bytes())?;
        out.write_all(b"\t")?;
        field(out, self.record_id.as_bytes())?;
        write!(out, "\t{}\t{}\t{start}\t{end}\t", hit.score, self.strand)?;
        if self.strand == '-' && !sam {
            // Reverse the aligned slice and the path, never the reference coordinates.
            let mut buf = [0; 256];
            for chunk in region.rchunks(buf.len()) {
                for (dest, &b) in buf.iter_mut().zip(chunk.iter().rev()) {
                    *dest = complement(b).unwrap_or(b);
                }
                field(out, &buf[..chunk.len()])?;
            }
            out.write_all(b"\t")?;
            for run in hit.runs.iter().rev() {
                let cigar = Cigar::from_runs(std::slice::from_ref(run), CigarFormat::Extended);
                write!(out, "{cigar}")?;
            }
        } else {
            field(out, region)?;
            write!(out, "\t{}", hit.cigar(CigarFormat::Extended))?;
        }
        write!(out, "\t{}\t{}\t", self.span.start, self.span.end)?;
        field(out, &self.pattern[self.span.clone()])?;
        writeln!(out)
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
        assert!(pretty.contains("\x1b[1;31m-\x1b[1;32mARTG\x1b[1;33mG\x1b[1;36m?"));
        assert!(pretty.contains("\x1b[1;31mT\x1b[1;32mARTG\x1b[1;33mA\x1b[1;36m-"));
    }

    #[test]
    fn plain_and_tsv_escape_ids_context_and_sequences() {
        let hit = Hit {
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
