//! Search overlapping FASTA windows, retaining only the active plateaus
//! and output that must wait for earlier patterns or strands.
use crate::{Pattern, Record, Records, Writer};
use bitfront::search::{Buffers, Event, Mode, Options, Searcher, Strand, WindowSearch};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::hash::{BuildHasher, RandomState};
use std::io::{self, Write};
use std::path::PathBuf;

const OUTPUT_BUDGET: usize = 64 * 1024 * 1024;

// A private directory per spilled record. Open files only while appending
// or draining a lane, not one descriptor per pattern for the entire scan.
struct Scratch(PathBuf);

impl Scratch {
    fn new() -> io::Result<Self> {
        let id = RandomState::new().hash_one(std::process::id());
        let path = std::env::temp_dir().join(format!("bitfront-{id:016x}"));
        let mut dir = fs::DirBuilder::new();
        #[cfg(unix)]
        std::os::unix::fs::DirBuilderExt::mode(&mut dir, 0o700);
        dir.create(&path)?;
        Ok(Self(path))
    }

    fn path(&self, (lane, tsv): (usize, bool)) -> PathBuf {
        self.0.join(format!("{lane}-{}", u8::from(tsv)))
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

// Keep both destinations under one budget. Never allocate a whole escaped
// context or ID just to decide whether it fits. A spill can split a row.
pub struct Rows {
    data: BTreeMap<(usize, bool), Vec<u8>>,
    scratch: Option<Scratch>,
    used: usize,
    budget: usize,
}

impl Default for Rows {
    fn default() -> Self {
        Self {
            data: BTreeMap::new(),
            scratch: None,
            used: 0,
            budget: OUTPUT_BUDGET,
        }
    }
}

impl Rows {
    fn spill(&mut self) -> io::Result<()> {
        if self.scratch.is_none() {
            self.scratch = Some(Scratch::new()?);
        }
        let dir = self.scratch.as_ref().unwrap();
        for (&key, bytes) in &mut self.data {
            if !bytes.is_empty() {
                File::options()
                    .create(true)
                    .append(true)
                    .open(dir.path(key))?
                    .write_all(bytes)?;
                *bytes = Vec::new();
            }
        }
        self.used = 0;
        Ok(())
    }

    fn drain(&mut self, writer: &mut Writer) -> io::Result<()> {
        if self.scratch.is_some() {
            self.spill()?;
        }
        for (key, bytes) in std::mem::take(&mut self.data) {
            let out: &mut dyn Write = if key.1 {
                writer.tsv.as_mut().unwrap()
            } else {
                &mut writer.display
            };
            if let Some(dir) = &self.scratch {
                io::copy(&mut File::open(dir.path(key))?, out)?;
            } else {
                out.write_all(&bytes)?;
            }
        }
        self.scratch = None;
        self.used = 0;
        Ok(())
    }
}

struct Delayed<'a>(&'a mut Rows, (usize, bool));

impl Write for Delayed<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if bytes.is_empty() {
            return Ok(0);
        }
        let rows = &mut self.0;
        if rows.used == rows.budget {
            rows.spill()?;
        }
        let n = bytes.len().min(rows.budget - rows.used);
        rows.data
            .entry(self.1)
            .or_default()
            .extend_from_slice(&bytes[..n]);
        rows.used += n;
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

pub fn write_row(
    out: &mut impl Write,
    pending: Option<&mut Rows>,
    lane: usize,
    tsv: bool,
    render: impl FnOnce(&mut dyn Write) -> io::Result<()>,
) -> io::Result<()> {
    match pending {
        Some(rows) => render(&mut Delayed(rows, (lane, tsv))),
        None => render(out),
    }
}

#[derive(Default)]
pub struct Windows {
    overlap: usize,
    right: usize,
    base: usize,
    found: bool,
    search: WindowSearch,
    rows: Rows,
}

impl Windows {
    pub fn configure(
        &mut self,
        reader: &mut Records,
        patterns: &[&[u8]],
        k: usize,
        options: Options,
        context: usize,
    ) {
        // A best hit is record-wide. Clipping and path enumeration also need
        // the real record edges, not artificial boundaries between windows.
        if options.overhang.is_some() || !matches!(options.mode, Mode::Minima | Mode::All) {
            return;
        }
        // Preserve m+k history at the cut, both flanks, and a final byte
        // whose status as a CRLF separator may still be unresolved.
        self.right = context.saturating_add(1);
        let span = patterns.iter().map(|q| q.len()).max().unwrap() + k;
        self.overlap = span.saturating_add(context).saturating_add(self.right);
        reader.split_fasta(self.overlap);
    }

    pub fn active(&self) -> bool {
        self.base != 0
    }

    pub fn process(
        &mut self,
        part: &Record,
        searcher: &Searcher<'_>,
        patterns: &[Pattern],
        buffers: &mut Buffers,
        writer: &mut Writer,
    ) -> io::Result<()> {
        let text = &part.data;
        self.base
            .checked_add(text.len())
            .ok_or(io::ErrorKind::InvalidData)?;
        let cut = if part.more {
            text.len() - self.right
        } else {
            text.len()
        };
        let advance = part.more.then(|| text.len() - self.overlap);
        self.search.visit(searcher, part, buffers, cut, advance, |hit| {
            self.found = true;
            // No later lane can precede this one. Stream it directly, even
            // on dense --all searches where formatted output dwarfs input.
            let first = hit.pattern_index == 0 && hit.strand == Strand::Forward;
            writer.event(
                part,
                searcher,
                patterns,
                (self.base, text),
                Event::Match(hit),
                (!first).then_some(&mut self.rows),
            )
        })?;
        if let Some(step) = advance {
            self.base += step;
        } else {
            self.rows.drain(writer)?;
            writer.event(
                part,
                searcher,
                patterns,
                (self.base, text),
                Event::End { found: self.found },
                None,
            )?;
            self.base = 0;
            self.found = false;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::BufWriter;

    fn search(parts: &[&[u8]], mode: Mode, budget: usize) -> (Vec<u8>, u64) {
        let patterns = [Pattern {
            id: "p".into(),
            bytes: b"AAA".to_vec(),
        }];
        let searcher = Searcher::new(
            &[b"AAA"],
            0,
            Options {
                mode,
                ..Options::default()
            },
        )
        .unwrap();
        let mut writer = Writer {
            display: BufWriter::new(io::stderr()),
            context: None,
            color: false,
            tsv: Some(BufWriter::with_capacity(4096, Box::new(io::sink()))),
            sam: false,
            records: None,
            pending_eol: b"",
            invert: false,
            counts: Some(vec![0]),
            selected: false,
        };
        let mut windows = Windows {
            overlap: 4,
            right: 1,
            rows: Rows {
                budget,
                ..Rows::default()
            },
            ..Windows::default()
        };
        let mut buffers = Buffers::default();
        for (i, data) in parts.iter().enumerate() {
            let record = Record {
                id: "r".into(),
                data: data.to_vec(),
                more: i + 1 < parts.len(),
                ..Record::default()
            };
            windows
                .process(&record, &searcher, &patterns, &mut buffers, &mut writer)
                .unwrap();
        }
        assert!(writer.selected);
        (writer.tsv.unwrap().buffer().to_vec(), writer.counts.unwrap()[0])
    }

    #[test]
    fn spilling_mid_row_preserves_strand_order_and_counts() {
        let parts: &[&[u8]] = &[b"TTTCGAAACGAAAC", b"AAACGAAA", b"GAAACGTTT"];
        let (rows, count) = search(parts, Mode::All, 5);
        assert_eq!(count, 5);
        assert_eq!(
            rows,
            b"p\tr\t0\t+\t5\t8\tAAA\t3=\t0\t3\tAAA\n\
            p\tr\t0\t+\t10\t13\tAAA\t3=\t0\t3\tAAA\n\
            p\tr\t0\t+\t15\t18\tAAA\t3=\t0\t3\tAAA\n\
            p\tr\t0\t-\t0\t3\tAAA\t3=\t0\t3\tAAA\n\
            p\tr\t0\t-\t20\t23\tAAA\t3=\t0\t3\tAAA\n"
        );
    }

    #[test]
    fn a_gap_after_the_cut_selects_the_previous_end() {
        let (rows, count) = search(&[b"GGGCAAAC", b"AAACGG"], Mode::Minima, OUTPUT_BUDGET);
        assert_eq!(count, 1);
        assert_eq!(rows, b"p\tr\t0\t+\t4\t7\tAAA\t3=\t0\t3\tAAA\n");
    }

    #[test]
    fn a_plateau_can_cross_more_than_one_window() {
        let parts: &[&[u8]] = &[b"CCAAAAAAA", b"AAAAAAAAA", b"AAAACC"];
        let (rows, count) = search(parts, Mode::Minima, OUTPUT_BUDGET);
        assert_eq!(count, 1);
        assert_eq!(rows, b"p\tr\t0\t+\t11\t14\tAAA\t3=\t0\t3\tAAA\n");
    }
}
