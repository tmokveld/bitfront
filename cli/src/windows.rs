//! Search overlapping FASTA windows, retaining only the active plateaus
//! and output that must wait for earlier patterns or strands.
use crate::{Pattern, Record, Records, Writer};
use bitfront::search::{Buffers, Detail, Event, Mode, Options, Searcher, Strand, WindowSearch};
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

    fn path(&self, (lane, matches): (usize, bool)) -> PathBuf {
        self.0.join(format!("{lane}-{}", u8::from(matches)))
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
                writer.matches.as_mut().unwrap()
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
    matches: bool,
    render: impl FnOnce(&mut dyn Write) -> io::Result<()>,
) -> io::Result<()> {
    match pending {
        Some(rows) => render(&mut Delayed(rows, (lane, matches))),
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
        let detail = writer.detail();
        if detail != Detail::Presence || !self.found {
            self.found |= self.search.visit(searcher, part, buffers, (cut, advance), detail, |event| {
                // Only formatted rows from later lanes have to wait for the
                // first pattern's forward hits. Aggregates need no ordering.
                let delay = matches!(&event, Event::Match(m) if m.pattern_index != 0 || m.strand != Strand::Forward);
                writer.event(
                    part,
                    searcher,
                    patterns,
                    (self.base, text),
                    event,
                    delay.then_some(&mut self.rows),
                )
            })?;
        }
        if let Some(step) = advance {
            self.base += step;
        } else {
            if detail == Detail::Presence {
                // A positive record can skip windows, including the final reset.
                self.search = WindowSearch::default();
            }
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

    fn writer(k: usize) -> Writer {
        Writer {
            display: BufWriter::with_capacity(16384, io::stderr()),
            context: None,
            color: false,
            format: crate::HitFormat::Tsv,
            aggregate: None,
            remaining: None,
            matches: Some(BufWriter::with_capacity(16384, Box::new(io::sink()))),
            sam: false,
            records: None,
            pending_eol: b"",
            invert: false,
            counts: Some(vec![0; k + 1]),
            selected: false,
        }
    }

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
        let mut writer = writer(0);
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
        (writer.matches.unwrap().buffer().to_vec(), writer.counts.unwrap()[0])
    }

    // Feed the actual decoder one raw byte at a time, including between CR
    // and LF. Use the ordinary batch visitor as the whole-record reference.
    fn scan(
        input: impl io::Read + Send + 'static,
        limit: usize,
        parallel: bool,
        mode: Mode,
        budget: usize,
        writer: &mut Writer,
    ) -> (io::Result<()>, Option<PathBuf>) {
        let patterns = ["AACGT", "AAAAA", "TTGG"].map(|id| Pattern {
            id: id.into(),
            bytes: id.as_bytes().to_vec(),
        });
        let bytes = patterns.each_ref().map(|p| p.bytes.as_slice());
        let options = Options {
            mode,
            max_n_frac: 0.0,
            ..Options::default()
        };
        let searcher = Searcher::new(&bytes, 1, options).unwrap();
        let mut buffers = Buffers::default();
        let mut reader = Records::tiny_fasta(input, limit);
        let mut windows = Windows::default();
        windows.rows.budget = budget;
        writer.context = Some(3);
        windows.configure(&mut reader, &bytes, 1, options, 3);
        let mut spill = None;
        let result = reader.for_each_batch(false, true, parallel, true, |batch| {
            if windows.active() || batch.iter().any(|r| r.more) {
                let [part] = batch else { panic!("window mixed with another record") };
                windows.process(part, &searcher, &patterns, &mut buffers, writer)?;
                if spill.is_none() && let Some(dir) = &windows.rows.scratch {
                    spill = Some(dir.0.clone());
                }
            } else {
                searcher.visit_batch(batch, &mut buffers, writer.detail(), |i, event| {
                    let r = &batch[i];
                    writer.event(r, &searcher, &patterns, (0, &r.data), event, None)
                })?;
            }
            Ok(())
        });
        (result, spill)
    }

    #[test]
    fn tiny_windows_match_whole_records_in_both_outputs_and_counts() {
        let input = b">first\nAACGT\r\n>empty\n>gap desc\r\ncccccaa\r\nctgtcccacgtt\n\
                      >empty2\n>plateau\naaaaaaaaaaaa\r\nnaaaaaaaaaaaa\n>last\nTTGG";
        for mode in [Mode::Minima, Mode::All] {
            let run = |limit, parallel, budget| {
                let mut writer = writer(1);
                let (result, spill) = scan(input.as_slice(), limit, parallel, mode, budget, &mut writer);
                result.unwrap();
                assert!(writer.selected);
                if budget < OUTPUT_BUDGET {
                    assert!(!spill.unwrap().try_exists().unwrap());
                }
                let display = String::from_utf8(writer.display.into_parts().1.unwrap()).unwrap();
                let rows = String::from_utf8(writer.matches.unwrap().into_parts().1.unwrap()).unwrap();
                (display, rows, writer.counts.unwrap())
            };
            let whole = run(usize::MAX, false, OUTPUT_BUDGET);
            assert!(whole.0.contains("gap:5-11 + AACGT cost=1 3=1D2=  CCC[AACTGT]CCC"));
            if mode == Mode::Minima {
                assert!(whole.1.contains("AAAAA\tplateau\t0\t+\t7\t12\t"));
                assert!(whole.1.contains("AAAAA\tplateau\t0\t+\t20\t25\t"));
            }
            // Overlap is 13. Advance by a single base through the gap and
            // plateau, then exercise a different cut with read-ahead and spill.
            assert_eq!(run(14, false, OUTPUT_BUDGET), whole);
            assert_eq!(run(18, true, 37), whole);
        }
    }

    #[test]
    fn tiny_windows_count_across_overlaps_without_rendering_or_spilling() {
        use crate::args::{Count, SearchFormat};

        let data = b">r1\nAACGTAAAAAAAAAAAAAAAAAAAAAAACGTT\n>miss\nCCCCCCCCCCCCCCCCCCCCCC\n>r2\nCCAACGTCCCCCCCCTTCC\n";
        for mode in [Mode::Minima, Mode::All] {
            for count in [Some(Count::Records), Some(Count::Hits), None] {
                let run = |limit, parallel| {
                    let mut writer = writer(1);
                    writer.matches = None;
                    writer.counts = None;
                    writer.aggregate = Some(crate::Aggregate::new(count, Some(SearchFormat::Json), 1).unwrap());
                    let (result, spill) = scan(data.as_slice(), limit, parallel, mode, 1, &mut writer);
                    result.unwrap();
                    assert!(spill.is_none());
                    let mut out = Vec::new();
                    assert!(writer.aggregate.unwrap().finish(&mut out).unwrap());
                    serde_json::from_slice::<serde_json::Value>(&out).unwrap()
                };
                let expected = run(usize::MAX, false);
                if !matches!(count, Some(Count::Hits)) {
                    assert_eq!(expected["matched_records"], 2);
                }
                assert_eq!(run(14, false), expected);
                assert_eq!(run(18, true), expected);
            }
        }
    }

    #[test]
    fn input_and_output_errors_remove_spills_without_selecting_the_record() {
        use flate2::{Compression, bufread::MultiGzDecoder, write::GzEncoder};

        for kind in [io::ErrorKind::UnexpectedEof, io::ErrorKind::WriteZero] {
            let mut gzip = GzEncoder::new(Vec::new(), Compression::fast());
            gzip.write_all(b">r\nTTTTTTTTTTTTTTTTTTTTTTTT").unwrap();
            let mut bytes = gzip.finish().unwrap();
            if kind == io::ErrorKind::UnexpectedEof {
                bytes.pop(); // Truncated trailer after several windows.
            }
            // Only delayed reverse hits. A complete input reaches drain,
            // where the fixed-size destination runs out of space mid-row.
            let mut writer = writer(1);
            writer.matches = Some(BufWriter::with_capacity(1, Box::new(io::Cursor::new([0u8; 4]))));
            let input = MultiGzDecoder::new(io::Cursor::new(bytes));
            let (result, spill) = scan(input, 18, true, Mode::All, 37, &mut writer);
            let _ = writer.display.into_parts();
            assert_eq!(result.unwrap_err().kind(), kind);
            assert!(!writer.selected);
            assert!(!spill.unwrap().try_exists().unwrap());
        }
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
