use crate::line::{self, content};
use clap::ValueEnum;
use fasta::Decode;
use flate2::bufread::MultiGzDecoder;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;
use std::sync::mpsc::sync_channel;
use std::thread;

mod fasta;

const BATCH_BYTES: usize = 1024 * 1024;
const LONG_BATCH_BYTES: usize = 4 * BATCH_BYTES;
const BATCH_RECORDS: usize = 4096;

#[derive(Clone, Copy, PartialEq, ValueEnum)]
pub enum Format {
    Auto,
    Fasta,
    Fastq,
    Text,
}

#[derive(Default)]
pub struct Record {
    pub id: String,
    pub data: Vec<u8>,
    pub raw: Vec<u8>,
    /// Coalesced A/C/G/T spans proven during decoding, in data coordinates.
    pub clean: Vec<std::ops::Range<usize>>,
    /// This FASTA window has a continuation, possibly just the final overlap.
    pub more: bool,
}

impl Record {
    // Only extend a batch that starts with a sequence large enough for
    // text-parallel search. A recycled allocation isn't evidence of that.
    fn batch_limit(&self) -> usize {
        if self.data.len() > 128 * 1024 {
            LONG_BATCH_BYTES
        } else {
            BATCH_BYTES
        }
    }

    // Charge allocated space, not length: otherwise different slots can
    // each retain the largest read from a different batch.
    pub fn storage(&self) -> usize {
        self.id.capacity()
            + self.data.capacity()
            + self.raw.capacity()
            + self.clean.capacity() * size_of::<std::ops::Range<usize>>()
    }

    fn release_excess(&mut self, windowed: bool) {
        // A chromosome's final fragment can be much shorter than the
        // preceding windows. Reuse their bounded allocation until we
        // actually transition to short records.
        if windowed && self.batch_limit() == LONG_BATCH_BYTES {
            return;
        }
        let capacity = self.storage();
        if capacity >= BATCH_BYTES
            && self.data.len() + self.raw.len() + self.id.len() + size_of_val(&self.clean[..]) < capacity / 4
        {
            *self = Self::default();
        }
    }
}

pub struct Records {
    reader: Box<dyn BufRead + Send>,
    regular: bool,
    prefetch: bool,
    pub format: Format,
    windows: fasta::Windows,
    line: Vec<u8>,
    // Streaming input can contain more than usize::MAX lines on 32-bit hosts.
    number: u64,
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

/// An open handle, before any potentially blocking signature or format reads.
pub struct Source {
    reader: Box<dyn Read + Send>,
    size: Option<u64>,
}

impl Source {
    pub fn open(path: &Path) -> io::Result<Self> {
        if path == Path::new("-") {
            // Unix stdio treats EBADF as EOF, which would turn a write-only
            // stdin into a successful empty stream. Propagate the read error.
            #[cfg(unix)]
            let stdin = {
                use std::os::fd::AsFd;
                File::from(io::stdin().as_fd().try_clone_to_owned()?)
            };
            #[cfg(not(unix))]
            let stdin = io::stdin();
            Ok(Self {
                reader: Box::new(stdin),
                size: None,
            })
        } else {
            let file = File::open(path)?;
            let size = file.metadata().ok().filter(|m| m.is_file()).map(|m| m.len());
            Ok(Self {
                reader: Box::new(file),
                size,
            })
        }
    }

    /// Decode optional concatenated gzip without interpreting the payload.
    pub fn bytes(self) -> io::Result<Box<dyn BufRead + Send>> {
        self.decoded(Format::Text).map(|(reader, _)| reader)
    }

    fn decoded(self, format: Format) -> io::Result<(Box<dyn BufRead + Send>, bool)> {
        let mut source = self.reader;
        let size = self.size;
        // A single LF can be a complete record on a pipe. Wait for a second
        // byte only for a possible gzip signature, then replay without seeking.
        let mut prefix = Vec::with_capacity(2);
        source.by_ref().take(1).read_to_end(&mut prefix)?;
        if prefix == [0x1f] {
            source.by_ref().take(1).read_to_end(&mut prefix)?;
        }
        let compressed = prefix == [0x1f, 0x8b];
        let fasta = format == Format::Fasta || (format == Format::Auto && prefix.first() == Some(&b'>'));
        let prefetch = fasta && !compressed && size.is_some_and(|n| n > (2 * fasta::BUFFER) as u64);
        let capacity = if prefetch { fasta::BUFFER } else { 64 * 1024 };
        let input = BufReader::with_capacity(capacity, io::Cursor::new(prefix).chain(source));
        let reader: Box<dyn BufRead + Send> = if compressed {
            Box::new(BufReader::with_capacity(64 * 1024, MultiGzDecoder::new(input)))
        } else {
            Box::new(input)
        };
        Ok((reader, prefetch))
    }

    pub fn records(self, format: Format) -> io::Result<Records> {
        let regular = self.size.is_some();
        let (mut reader, prefetch) = self.decoded(format)?;
        let format = if format == Format::Auto {
            loop {
                match reader.fill_buf() {
                    Ok([b'>', ..]) => break Format::Fasta,
                    Ok([b'@', ..]) => break Format::Fastq,
                    Ok(_) => break Format::Text,
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                    Err(e) => return Err(e),
                }
            }
        } else {
            format
        };
        Ok(Records {
            reader,
            regular,
            prefetch,
            format,
            windows: fasta::Windows::default(),
            line: Vec::new(),
            number: 0,
        })
    }
}

impl Records {
    pub fn open(path: &Path, format: Format) -> io::Result<Self> {
        Source::open(path)?.records(format)
    }

    /// Bound even an unterminated line or a multi-line record before
    /// the caller gets its first complete record. Never synthesize EOF.
    pub fn bounded(path: &Path, format: Format, bytes: usize) -> io::Result<Self> {
        struct Limited {
            source: Box<dyn BufRead + Send>,
            left: usize,
        }
        impl Read for Limited {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                // At the exact limit, probe for EOF or a decoder error.
                let allowed = buf.len().min(self.left.max(1));
                let n = self.source.read(&mut buf[..allowed])?;
                self.left = self.left.checked_sub(n)
                    .ok_or_else(|| invalid("decoded input exceeds the byte limit"))?;
                Ok(n)
            }
        }
        let mut records = Self::open(path, format)?;
        records.reader = Box::new(BufReader::new(Limited { source: records.reader, left: bytes }));
        Ok(records)
    }

    pub fn split_fasta(&mut self, overlap: usize) {
        // A huge query or flank is better served by the whole-record path.
        if overlap <= BATCH_BYTES {
            self.windows.overlap = overlap;
        }
    }

    fn line(&mut self, record: &mut Record, preserve: bool) -> io::Result<bool> {
        if !line::read(self.reader.as_mut(), &mut self.line)? {
            return Ok(false);
        }
        self.number += 1;
        if preserve {
            record.raw.extend_from_slice(&self.line);
        }
        Ok(true)
    }

    // The visitor can stop the parser after a complete preview without
    // turning a successful early exit into a synthetic I/O error.
    pub fn for_each_batch<E: From<io::Error>>(
        mut self,
        preserve: bool,
        fold: bool,
        parallel: bool,
        classify: bool,
        mut visit: impl FnMut(&mut [Record]) -> Result<(), E>,
    ) -> Result<(), E> {
        let parallel = parallel && self.regular && self.format != Format::Text;
        let windowed = self.windows.overlap != 0;
        let mode = Decode {
            fold,
            // The parser can fill the next window while Rayon searches this
            // one. Don't make it queue behind the search in the same pool.
            parallel: parallel && !windowed,
            classify: fold && classify,
        };
        if !parallel {
            let mut record = Record::default();
            while self.read_record(&mut record, preserve, mode)? {
                visit(std::slice::from_mut(&mut record))?;
                record.release_excess(windowed);
            }
            return Ok(());
        }

        thread::scope(move |scope| {
            if self.prefetch {
                self.reader = fasta::prefetch(scope, self.reader)?;
            }
            // Two batches total: one being searched and one being filled.
            // Dropping both caller-side endpoints on error unblocks the parser.
            let (send, ready) = sync_channel(1);
            let (recycle, returned) = sync_channel(1);
            let parser = thread::Builder::new().spawn_scoped(scope, move || -> io::Result<()> {
                let buffers = [Vec::new(), Vec::new()];
                for mut batch in buffers.into_iter().chain(returned) {
                    let more = self.fill_batch(&mut batch, preserve, mode);
                    // Deliver the valid prefix before reporting EOF or a parse error.
                    if !batch.is_empty() && send.send(batch).is_err() {
                        break;
                    }
                    if !more? {
                        break;
                    }
                }
                Ok(())
            })?;
            for mut batch in ready {
                let limit = batch[0].batch_limit();
                if let Some((last, prefix)) = batch.split_last_mut()
                    && !prefix.is_empty()
                    && (last.more || last.storage() >= limit)
                {
                    // The next length isn't known until decoded. Search an
                    // oversized tail alone and never recycle it in a later slot.
                    visit(prefix)?;
                    visit(std::slice::from_mut(last))?;
                    batch.pop();
                } else {
                    visit(&mut batch)?;
                }
                if limit == LONG_BATCH_BYTES || batch.len() == 1 {
                    for record in &mut batch {
                        record.release_excess(windowed);
                    }
                }
                // The parser may already have reached EOF or an input error.
                let _ = recycle.send(batch);
            }
            parser.join().unwrap()?;
            Ok(())
        })
    }

    fn fill_batch(&mut self, batch: &mut Vec<Record>, preserve: bool, mode: Decode) -> io::Result<bool> {
        let mut bytes = 0;
        for i in 0..BATCH_RECORDS {
            if i == batch.len() {
                batch.push(Record::default());
            }
            let continuation = self.windows.continuing();
            let record = &mut batch[i];
            match self.read_record(record, preserve, mode) {
                Ok(true) => bytes += record.storage(),
                end => {
                    batch.truncate(i);
                    return end;
                }
            }
            // A short final window must not pick up unrelated records.
            if continuation
                || record.more
                || bytes >= BATCH_BYTES
                    && (record.batch_limit() == BATCH_BYTES || bytes >= batch[0].batch_limit())
            {
                batch.truncate(i + 1);
                break;
            }
        }
        Ok(true)
    }

    // Reuse buffers across records. Only filtering needs the original FASTX
    // layout, including wrapping, quality, descriptions and line endings.
    pub fn next(&mut self, record: &mut Record, preserve: bool) -> io::Result<bool> {
        self.read_record(record, preserve, Decode::default())
    }

    fn read_record(&mut self, record: &mut Record, preserve: bool, mode: Decode) -> io::Result<bool> {
        // FASTQ qualities and text lines can be as large as a whole sequence.
        if !self.windows.continuing()
            && self.line.capacity() >= BATCH_BYTES
            && self.line.len().max(record.data.len()) < self.line.capacity() / 4
        {
            self.line = Vec::new();
        }
        record.id.clear();
        record.raw.clear();
        record.clean.clear();
        if self.format != Format::Fasta {
            record.data.clear();
        }
        // FASTA bodies never use `line`, so a continuation reuses its header.
        if !self.windows.continuing() && !self.line(record, preserve)? {
            return Ok(false);
        }
        if self.format == Format::Text {
            write!(record.id, "{}", self.number).unwrap();
            std::mem::swap(&mut record.data, &mut self.line);
            record.data.truncate(content(&record.data).len());
            if mode.fold {
                record.data.make_ascii_uppercase();
            }
            return Ok(true);
        }

        let marker = if self.format == Format::Fasta { b'>' } else { b'@' };
        let id = self
            .line
            .strip_prefix(&[marker])
            .and_then(|s| s.trim_ascii_start().split(u8::is_ascii_whitespace).next())
            .filter(|id| !id.is_empty())
            .ok_or_else(|| {
                invalid(format!(
                    "line {}: expected {} followed by a record ID",
                    self.number, marker as char
                ))
            })?;
        record.id.push_str(
            std::str::from_utf8(id)
                .map_err(|_| invalid(format!("line {}: invalid UTF-8 record ID", self.number)))?,
        );
        if self.format == Format::Fasta {
            self.number += fasta::read(self.reader.as_mut(), record, preserve, mode, &mut self.windows)?;
        } else {
            loop {
                if !self.line(record, preserve)? {
                    return Err(invalid(format!("{}: missing FASTQ + separator", record.id)));
                }
                if self.line.starts_with(b"+") {
                    break;
                }
                record.data.extend_from_slice(content(&self.line));
            }
            let mut remaining = record.data.len();
            loop {
                if !self.line(record, preserve)? {
                    return Err(invalid(format!("{}: truncated FASTQ quality", record.id)));
                }
                remaining = remaining
                    .checked_sub(content(&self.line).len())
                    .ok_or_else(|| invalid(format!("{}: FASTQ quality longer than sequence", record.id)))?;
                if remaining == 0 {
                    break;
                }
            }
            if mode.fold {
                record.data.make_ascii_uppercase();
            }
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn records(format: Format, input: impl AsRef<[u8]> + Send + 'static, capacity: usize) -> Records {
        buffered(format, io::Cursor::new(input), capacity)
    }

    impl Records {
        pub(crate) fn tiny_fasta(input: impl Read + Send + 'static, limit: usize) -> Self {
            let mut reader = buffered(Format::Fasta, input, 1);
            reader.windows.limit = Some(limit);
            reader
        }
    }

    fn buffered(format: Format, input: impl Read + Send + 'static, capacity: usize) -> Records {
        Records {
            reader: Box::new(BufReader::with_capacity(capacity, input)),
            regular: true,
            prefetch: false,
            format,
            windows: fasta::Windows::default(),
            line: Vec::new(),
            number: 0,
        }
    }

    #[test]
    fn fasta_boundaries_preserve_headers_and_split_crlf() {
        let input = b">a desc\r\nag\r\n\r\r\n\nt>t\n>empty\n>last\ncc\r";
        for capacity in 1..=input.len() {
            let mut reader = records(Format::Fasta, input, capacity);
            let mut record = Record::default();
            assert!(reader.next(&mut record, true).unwrap());
            assert_eq!(record.id, "a");
            assert_eq!(record.data, b"ag\rt>t");
            assert_eq!(record.raw, b">a desc\r\nag\r\n\r\r\n\nt>t\n");
            assert!(reader.next(&mut record, true).unwrap());
            assert_eq!(record.id, "empty");
            assert!(record.data.is_empty());
            assert_eq!(record.raw, b">empty\n");
            assert!(reader.next(&mut record, true).unwrap());
            assert_eq!(record.id, "last");
            assert_eq!(record.data, b"cc\r");
            assert_eq!(record.raw, b">last\ncc\r");
            assert!(!reader.next(&mut record, true).unwrap());
        }
    }

    #[test]
    fn interrupted_fasta_read_preserves_split_crlf_and_physical_line_numbers() {
        struct InterruptOnce(bool);
        impl Read for InterruptOnce {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                if std::mem::take(&mut self.0) {
                    Err(io::ErrorKind::Interrupted.into())
                } else {
                    Ok(0)
                }
            }
        }

        let input = b">a\nac\r".as_slice().chain(InterruptOnce(true)).chain(b"\n> \n".as_slice());
        let mut reader = Records {
            reader: Box::new(BufReader::new(input)),
            regular: false,
            prefetch: false,
            format: Format::Fasta,
            windows: fasta::Windows::default(),
            line: Vec::new(),
            number: u64::from(u32::MAX) - 1,
        };
        let mut record = Record::default();
        assert!(reader.next(&mut record, true).unwrap());
        assert_eq!(record.data, b"ac");
        assert_eq!(record.raw, b">a\nac\r\n");
        let err = reader.next(&mut record, true).unwrap_err();
        assert_eq!(err.to_string(), "line 4294967297: expected > followed by a record ID");
    }

    #[test]
    fn hidden_lf_at_an_unexpected_column_invalidates_the_row_layout() {
        // All predicted terminators still line up. The extra LF changes
        // both sequence offsets and the physical line of the next header.
        let mut raw = b">test\n".to_vec();
        raw.extend_from_slice(&b"acgtacgt\n".repeat(1024));
        raw[6 + 901 * 9 + 2] = b'\n';
        let mut want = b"ACGTACGT".repeat(1024);
        want.remove(901 * 8 + 2);
        raw.extend_from_slice(b"> \n");
        let reader = records(Format::Fasta, raw, 16384);
        let mut seen = false;
        let err = reader
            .for_each_batch::<io::Error>(false, true, false, true, |batch| {
                assert_eq!(batch.len(), 1);
                assert_eq!(batch[0].data, want);
                seen = true;
                Ok(())
            })
            .unwrap_err();
        assert!(seen);
        assert_eq!(err.to_string(), "line 1027: expected > followed by a record ID");
    }

    #[test]
    fn regular_fasta_copies_overlapping_row_ends_and_replays_hidden_crlf() {
        for width in [31, 32, 33, 60, 63, 64, 65] {
            let mut row = b"aCgT".repeat(17);
            row.truncate(width);
            row.extend_from_slice(b"\r\n");
            let mut input = b">one\n".to_vec();
            let start = input.len();
            input.extend_from_slice(&row.repeat(160));
            let end = input.len();
            input.extend_from_slice(b">two\n");
            let pos = start + 17 * row.len() + width / 2;
            // Keep both predicted line endings intact. An additional
            // separator inside a row must still be removed on replay.
            input[pos..pos + 4].copy_from_slice(b"n>\xffa");
            for hidden in [false, true] {
                if hidden {
                    input[pos + 4..pos + 6].copy_from_slice(b"\r\n");
                }
                let want: Vec<_> = input[start..end].iter()
                    .filter(|&&c| c != b'\r' && c != b'\n')
                    .map(u8::to_ascii_uppercase)
                    .collect();
                let mut reader = records(Format::Fasta, input.clone(), input.len());
                let mut record = Record::default();
                let mode = Decode { fold: true, classify: true, parallel: false };
                assert!(reader.read_record(&mut record, true, mode).unwrap());
                assert_eq!(record.data, want);
                assert_eq!(record.raw, input[..end]);
                assert_eq!(reader.number, 161 + u64::from(hidden));
                for span in record.clean {
                    assert!(record.data[span].iter().all(|b| b"ACGT".contains(b)));
                }
            }
        }
    }

    #[test]
    fn prefetched_crlf_and_canonical_hints_survive_partial_rows_and_reuse() {
        let mut raw = b">one\n".to_vec();
        raw.extend_from_slice(&b"acgtACGT\r\n".repeat(600));
        // Force a raw read boundary between CR and LF.
        let mut tail = raw.split_off(raw.len() - 1);
        tail.extend_from_slice(b">two\nacng\r\n>three\nA\r");
        let reader = Records {
            reader: Box::new(io::Cursor::new(raw).chain(io::Cursor::new(tail))),
            regular: true,
            prefetch: true,
            format: Format::Fasta,
            windows: fasta::Windows::default(),
            line: Vec::new(),
            number: 0,
        };
        let mut decoded = Vec::new();
        reader
            .for_each_batch::<io::Error>(true, true, true, true, |batch| {
                for r in batch {
                    for span in &r.clean {
                        assert!(r.data[span.clone()].iter().all(|b| b"ACGT".contains(b)));
                    }
                    decoded.push((r.id.clone(), r.data.clone()));
                }
                Ok(())
            })
            .unwrap();
        assert_eq!(
            decoded,
            [
                ("one".to_owned(), b"ACGTACGT".repeat(600)),
                ("two".to_owned(), b"ACNG".to_vec()),
                ("three".to_owned(), b"A\r".to_vec()),
            ]
        );
    }

    #[test]
    fn read_ahead_delivers_prior_records_before_a_parse_error() {
        let reader = records(Format::Fasta, b">a\nac\n>b\nac\n>c\nac\n> \n", 3);
        let mut ids = String::new();
        let err = reader
            .for_each_batch::<io::Error>(true, true, true, true, |batch| {
                assert_eq!(batch.len(), 3);
                for record in batch {
                    ids.push_str(&record.id);
                    assert_eq!(record.data, b"AC");
                    assert!(record.raw.ends_with(b"\nac\n"));
                }
                Ok(())
            })
            .unwrap_err();
        assert_eq!(ids, "abc");
        assert_eq!(err.to_string(), "line 7: expected > followed by a record ID");
    }

    #[test]
    fn visitor_error_stops_read_ahead() {
        let mut reader = records(Format::Fasta, b">a\nac\n".repeat(3 * BATCH_RECORDS), 5);
        reader.prefetch = true;
        let err = reader
            .for_each_batch::<io::Error>(false, false, true, false, |batch| {
                assert_eq!(batch[0].id, "a");
                assert_eq!(batch[0].data, b"ac");
                assert!(batch[0].raw.is_empty());
                Err(io::ErrorKind::BrokenPipe.into())
            })
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
    }

    #[test]
    fn folding_leaves_wrapped_fastq_and_quality_intact() {
        let input = b"@ab desc\r\nat\r\ng\r\n+ab\r\nx\r\nyz";
        let reader = records(Format::Fastq, input, 2);
        let mut count = 0;
        reader
            .for_each_batch::<io::Error>(true, true, false, true, |batch| {
                count += 1;
                assert_eq!(batch.len(), 1);
                assert_eq!(batch[0].id, "ab");
                assert_eq!(batch[0].data, b"ATG");
                assert_eq!(batch[0].raw, input);
                Ok(())
            })
            .unwrap();
        assert_eq!(count, 1);
    }

    #[test]
    fn fastq_reuses_batches_and_reports_truncated_quality_after_the_valid_prefix() {
        let mut input = b"@a\nat\n+\nxy\n".repeat(2 * BATCH_RECORDS);
        input.extend_from_slice(b"@b\ng\n+\nz\n@c\nag\n+\nx\n");
        let mut sizes = Vec::new();
        let err = records(Format::Fastq, input, 71)
            .for_each_batch::<io::Error>(true, true, true, false, |batch| {
                sizes.push(batch.len());
                for record in batch {
                    if record.id == "a" {
                        assert_eq!(record.data, b"AT");
                        assert_eq!(record.raw, b"@a\nat\n+\nxy\n");
                    } else {
                        assert_eq!(record.id, "b");
                        assert_eq!(record.data, b"G");
                        assert_eq!(record.raw, b"@b\ng\n+\nz\n");
                    }
                }
                Ok(())
            })
            .unwrap_err();
        assert_eq!(sizes, [BATCH_RECORDS, BATCH_RECORDS, 1]);
        assert_eq!(err.to_string(), "c: truncated FASTQ quality");
    }

    #[test]
    fn mixed_lengths_isolate_oversized_records_then_resume_batching() {
        let mut input = b">a\nac\n".to_vec();
        for _ in 0..3 {
            input.extend_from_slice(b">long\n");
            input.extend(std::iter::repeat_n(b'g', LONG_BATCH_BYTES + 1));
            input.push(b'\n');
        }
        input.extend_from_slice(b">b\nct\n>c\nag\n>d\ntg\n>e\naa\n");
        let mut ids = String::new();
        let mut grouped = false;
        records(Format::Fasta, input, 65536)
            .for_each_batch::<io::Error>(false, true, true, true, |batch| {
                grouped |= batch.len() > 1;
                for record in batch.iter() {
                    ids.push_str(&record.id);
                    if record.id == "long" {
                        assert_eq!(batch.len(), 1);
                        assert_eq!(record.data.len(), LONG_BATCH_BYTES + 1);
                        assert!(record.data.iter().all(|&b| b == b'G'));
                    } else {
                        assert_eq!(record.data.len(), 2);
                    }
                }
                Ok(())
            })
            .unwrap();
        assert_eq!(ids, "alonglonglongbcde");
        assert!(grouped);
    }

    #[test]
    fn parallel_fasta_groups_megabase_records_before_an_oversized_tail() {
        let mut input = Vec::new();
        for (header, len) in [
            (b">a\n", BATCH_BYTES),
            (b">b\n", BATCH_BYTES),
            (b">c\n", LONG_BATCH_BYTES),
        ] {
            input.extend_from_slice(header);
            input.extend(std::iter::repeat_n(b'a', len));
            input.push(b'\n');
        }
        input.extend_from_slice(b">d\nat\n>e\ncg\n");
        let mut batches = Vec::new();
        records(Format::Fasta, input, fasta::BUFFER)
            .for_each_batch::<io::Error>(false, false, true, false, |batch| {
                batches.push(batch.iter().map(|r| r.id.as_str()).collect::<String>());
                Ok(())
            })
            .unwrap();
        assert_eq!(batches, ["ab", "c", "de"]);
    }

    #[test]
    fn window_release_precedes_eof_and_keeps_physical_line_numbers() {
        let mut raw = b">one\n".to_vec();
        raw.resize(2 * fasta::BUFFER - 1, b'a');
        raw.extend_from_slice(b"\r\n>two\ntt\n> \n");
        let mut input = records(Format::Fasta, raw, fasta::BUFFER);
        input.split_fasta(6);
        let mut parts = Vec::new();
        let error = input
            .for_each_batch::<io::Error>(false, true, false, true, |batch| {
                let [r] = batch else { panic!("unexpected batch") };
                parts.push((r.id.clone(), r.more, r.data.len(), *r.data.last().unwrap()));
                Ok(())
            })
            .unwrap_err();
        assert_eq!(
            parts,
            [
                ("one".into(), true, 2 * fasta::BUFFER - 5, b'\r'),
                ("one".into(), false, 5, b'A'),
                ("two".into(), false, 2, b'T'),
            ]
        );
        assert_eq!(error.to_string(), "line 5: expected > followed by a record ID");
    }

    #[test]
    fn streams_and_serial_search_stop_before_the_next_read() {
        struct UnexpectedRead;
        impl Read for UnexpectedRead {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                panic!("read past the first record")
            }
        }

        for (regular, parallel) in [(false, true), (true, false)] {
            let input = b"@a\nac\n+\nxy\n".as_slice().chain(UnexpectedRead);
            let reader = Records {
                reader: Box::new(BufReader::new(input)),
                regular,
                prefetch: false,
                format: Format::Fastq,
                windows: fasta::Windows::default(),
                line: Vec::new(),
                number: 0,
            };
            let err = reader
                .for_each_batch::<io::Error>(false, false, parallel, false, |batch| {
                    assert_eq!(batch.len(), 1);
                    assert_eq!(batch[0].data, b"ac");
                    Err(io::ErrorKind::BrokenPipe.into())
                })
                .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
        }
    }
}
