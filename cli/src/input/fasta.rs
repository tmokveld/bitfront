//! Decode a single record into its reusable sequence buffer. Raw offsets
//! stay with the reader; only normalized sequence offsets leave this module.
use super::Record;
use memchr::{memchr, memchr_iter};
use rayon::prelude::*;
use std::io::{self, BufRead, Read};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::thread;

pub(super) const BUFFER: usize = 4 * 1024 * 1024;
const STRIPE: usize = 1024 * 1024;

// Large regular files only: overlap reading the next raw block with
// decoding this one. Recycle two buffers, never copy through another queue.
struct Blocks {
    ready: Receiver<io::Result<Vec<u8>>>,
    recycle: SyncSender<Vec<u8>>,
    current: io::Cursor<Vec<u8>>,
}

pub(super) fn prefetch<'s>(
    scope: &'s thread::Scope<'s, '_>,
    mut input: Box<dyn BufRead + Send>,
) -> io::Result<Box<dyn BufRead + Send>> {
    let (send, ready) = sync_channel(1);
    let (recycle, returned) = sync_channel(2);
    thread::Builder::new().spawn_scoped(scope, move || {
        for mut block in [Vec::new(), Vec::new()].into_iter().chain(returned) {
            block.resize(BUFFER, 0);
            let n = loop {
                match input.read(&mut block) {
                    Ok(0) => return,
                    Ok(n) => break n,
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                    Err(e) => {
                        let _ = send.send(Err(e));
                        return;
                    }
                }
            };
            block.truncate(n);
            if send.send(Ok(block)).is_err() {
                break;
            }
        }
    })?;
    Ok(Box::new(Blocks {
        ready,
        recycle,
        current: io::Cursor::default(),
    }))
}

impl Read for Blocks {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        let n = self.fill_buf()?.read(dst)?;
        self.consume(n);
        Ok(n)
    }
}

impl BufRead for Blocks {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.current.fill_buf()?.is_empty() {
            let block = std::mem::take(&mut self.current).into_inner();
            if !block.is_empty() {
                let _ = self.recycle.send(block);
            }
            if let Ok(next) = self.ready.recv() {
                self.current = io::Cursor::new(next?);
            }
        }
        self.current.fill_buf()
    }

    fn consume(&mut self, n: usize) {
        self.current.consume(n);
    }
}

#[derive(Clone, Copy, Default)]
pub(super) struct Decode {
    pub fold: bool,
    pub classify: bool,
    pub parallel: bool,
}

impl Decode {
    // A positive result proves the whole range is uppercase A/C/G/T. False
    // means unknown, never a reason to reject a hit. Fold only ASCII letters.
    fn normalize(self, bytes: &mut [u8]) -> bool {
        if !self.classify {
            if self.fold {
                bytes.make_ascii_uppercase();
            }
            return false;
        }
        let mut clean = true;
        for b in bytes {
            let c = b.to_ascii_uppercase();
            *b = c;
            clean &= (c == b'A') | (c == b'C') | (c == b'G') | (c == b'T');
        }
        clean
    }
}

#[derive(Clone, Copy)]
struct Rows {
    bases: usize,
    stride: usize,
}

impl Rows {
    fn detect(raw: &[u8]) -> Option<Self> {
        let lf = memchr(b'\n', raw)?;
        let stride = lf + 1;
        let bases = raw[..lf].strip_suffix(b"\r").unwrap_or(&raw[..lf]).len();
        (bases != 0 && raw.len() / stride >= 4).then_some(Self { bases, stride })
    }

    // Confirm every predicted line ending. A hidden newline in a base
    // field is caught by classification or the final memchr, not by stride.
    fn decode(self, raw: &[u8], data: &mut [u8], mode: Decode) -> Option<bool> {
        let crlf = self.stride == self.bases + 2;
        for (line, dest) in raw
            .chunks_exact(self.stride)
            .zip(data.chunks_exact_mut(self.bases))
        {
            if line[self.stride - 1] != b'\n' || (line[self.stride - 2] == b'\r') != crlf {
                return None;
            }
            dest.copy_from_slice(&line[..self.bases]);
        }
        let clean = mode.normalize(data);
        (clean || memchr(b'\n', data).is_none()).then_some(clean)
    }
}

struct Body<'a> {
    record: &'a mut Record,
    written: usize,
    mode: Decode,
}

impl Body<'_> {
    // Keep the previous record's initialized storage for parallel writes.
    // Truncate to the actual decoded length only when the record is done.
    fn output(&mut self, len: usize) -> &mut [u8] {
        let end = self.written + len;
        if end > self.record.data.len() {
            self.record.data.resize(end, 0);
        }
        &mut self.record.data[self.written..end]
    }

    fn advance(&mut self, len: usize, clean: bool) {
        let start = self.written;
        self.written += len;
        if clean && len != 0 {
            if let Some(last) = self.record.clean.last_mut().filter(|r| r.end == start) {
                last.end = self.written;
            } else {
                self.record.clean.push(start..self.written);
            }
        }
    }

    // Speculate only into uncommitted output. A changed width, newline
    // convention or embedded separator replays this buffer, not the record.
    fn regular(&mut self, raw: &[u8]) -> Option<(usize, usize)> {
        let rows = Rows::detect(raw)?;
        let count = raw.len() / rows.stride;
        let raw = &raw[..count * rows.stride];
        let len = count * rows.bases;
        let mode = self.mode;
        let out = self.output(len);
        let clean = if mode.parallel && raw.len() >= 2 * STRIPE {
            let lines = STRIPE.div_ceil(rows.stride);
            raw.par_chunks(lines * rows.stride)
                .zip(out.par_chunks_mut(lines * rows.bases))
                .map(|(src, dst)| rows.decode(src, dst, mode))
                .try_reduce(|| true, |a, b| Some(a && b))?
        } else {
            rows.decode(raw, out, mode)?
        };
        self.advance(len, clean);
        Some((raw.len(), count))
    }

    fn irregular(&mut self, raw: &[u8]) -> usize {
        if raw.is_empty() {
            return 0;
        }
        let mode = self.mode;
        let dest = self.output(raw.len());
        let (mut from, mut to, mut lines) = (0, 0, 0);
        for lf in memchr_iter(b'\n', raw) {
            let line = &raw[from..lf];
            let bases = line.strip_suffix(b"\r").unwrap_or(line);
            dest[to..to + bases.len()].copy_from_slice(bases);
            to += bases.len();
            from = lf + 1;
            lines += 1;
        }
        dest[to..to + raw.len() - from].copy_from_slice(&raw[from..]);
        to += raw.len() - from;
        let clean = mode.normalize(&mut dest[..to]);
        self.advance(to, clean);
        lines
    }
}

pub(super) fn read(
    reader: &mut dyn BufRead,
    record: &mut Record,
    preserve: bool,
    mode: Decode,
) -> io::Result<u64> {
    let mut body = Body {
        record,
        written: 0,
        mode,
    };
    let mut at_start = true;
    let mut lines = 0;
    loop {
        // Match read_until's retry behavior for headers and FASTQ/text.
        let buf = match reader.fill_buf() {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            result => result?,
        };
        if buf.is_empty() {
            lines += u64::from(!at_start);
            break;
        }
        let header = memchr_iter(b'>', buf).find(|&i| if i == 0 { at_start } else { buf[i - 1] == b'\n' });
        let consumed = header.unwrap_or(buf.len());
        let raw = &buf[..consumed];
        if raw.is_empty() {
            break;
        }
        if preserve {
            body.record.raw.extend_from_slice(raw);
        }
        // Only a CR immediately before LF is a separator. A trailing CR
        // cannot be part of a certified clean range.
        if !at_start && raw[0] == b'\n' && body.written > 0 && body.record.data[body.written - 1] == b'\r' {
            body.written -= 1;
        }
        let mut rest = raw;
        if raw.len() >= 4096 {
            if !at_start && let Some(lf) = memchr(b'\n', rest) {
                lines += body.irregular(&rest[..=lf]) as u64;
                rest = &rest[lf + 1..];
            }
            if let Some((used, count)) = body.regular(rest) {
                rest = &rest[used..];
                lines += count as u64;
            }
        }
        lines += body.irregular(rest) as u64;
        at_start = raw.last() == Some(&b'\n');
        reader.consume(consumed);
        if header.is_some() {
            break;
        }
    }
    body.record.data.truncate(body.written);
    Ok(lines)
}
