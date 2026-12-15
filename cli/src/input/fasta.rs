//! Decode complete FASTA records or overlapping windows of a long record.
//! Raw offsets stay with the reader; only normalized sequence offsets leave it.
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

// Reduce blocks to vectorize the common uppercase case, but stop at
// the first dirty block on lowercase and ambiguous references.
fn canonical(bytes: &[u8]) -> bool {
    bytes.chunks(1024).all(|chunk| {
        let mut clean = true;
        for &c in chunk {
            clean &= (c == b'A') | (c == b'C') | (c == b'G') | (c == b'T');
        }
        clean
    })
}

impl Decode {
    // Prove uppercase A/C/G/T without rewriting an already clean range.
    // A failed certificate means unknown, never a reason to reject a hit.
    fn normalize(self, bytes: &mut [u8]) -> bool {
        if self.classify && canonical(bytes) {
            return true;
        }
        if self.fold {
            bytes.make_ascii_uppercase();
        }
        self.classify && canonical(bytes)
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
            if (32..=64).contains(&self.bases) {
                // Two fixed-size copies cover the row, overlapping for short widths.
                dest[..32].copy_from_slice(&line[..32]);
                dest[self.bases - 32..].copy_from_slice(&line[self.bases - 32..self.bases]);
            } else {
                dest.copy_from_slice(&line[..self.bases]);
            }
        }
        let clean = mode.normalize(data);
        (clean || memchr(b'\n', data).is_none()).then_some(clean)
    }
}

// Recycle chromosome-size buffers without reserving nearly twice a
// record's length. Grow geometrically, rounded up to whole input blocks.
fn grow(bytes: &mut Vec<u8>, end: usize) {
    let capacity = bytes.capacity();
    if end >= BUFFER && end > capacity {
        let target = end.max(capacity + capacity / 4).next_multiple_of(BUFFER);
        bytes.reserve_exact(target.min(isize::MAX as usize) - bytes.len());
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
            grow(&mut self.record.data, end);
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
        // Don't grow a full sequence buffer just for a final separator.
        let dest = self.output(raw.len() - usize::from(raw.ends_with(b"\n")));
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

#[derive(Default)]
pub(super) struct Windows {
    pub overlap: usize,
    #[cfg(test)]
    pub limit: Option<usize>,
    carry: Vec<u8>,
    at_start: bool,
}

impl Windows {
    pub fn continuing(&self) -> bool {
        !self.carry.is_empty()
    }
}

pub(super) fn read(
    reader: &mut dyn BufRead,
    record: &mut Record,
    preserve: bool,
    mode: Decode,
    windows: &mut Windows,
) -> io::Result<u64> {
    let mut body = Body {
        record,
        written: 0,
        mode,
    };
    body.record.more = false;
    let mut at_start = true;
    if windows.continuing() {
        body.output(windows.overlap).copy_from_slice(&windows.carry);
        body.written = windows.overlap;
        at_start = windows.at_start;
        windows.carry.clear();
    }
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
            let end = body.record.raw.len() + raw.len();
            grow(&mut body.record.raw, end);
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
        // Aim for two raw blocks, allowing a stripe for line endings and
        // the initial header. Publish now, without waiting for another read.
        let limit = 2 * BUFFER - STRIPE;
        #[cfg(test)]
        let limit = windows.limit.unwrap_or(limit);
        if windows.overlap != 0 && body.written >= limit {
            debug_assert!(!preserve && windows.overlap <= STRIPE && windows.overlap < limit);
            windows
                .carry
                .extend_from_slice(&body.record.data[body.written - windows.overlap..body.written]);
            windows.at_start = at_start;
            body.record.more = true;
            break;
        }
    }
    body.record.data.truncate(body.written);
    Ok(lines)
}
