use super::{Answer, Output, Pair, invalid, tsv::Columns};
use crate::args::at;
use crate::input::{Format, Record, Records, Source};
use bitfront::batch::{Aligner, Error};
use std::io::{self, Write};
use std::num::NonZeroUsize;
use std::path::Path;

fn indexed(index: u64, error: io::Error) -> io::Error {
    io::Error::new(error.kind(), format!("pair {index}: {error}"))
}

struct Reader<'a> {
    path: &'a Path,
    state: State,
}

enum State {
    Unread(Option<Source>, Format),
    Decoded(Records),
}

impl<'a> Reader<'a> {
    fn open(path: &'a Path, format: Format) -> io::Result<Self> {
        let source = Source::open(path).map_err(|e| at(path, e))?;
        Ok(Self {
            path,
            state: State::Unread(Some(source), format),
        })
    }

    fn next(&mut self, record: &mut Record) -> io::Result<bool> {
        match &mut self.state {
            State::Unread(source, format) => {
                // Even sniffing the target can block a producer still writing
                // the first query. Decode each stream on its first turn.
                let records = source
                    .take()
                    .unwrap()
                    .records(*format)
                    .map_err(|e| at(self.path, e))?;
                self.state = State::Decoded(records);
                self.next(record)
            }
            State::Decoded(records) => records.next(record, false).map_err(|e| at(self.path, e)),
        }
    }

    fn reference(mut self) -> io::Result<Record> {
        let mut record = Record::default();
        if !self.next(&mut record)? || self.next(&mut Record::default())? {
            return Err(at(
                self.path,
                invalid("expected exactly one reference record"),
            ));
        }
        Ok(record)
    }
}

enum Targets<'a> {
    Paired(Reader<'a>),
    Reference(Record),
    Tsv,
}

#[derive(Default)]
struct Slot {
    query: Record,
    target: Record,
    // Both sequences in a TSV pair borrow the original line, even for binary data.
    columns: Option<Columns>,
}

impl Slot {
    fn read(
        &mut self,
        input: &mut Reader<'_>,
        targets: &mut Targets<'_>,
        index: u64,
    ) -> io::Result<bool> {
        let present = input.next(&mut self.query)?;
        match targets {
            Targets::Paired(other) => {
                if other.next(&mut self.target)? != present {
                    let short = if present { other.path } else { input.path };
                    return Err(at(
                        short,
                        invalid("mismatched record counts: missing record"),
                    ));
                }
            }
            Targets::Tsv if present => {
                let columns = Columns::parse(
                    &self.query.data,
                    index,
                    &mut self.query.id,
                    &mut self.target.id,
                )
                .map_err(|message| at(input.path, invalid(message)))?;
                self.columns = Some(columns);
            }
            _ => {}
        }
        Ok(present)
    }

    fn target<'a>(&'a self, targets: &'a Targets<'_>) -> &'a Record {
        match targets {
            Targets::Reference(record) => record,
            _ => &self.target,
        }
    }

    fn sequences<'a>(&'a self, targets: &'a Targets<'_>) -> (&'a [u8], &'a [u8]) {
        let data = &self.query.data;
        match &self.columns {
            Some(columns) => columns.sequences(data),
            None => (data, &self.target(targets).data),
        }
    }

    fn storage(&self) -> usize {
        self.query.storage() + self.target.storage()
    }
}

impl Pair {
    pub(super) fn stream(
        &mut self,
        aligner: &mut Aligner,
        output: &Output,
        out: &mut impl Write,
        threads: Option<NonZeroUsize>,
    ) -> io::Result<()> {
        let paths = self.inputs.iter().map(Path::new);
        if self.pairs && paths.len() != 2 {
            return Err(invalid("--pairs requires two files: QUERIES TARGETS"));
        }
        if paths
            .clone()
            .chain(self.reference.as_deref())
            .filter(|p| *p == Path::new("-"))
            .count()
            > 1
        {
            return Err(invalid("stdin can be read only once"));
        }
        let format = if self.pairs_tsv {
            Format::Text
        } else {
            self.input_format.unwrap_or(Format::Auto)
        };
        let mut inputs = paths.map(|path| Reader::open(path, format));
        let mut paired_query = None;
        let mut targets = if let Some(path) = &self.reference {
            Targets::Reference(Reader::open(path, format)?.reference()?)
        } else if let Some(target) = self.reference_string.take() {
            Targets::Reference(Record {
                id: "1".into(),
                data: target.into_bytes(),
                ..Record::default()
            })
        } else if self.pairs {
            // Rendezvous with both writers in argument order before reading.
            let mut open = || inputs.next().unwrap().map_err(|e| indexed(0, e));
            paired_query = Some(open()?);
            Targets::Paired(open()?)
        } else {
            Targets::Tsv
        };
        crate::configure_threads(threads)?;
        let max_pairs = self.batch_size.map_or(1024, NonZeroUsize::get);
        let max_bytes = self.batch_bytes.map_or(1024 * 1024, NonZeroUsize::get);
        let mut slots = Vec::new();
        let mut index = 0;
        output.header(out, true)?;
        for input in paired_query.into_iter().map(Ok).chain(inputs) {
            let mut input = input.map_err(|e| indexed(index, e))?;
            loop {
                let mut n = 0;
                let mut bytes = 0;
                let end = loop {
                    if n == slots.len() {
                        slots.push(Slot::default());
                    }
                    let slot = &mut slots[n];
                    match slot.read(&mut input, &mut targets, index + n as u64) {
                        Ok(true) => {}
                        end => break end,
                    }
                    n += 1;
                    bytes += slot.storage();
                    if n == max_pairs || bytes >= max_bytes {
                        break Ok(true);
                    }
                };
                // A later parse error must not hide a valid prefix or an earlier compute error.
                slots.truncate(n);
                if n != 0 {
                    let result = output.chunk(out, aligner, &slots, &targets, index);
                    out.flush()?;
                    result?;
                    index += n as u64;
                    if slots[n - 1].storage() >= max_bytes {
                        slots.pop();
                    }
                }
                if !end.map_err(|e| indexed(index, e))? {
                    break;
                }
            }
        }
        Ok(())
    }
}

impl Output {
    fn chunk(
        &self,
        out: &mut impl Write,
        aligner: &mut Aligner,
        slots: &[Slot],
        targets: &Targets<'_>,
        start: u64,
    ) -> io::Result<()> {
        let pairs: Vec<_> = slots.iter().map(|slot| slot.sequences(targets)).collect();
        let mut emit = |i: usize, result: Result<Answer, Error>| {
            let index = start + i as u64;
            let answer = result.map_err(|e| indexed(index, io::Error::other(e)))?;
            let slot = &slots[i];
            let ids = (
                index,
                slot.query.id.as_str(),
                slot.target(targets).id.as_str(),
            );
            self.row(out, Some(ids), pairs[i], &answer)
        };
        if self.score_only {
            for (i, result) in aligner.score_batch(&pairs).into_iter().enumerate() {
                emit(i, result.map(Answer::Score))?;
            }
        } else {
            for (i, result) in aligner.align_batch(&pairs).into_iter().enumerate() {
                emit(i, result.map(Answer::Path))?;
            }
        }
        Ok(())
    }
}
