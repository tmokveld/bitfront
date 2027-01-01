#![forbid(unsafe_code)]

mod aggregate;
mod args;
mod consensus;
mod diagnostic;
mod graph;
mod input;
mod line;
mod pair;
mod render;
mod schema;
mod windows;

use aggregate::Aggregate;
use args::{Cli, Color, Command, HitFormat, Input, Pattern, Search, SearchFormat, at};
use bitfront::search::{
    Alphabet, Buffers, Detail, Event, Options, Overhang, PreparedText, Searcher, Strand, VisitError,
};
use input::{Format, Record, Records};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::process::ExitCode;

impl PreparedText for Record {
    fn bytes(&self) -> &[u8] {
        &self.data
    }

    fn canonical_spans(&self) -> &[std::ops::Range<usize>] {
        &self.clean
    }
}

type Sink = BufWriter<Box<dyn Write>>;

fn sink(path: &Path) -> io::Result<Sink> {
    let out: Box<dyn Write> = if path == Path::new("-") {
        Box::new(io::stdout())
    } else {
        Box::new(File::create_new(path).map_err(|e| at(path, e))?)
    };
    Ok(BufWriter::new(out))
}

// Visitor cancellation crosses both the search and reader layers. Keep a
// completed prefix distinct from parse, computation and output failures.
enum Stop {
    Limit,
    Failure(io::Error),
}

impl From<io::Error> for Stop {
    fn from(error: io::Error) -> Self {
        Self::Failure(error)
    }
}

impl From<VisitError<Stop>> for Stop {
    fn from(error: VisitError<Stop>) -> Self {
        match error {
            VisitError::Search(e) => Self::Failure(e.into()),
            VisitError::Visitor(stop) => stop,
        }
    }
}

struct Writer {
    display: BufWriter<io::Stderr>,
    context: Option<usize>,
    color: bool,
    matches: Option<Sink>,
    format: HitFormat,
    aggregate: Option<Aggregate>,
    remaining: Option<usize>,
    sam: bool,
    records: Option<Sink>,
    pending_eol: &'static [u8],
    invert: bool,
    counts: Option<Vec<u64>>,
    selected: bool,
}

impl Writer {
    fn detail(&self) -> Detail {
        if let Some(aggregate) = &self.aggregate {
            aggregate.detail()
        } else if self.context.is_some() || self.matches.is_some() {
            Detail::Alignments
        } else if self.counts.is_some() {
            Detail::Endpoints
        } else {
            Detail::Presence
        }
    }

    fn event(
        &mut self,
        record: &Record,
        searcher: &Searcher<'_>,
        patterns: &[Pattern],
        (offset, original): (usize, &[u8]),
        event: Event,
        mut pending: Option<&mut windows::Rows>,
    ) -> io::Result<()> {
        if let Some(aggregate) = &mut self.aggregate {
            return aggregate.event(&record.id, event);
        }
        let score = match event {
            Event::End { found } => {
                if found != self.invert {
                    if let Some(records) = &mut self.records {
                        // A file can end mid-line. Terminate it only if another
                        // selected record follows, or we'd change the final record.
                        if !self.pending_eol.is_empty() {
                            records.write_all(self.pending_eol)?;
                        }
                        records.write_all(&record.raw)?;
                        if let Some(left) = &mut self.remaining {
                            *left -= 1;
                        }
                        self.pending_eol = match record.raw.last() {
                            Some(b'\n') => b"",
                            // A bare CR was data; appending just LF would lose it.
                            Some(b'\r') => b"\r\n",
                            _ => b"\n",
                        };
                    }
                    self.selected = true;
                }
                return Ok(());
            }
            Event::Endpoint { score, .. } => score,
            Event::Match(m) => {
                let pattern = searcher.pattern(m.pattern_index, Strand::Forward).unwrap();
                let (strand, oriented) = match m.strand {
                    Strand::Forward => ('+', &pattern[m.pattern.clone()]),
                    Strand::Reverse => {
                        let reverse = searcher.pattern(m.pattern_index, Strand::Reverse).unwrap();
                        (
                            '-',
                            &reverse[pattern.len() - m.pattern.end..pattern.len() - m.pattern.start],
                        )
                    }
                };
                let hit = render::Hit {
                    pattern_id: &patterns[m.pattern_index].id,
                    record_id: &record.id,
                    pattern,
                    span: m.pattern,
                    oriented,
                    strand,
                    text: original,
                    offset,
                    alignment: &m.alignment,
                };
                let lane = 2 * m.pattern_index + usize::from(m.strand == Strand::Reverse);
                if let Some(context) = self.context {
                    windows::write_row(
                        &mut self.display,
                        pending.as_deref_mut(),
                        lane,
                        false,
                        |mut out| hit.grep(&mut out, context, self.color),
                    )?;
                }
                if let Some(out) = &mut self.matches {
                    windows::write_row(out, pending, lane, true, |mut out| match self.format {
                        HitFormat::Tsv => hit.tsv(&mut out, self.sam),
                        HitFormat::Jsonl => hit.jsonl(&mut out, self.sam),
                    })?;
                }
                if let Some(left) = &mut self.remaining {
                    *left -= 1;
                }
                m.alignment.score
            }
        };
        if let Some(counts) = &mut self.counts {
            counts[score] += 1;
        }
        Ok(())
    }

    fn finish(mut self) -> io::Result<bool> {
        if let Some(aggregate) = self.aggregate {
            return aggregate.finish(&mut io::stdout().lock());
        }
        for mut out in [self.matches, self.records].into_iter().flatten() {
            out.flush()?;
        }
        if let Some(histogram) = self.counts {
            render::statistics(&mut self.display, &histogram)?;
        }
        self.display.flush()?;
        Ok(self.selected)
    }
}

fn batch_stdout() -> io::Result<BufWriter<impl Write>> {
    // Stdout silently discards Unix EBADF writes. A File reports a
    // misdirected read-only descriptor, including on the final flush.
    #[cfg(unix)]
    let stdout = {
        use std::os::fd::AsFd;
        std::fs::File::from(io::stdout().as_fd().try_clone_to_owned()?)
    };
    #[cfg(not(unix))]
    let stdout = io::stdout().lock();
    Ok(BufWriter::new(stdout))
}

fn configure_threads(threads: Option<std::num::NonZeroUsize>) -> io::Result<usize> {
    let threads = threads.map_or_else(
        || std::thread::available_parallelism().map_or(1, usize::from),
        usize::from,
    );
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .map_err(io::Error::other)?;
    Ok(threads)
}

fn run(cli: Cli) -> io::Result<bool> {
    let mut context = None;
    let mut color = false;
    let mut format = HitFormat::Tsv;
    let mut aggregate = None;
    let mut search = match cli.command {
        Command::Schema { command, action } => {
            let mut out = BufWriter::new(io::stdout().lock());
            schema::write(&mut out, command.as_deref(), action.as_deref())?;
            out.flush()?;
            return Ok(true);
        }
        Command::Graph(graph) => return graph.run(cli.threads),
        Command::Estimate(estimate) => return estimate.run(cli.threads),
        Command::Consensus(consensus) => return consensus.run(cli.threads),
        Command::Align {
            pair,
            score_only,
            stats,
            color,
        } => return pair.run(score_only, stats, color, cli.threads),
        Command::Distance(pair) => return pair.run(true, false, Color::Never, cli.threads),
        Command::Search {
            mut search,
            count,
            summary,
            output_format,
        } => {
            if count.is_some() || summary {
                aggregate = Some((count, output_format));
            } else {
                format = match output_format {
                    None | Some(SearchFormat::Tsv) => HitFormat::Tsv,
                    Some(SearchFormat::Jsonl) => HitFormat::Jsonl,
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "use --output-format tsv or jsonl for search hits",
                        ));
                    }
                };
                search.matches.get_or_insert_with(|| "-".into());
            }
            search
        }
        Command::Grep {
            search,
            output_format,
            context: flank,
            color: choice,
        } => {
            format = output_format.unwrap_or_default();
            context = Some(flank);
            color = choice.enabled(&io::stderr());
            search
        }
        Command::Filter {
            mut search,
            output_format,
        } => {
            format = output_format.unwrap_or_default();
            search.selection.output.get_or_insert_with(|| "-".into());
            search
        }
        Command::Agrep {
            pattern,
            k,
            ignore_case,
            mut selection,
            paths,
        } => {
            selection.output.get_or_insert_with(|| "-".into());
            Search {
                input: Input::text(pattern, k, ignore_case, paths),
                hits: Default::default(),
                selection,
                matches: None,
                sam: false,
            }
        }
    };
    let records = search.selection.output.as_deref();
    let matches = search.matches.as_deref();
    let remaining = search.selection.limit.map(|n| n.get());
    if remaining.is_some() && records.is_some() && (matches.is_some() || context.is_some()) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--limit requires either hit output or record output, not both",
        ));
    }
    if search.selection.invert && records.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--invert requires filtered record output (-o)",
        ));
    }
    if matches.is_some() && matches == records {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "use different destinations for --matches and --output",
        ));
    }
    let input = &mut search.input;
    let patterns = input.patterns()?;
    let aggregate = aggregate
        .map(|(count, format)| Aggregate::new(count, format, input.k))
        .transpose()?;
    // create_new protects existing inputs, but creating a missing input as
    // an output would let a later iteration read back our own writes. Check
    // existence before creating either file, including through path aliases.
    if [matches, records]
        .into_iter()
        .flatten()
        .any(|p| p != Path::new("-"))
    {
        for path in &input.paths {
            if path != Path::new("-") {
                path.metadata().map_err(|e| at(path, e))?;
            }
        }
    }
    let threads = configure_threads(cli.threads)?;
    let mut writer = Writer {
        display: BufWriter::new(io::stderr()),
        context,
        color,
        matches: matches.map(sink).transpose()?,
        format,
        remaining,
        sam: search.sam,
        records: records.map(sink).transpose()?,
        pending_eol: b"",
        invert: search.selection.invert,
        counts: (!cli.no_stats && aggregate.is_none()).then(|| vec![0; input.k + 1]),
        aggregate,
        selected: false,
    };
    if format == HitFormat::Tsv
        && let Some(out) = &mut writer.matches
    {
        render::header(out)?;
    }
    let bytes: Vec<_> = patterns.iter().map(|q| q.bytes.as_slice()).collect();
    let detail = writer.detail();
    let mut buffers = Buffers::default();
    for path in &input.paths {
        let mut reader = Records::open(path, input.format).map_err(|e| at(path, e))?;
        let sequence = reader.format != Format::Text;
        let fold = sequence || input.ignore_case;
        let alphabet = if sequence {
            input.alphabet
        } else {
            Alphabet::Literal
        };
        let options = Options {
            alphabet,
            reverse_complement: sequence && !input.no_rc,
            ignore_case: fold,
            max_n_frac: input.max_n_frac,
            mode: search.hits.mode(),
            overhang: input.overhang.map(|cost| Overhang {
                cost,
                max: input.max_overhang,
            }),
        };
        let searcher = Searcher::new(&bytes, input.k, options)?;
        let classify = searcher.uses_canonical_spans();
        let original_case = !sequence && fold && detail == Detail::Alignments;
        let preserve = writer.records.is_some() || original_case;
        let needs_id = writer.context.is_some()
            || writer.matches.is_some()
            || writer.aggregate.as_ref().is_some_and(Aggregate::needs_id);
        let prefix = (input.paths.len() > 1 && needs_id).then(|| format!("{}:", path.display()));
        let parallel = threads > 1 && path != Path::new("-");
        let mut windows = windows::Windows::default();
        // Windows can see later lanes before earlier ones. For a preview
        // use ordered whole-record delivery, never spill an unbounded tail.
        if !preserve && reader.format == Format::Fasta && remaining.is_none() {
            windows.configure(&mut reader, &bytes, input.k, options, context.unwrap_or(0));
        }
        let result = reader.for_each_batch(preserve, fold, parallel, classify, |records| {
            if let Some(prefix) = &prefix {
                for record in records.iter_mut() {
                    record.id.insert_str(0, prefix);
                }
            }
            if let [part] = records
                && (part.more || windows.active())
            {
                windows.process(part, &searcher, &patterns, &mut buffers, &mut writer)?;
                return Ok(());
            }
            searcher.visit_batch(records, &mut buffers, detail, |index, event| {
                let record = &records[index];
                let original = if original_case {
                    &record.raw[..record.data.len()]
                } else {
                    &record.data
                };
                writer.event(record, &searcher, &patterns, (0, original), event, None)?;
                if writer.remaining == Some(0) {
                    return Err(Stop::Limit);
                }
                Ok(())
            })?;
            Ok(())
        });
        match result {
            Ok(()) => {}
            Err(Stop::Limit) => {
                // A hit limit can interrupt a record before its End event.
                writer.selected = true;
                break;
            }
            Err(Stop::Failure(e)) => return Err(at(path, e)),
        }
    }
    writer.finish()
}

fn main() -> ExitCode {
    let cli = match diagnostic::parse() {
        Ok(cli) => cli,
        Err(status) => return status,
    };
    let format = cli.error_format;
    match run(cli) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) if e.kind() == io::ErrorKind::BrokenPipe => ExitCode::SUCCESS,
        Err(e) => {
            diagnostic::report(format, &e);
            ExitCode::from(2)
        }
    }
}
