use crate::args::{Count, SearchFormat};
use bitfront::search::{Detail, Event};
use std::io::{self, BufWriter, Write};

enum Report {
    Hits,
    Records,
    Summary(Vec<u64>),
    PerRecord(BufWriter<io::Stdout>),
}

pub struct Aggregate {
    report: Report,
    json: bool,
    records: u64,
    matched: u64,
    hits: u64,
}

impl Aggregate {
    pub fn new(count: Option<Count>, format: Option<SearchFormat>, k: usize) -> io::Result<Self> {
        let per_record = matches!(count, Some(Count::HitsPerRecord));
        let json = match (per_record, format) {
            (_, None) | (true, Some(SearchFormat::Tsv)) | (false, Some(SearchFormat::Text)) => false,
            (true, Some(SearchFormat::Jsonl)) | (false, Some(SearchFormat::Json)) => true,
            _ => {
                let message = if per_record {
                    "use --output-format tsv or jsonl for --count hits-per-record"
                } else {
                    "use --output-format text or json for totals or --summary"
                };
                return Err(io::Error::new(io::ErrorKind::InvalidInput, message));
            }
        };
        let report = match count {
            Some(Count::Hits) => Report::Hits,
            Some(Count::Records) => Report::Records,
            Some(Count::HitsPerRecord) => {
                let mut out = BufWriter::new(io::stdout());
                if !json {
                    out.write_all(b"text_id\thits\n")?;
                }
                Report::PerRecord(out)
            }
            None => Report::Summary(vec![0; k + 1]),
        };
        Ok(Self { report, json, records: 0, matched: 0, hits: 0 })
    }

    pub fn needs_id(&self) -> bool {
        matches!(self.report, Report::PerRecord(_))
    }

    pub fn detail(&self) -> Detail {
        match self.report {
            Report::Records => Detail::Presence,
            _ => Detail::Endpoints,
        }
    }

    pub fn event(&mut self, id: &str, event: Event) -> io::Result<()> {
        match event {
            Event::End { found } => {
                self.records += 1;
                self.matched += u64::from(found);
                // Only the final FASTA window ends a record. IDs need not be unique.
                if let Report::PerRecord(out) = &mut self.report {
                    if self.json {
                        out.write_all(b"{\"text_id\":")?;
                        serde_json::to_writer(&mut *out, id)?;
                        writeln!(out, ",\"hits\":{}}}", self.hits)?;
                    } else {
                        crate::line::field(out, id.as_bytes())?;
                        writeln!(out, "\t{}", self.hits)?;
                    }
                    self.hits = 0;
                }
            }
            Event::Endpoint { score, .. } => {
                self.hits += 1;
                if let Report::Summary(by_cost) = &mut self.report {
                    by_cost[score] += 1;
                }
            }
            Event::Match(_) => unreachable!("aggregates never request paths"),
        }
        Ok(())
    }

    pub fn finish(self, out: &mut impl Write) -> io::Result<bool> {
        match self.report {
            Report::PerRecord(mut rows) => rows.flush()?,
            Report::Summary(by_cost) if self.json => {
                write!(
                    out,
                    "{{\"records\":{},\"matched_records\":{},\"hits\":{},\"hits_by_cost\":",
                    self.records, self.matched, self.hits
                )?;
                serde_json::to_writer(&mut *out, &by_cost)?;
                writeln!(out, "}}")?;
            }
            Report::Summary(by_cost) => {
                writeln!(out, "records: {}", self.records)?;
                writeln!(out, "matched_records: {}", self.matched)?;
                writeln!(out, "hits: {}", self.hits)?;
                writeln!(out, "hits_by_cost: {by_cost:?}")?;
            }
            Report::Hits | Report::Records => {
                let (key, n) = if matches!(self.report, Report::Hits) {
                    ("hits", self.hits)
                } else {
                    ("matched_records", self.matched)
                };
                if self.json {
                    writeln!(out, "{{\"{key}\":{n}}}")?;
                } else {
                    writeln!(out, "{n}")?;
                }
            }
        }
        out.flush()?;
        Ok(self.matched != 0)
    }
}
