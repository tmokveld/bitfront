use crate::args::{Count, SearchFormat};
use bitfront::search::{Detail, Event};
use std::io::{self, Write};

pub struct Aggregate {
    count: Option<Count>, // None requests the full summary.
    json: bool,
    records: u64,
    matched: u64,
    hits: u64,
    by_cost: Vec<u64>,
}

impl Aggregate {
    pub fn new(count: Option<Count>, format: Option<SearchFormat>, k: usize) -> io::Result<Self> {
        let json = match format {
            None | Some(SearchFormat::Text) => false,
            Some(SearchFormat::Json) => true,
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "use --output-format text or json for --count or --summary",
                ));
            }
        };
        Ok(Self {
            count,
            json,
            records: 0,
            matched: 0,
            hits: 0,
            by_cost: if count.is_none() {
                vec![0; k + 1]
            } else {
                Vec::new()
            },
        })
    }

    pub fn detail(&self) -> Detail {
        match self.count {
            Some(Count::Records) => Detail::Presence,
            _ => Detail::Endpoints,
        }
    }

    pub fn event(&mut self, event: Event) {
        match event {
            Event::End { found } => {
                self.records += 1;
                self.matched += u64::from(found);
            }
            Event::Endpoint { score, .. } => {
                self.hits += 1;
                if self.count.is_none() {
                    self.by_cost[score] += 1;
                }
            }
            Event::Match(_) => unreachable!("aggregates never request paths"),
        }
    }

    pub fn finish(self, out: &mut impl Write) -> io::Result<bool> {
        if let Some(count) = self.count {
            let (key, n) = match count {
                Count::Hits => ("hits", self.hits),
                Count::Records => ("matched_records", self.matched),
            };
            if self.json {
                writeln!(out, "{{\"{key}\":{n}}}")?;
            } else {
                writeln!(out, "{n}")?;
            }
        } else {
            if self.json {
                write!(
                    out,
                    "{{\"records\":{},\"matched_records\":{},\"hits\":{},\"hits_by_cost\":",
                    self.records, self.matched, self.hits
                )?;
                serde_json::to_writer(&mut *out, &self.by_cost)?;
                writeln!(out, "}}")?;
            } else {
                writeln!(out, "records: {}", self.records)?;
                writeln!(out, "matched_records: {}", self.matched)?;
                writeln!(out, "hits: {}", self.hits)?;
                writeln!(out, "hits_by_cost: {:?}", self.by_cost)?;
            }
        }
        out.flush()?;
        Ok(self.matched != 0)
    }
}
