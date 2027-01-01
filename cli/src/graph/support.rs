//! A report describes the complete input. Emit nothing until all reads
//! have been counted successfully. Export the sorted table incrementally.
use super::{Batch, HitFormat, StrandPolicy, alignment_error, invalid};
use crate::line;
use bitfront::graph::{
    Dag,
    support::{Error, Filter, Support},
};
use clap::ValueEnum;
use std::{
    io::{self, Write},
    num::NonZeroUsize,
};

#[derive(Clone, Copy, ValueEnum)]
pub enum FilterOption {
    /// Count one deterministic paired winner per read. Ties can bias counts.
    Canonical,
    /// Omit equal strand scores, even if the walk is the same.
    ExcludeStrandTies,
    /// Omit ties between distinct walks on the chosen strands.
    ExcludeWalkTies,
    /// Omit either kind of tie, counting an exclusion only once.
    ExcludeTies,
}

impl From<FilterOption> for Filter {
    fn from(value: FilterOption) -> Self {
        match value {
            FilterOption::Canonical => Self::Canonical,
            FilterOption::ExcludeStrandTies => Self::ExcludeStrandTies,
            FilterOption::ExcludeWalkTies => Self::ExcludeWalkTies,
            FilterOption::ExcludeTies => Self::ExcludeTies,
        }
    }
}

impl Batch {
    pub(super) fn support(
        &self,
        out: &mut impl Write,
        threads: Option<NonZeroUsize>,
        option: FilterOption,
        format: HitFormat,
    ) -> io::Result<()> {
        let policy = self.strand.map(Into::into).unwrap_or_default();
        let filter = Filter::from(option);
        if filter.needs_strands() && policy != StrandPolicy::Both {
            return Err(invalid("excluding strand ties requires --strand both"));
        }
        let (_, mut worker, target) = self.prepare(threads)?;
        worker.set_batch_limits(self.batch_size, self.batch_bytes);
        let mut support = Support::new(target.dag(), policy, filter).map_err(io::Error::other)?;
        self.records(out, |_, slots, index| {
            let result = support.align_batch(&mut worker, slots);
            // The table has counted the complete valid prefix, even on failure.
            *index = support.totals().reads;
            result.map_err(|e| match e.error {
                Error::Alignment(e) => alignment_error(e),
                other => io::Error::other(other),
            })
        })?;
        let label = option.to_possible_value().unwrap();
        write_report(
            out,
            &support,
            label.get_name(),
            matches!(format, HitFormat::Jsonl),
        )
    }
}

pub(crate) const COLUMNS: [&str; 18] = [
    "type",
    "strand_policy",
    "filter",
    "reads",
    "accepted",
    "misses",
    "unpaired",
    "excluded",
    "visits",
    "traversals",
    "strand_ties",
    "walk_ties",
    "id",
    "matches",
    "mismatches",
    "deletions",
    "from",
    "to",
];

fn empty(out: &mut impl Write, n: usize) -> io::Result<()> {
    for _ in 0..n {
        out.write_all(b"\t.")?;
    }
    Ok(())
}

fn write_report(
    out: &mut impl Write,
    table: &Support<&Dag>,
    filter: &str,
    json: bool,
) -> io::Result<()> {
    let policy = match table.strands() {
        StrandPolicy::Both => "both",
        StrandPolicy::Forward => "forward",
        StrandPolicy::Reverse => "reverse",
    };
    let t = table.totals();
    if json {
        write!(
            out,
            r#"{{"type":"summary","strand_policy":"{policy}","filter":"{filter}""#
        )?;
    } else {
        writeln!(out, "{}", COLUMNS.join("\t"))?;
        write!(out, "summary\t{policy}\t{filter}")?;
    }
    for (name, value) in COLUMNS[3..12].iter().zip([
        Some(t.reads),
        Some(t.accepted),
        Some(t.misses),
        Some(t.unpaired),
        Some(t.excluded),
        Some(t.visits),
        Some(t.traversals),
        t.strand_ties,
        t.walk_ties,
    ]) {
        line::nullable(out, json, name, value)?;
    }
    if json {
        writeln!(out, "}}")?;
    } else {
        empty(out, 6)?;
        writeln!(out)?;
    }
    for v in table.vertices() {
        if json {
            writeln!(
                out,
                r#"{{"type":"vertex","id":{},"matches":{},"mismatches":{},"deletions":{}}}"#,
                v.id, v.matches, v.mismatches, v.deletions
            )?;
        } else {
            out.write_all(b"vertex")?;
            empty(out, 11)?;
            writeln!(
                out,
                "\t{}\t{}\t{}\t{}\t.\t.",
                v.id, v.matches, v.mismatches, v.deletions
            )?;
        }
    }
    for e in table.edges() {
        if json {
            writeln!(
                out,
                r#"{{"type":"edge","from":{},"to":{},"traversals":{}}}"#,
                e.from, e.to, e.traversals
            )?;
        } else {
            out.write_all(b"edge")?;
            empty(out, 8)?;
            write!(out, "\t{}", e.traversals)?;
            empty(out, 6)?;
            writeln!(out, "\t{}\t{}", e.from, e.to)?;
        }
    }
    Ok(())
}
