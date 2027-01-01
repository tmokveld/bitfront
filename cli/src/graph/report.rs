//! Extra fields are assembled only for the explicit tabular reports.
use super::{Answer, Batch, Output, alignment_error, invalid, placement_window};
use crate::line;
use bitfront::{
    CigarFormat,
    graph::{
        Selection, Strand, StrandEvidence, StrandOutcome, StrandPlacement, StrandScore,
        WalkEvidence, WalkOutcome, WalkResult, batch::alternative_window,
    },
};
use std::{
    io::{self, Write},
    num::NonZeroUsize,
};

pub(crate) const STRAND_FIELDS: [&str; 6] = [
    "forward_status",
    "forward_score",
    "reverse_status",
    "reverse_score",
    "strand_tied",
    "strand_margin",
];
pub(crate) const WALK_FIELDS: [&str; 11] = [
    "alternative_status",
    "alternative_score",
    "alternative_strand",
    "walk_tied",
    "walk_margin",
    "alternative_query_start",
    "alternative_query_end",
    "alternative_start_cut",
    "alternative_end_cut",
    "alternative_walk",
    "alternative_cigar",
];

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Report {
    Scores,
    Paths,
    Alternative,
    Both,
}

struct Row {
    answer: Answer,
    strands: Option<StrandEvidence>,
    other: Option<(WalkEvidence, Option<StrandPlacement>)>,
}

impl From<Selection<StrandScore>> for Row {
    fn from(r: Selection<StrandScore>) -> Self {
        let (primary, strands) = r.into_parts();
        Self {
            answer: Answer::StrandScore(primary),
            strands: Some(strands),
            other: None,
        }
    }
}
impl From<Selection<StrandPlacement>> for Row {
    fn from(r: Selection<StrandPlacement>) -> Self {
        let (primary, strands) = r.into_parts();
        Self {
            answer: Answer::StrandPath(primary),
            strands: Some(strands),
            other: None,
        }
    }
}
impl From<WalkResult> for Row {
    fn from(r: WalkResult) -> Self {
        let (primary, other, walks, strands) = r.into_parts();
        Self {
            answer: Answer::StrandPath(primary),
            strands,
            other: Some((walks, other)),
        }
    }
}

impl Batch {
    pub(super) fn report(
        &self,
        out: &mut impl Write,
        threads: Option<NonZeroUsize>,
        output: Output,
        report: Report,
    ) -> io::Result<()> {
        if output == Output::Gaf {
            return Err(invalid(
                "--strand-evidence and --alternative require TSV or JSONL, GAF cannot carry these fields",
            ));
        }
        let (scoring, mut aligner, target) = self.prepare(threads)?;
        let policy = self.strand.map(Into::into).unwrap_or_default();
        let dag = target.dag();
        if output == Output::Tsv {
            output.columns(out, report != Report::Scores, true)?;
            if report != Report::Alternative {
                for column in STRAND_FIELDS {
                    write!(out, "\t{column}")?;
                }
            }
            if matches!(report, Report::Alternative | Report::Both) {
                for column in WALK_FIELDS {
                    write!(out, "\t{column}")?;
                }
            }
            writeln!(out)?;
        }
        self.records(out, |out, slots, index| {
            let mut emit = |i: usize, row: Row| {
                output.fields(out, scoring.mode, *index, &slots[i], &row.answer)?;
                let json = output == Output::Jsonl;
                if let Some(s) = row.strands {
                    orientation(out, json, s)?;
                }
                if let Some((w, h)) = &row.other {
                    competitor(out, json, *w, h.as_ref())?;
                }
                output.finish(out)?;
                *index = index
                    .checked_add(1)
                    .ok_or_else(|| invalid("too many queries"))?;
                Ok::<_, io::Error>(())
            };
            match report {
                Report::Scores => {
                    for (i, row) in aligner
                        .strands(policy)
                        .evidence()
                        .score_batch(slots, dag)
                        .into_iter()
                        .enumerate()
                    {
                        emit(i, row.map_err(alignment_error)?.into())?;
                    }
                }
                Report::Paths => {
                    let mut view = aligner.strands(policy).evidence();
                    let groups = slots.chunks(placement_window(dag));
                    for (i, row) in groups.flat_map(|q| view.align_batch(q, dag)).enumerate() {
                        emit(i, row.map_err(alignment_error)?.into())?;
                    }
                }
                Report::Alternative | Report::Both => {
                    let window = alternative_window(dag);
                    for (block, queries) in slots.chunks(window).enumerate() {
                        let rows = if report == Report::Both {
                            aligner
                                .strands(policy)
                                .evidence()
                                .alternatives()
                                .align_batch(queries, dag)
                        } else {
                            aligner
                                .strands(policy)
                                .alternatives()
                                .align_batch(queries, dag)
                        };
                        for (i, row) in rows.into_iter().enumerate() {
                            emit(block * window + i, row.map_err(alignment_error)?.into())?;
                        }
                    }
                }
            }
            Ok(())
        })
    }
}

fn label(out: &mut impl Write, json: bool, name: &str, value: Option<&str>) -> io::Result<()> {
    if json && let Some(s) = value {
        write!(out, ",\"{name}\":")?;
        line::json_string(out, s)
    } else {
        line::nullable(out, json, name, value)
    }
}

fn orientation(out: &mut impl Write, json: bool, e: StrandEvidence) -> io::Result<()> {
    for (i, value) in [(0, e.forward()), (2, e.reverse())] {
        let (status, score) = match value {
            StrandOutcome::NotRequested => ("not_requested", None),
            StrandOutcome::Miss => ("miss", None),
            StrandOutcome::Score(n) => ("hit", Some(n)),
        };
        label(out, json, STRAND_FIELDS[i], Some(status))?;
        line::nullable(out, json, STRAND_FIELDS[i + 1], score)?;
    }
    line::nullable(out, json, STRAND_FIELDS[4], e.tied())?;
    line::nullable(out, json, STRAND_FIELDS[5], e.margin())
}

fn competitor(
    out: &mut impl Write,
    json: bool,
    w: WalkEvidence,
    h: Option<&StrandPlacement>,
) -> io::Result<()> {
    let status = match w.outcome() {
        WalkOutcome::NoHit => "no_hit",
        WalkOutcome::Miss => "miss",
        WalkOutcome::Absent => "absent",
        WalkOutcome::Hit(_) => "hit",
    };
    label(out, json, WALK_FIELDS[0], Some(status))?;
    line::nullable(out, json, WALK_FIELDS[1], h.map(StrandPlacement::score))?;
    label(
        out,
        json,
        WALK_FIELDS[2],
        h.map(|p| match p.strand {
            Strand::Forward => "+",
            Strand::Reverse => "-",
        }),
    )?;
    line::nullable(out, json, WALK_FIELDS[3], w.tied())?;
    line::nullable(out, json, WALK_FIELDS[4], w.margin())?;
    line::nullable(out, json, WALK_FIELDS[5], h.map(|p| p.query.start))?;
    line::nullable(out, json, WALK_FIELDS[6], h.map(|p| p.query.end))?;
    line::nullable(out, json, WALK_FIELDS[7], h.map(|p| p.oriented.start))?;
    line::nullable(out, json, WALK_FIELDS[8], h.map(|p| p.oriented.end))?;
    if let Some(p) = h {
        out.write_all(if json {
            b",\"alternative_walk\":"
        } else {
            b"\t"
        })?;
        serde_json::to_writer(&mut *out, &p.oriented.alignment.walk)?;
        let cigar = p.cigar(CigarFormat::Extended);
        if json {
            write!(out, ",\"alternative_cigar\":\"{cigar}\"")
        } else {
            write!(out, "\t{cigar}")
        }
    } else {
        line::nullable(out, json, WALK_FIELDS[9], None::<usize>)?;
        line::nullable(out, json, WALK_FIELDS[10], None::<usize>)
    }
}
