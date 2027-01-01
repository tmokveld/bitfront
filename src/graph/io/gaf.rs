//! GAF uses the length of every full segment on the charged path. The
//! stable cut before the walk can be outside that path.

use super::{Error, SOURCE, Target, space};
use crate::{
    AlignmentStats, CigarFormat, Op,
    graph::{Placement, Strand, StrandPlacement, strand::complement},
};
use std::io::{self, Write};

fn ambiguous(name: &str) -> bool {
    // An rGFA stable interval has a different meaning from a segment.
    let decimal = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    name.contains(['<', '>'])
        || name
            .rsplit_once(':')
            .and_then(|(_, rest)| rest.split_once('-'))
            .is_some_and(|(a, b)| decimal(a) && decimal(b))
}

fn query_id(out: &mut impl Write, name: &str) -> io::Result<()> {
    for b in name.bytes() {
        if !b.is_ascii_graphic() || matches!(b, b'%' | b'*') {
            write!(out, "%{b:02X}")?;
        } else {
            out.write_all(&[b])?;
        }
    }
    Ok(())
}

impl Target {
    fn index(&self) -> Result<&[(usize, usize)], Error> {
        if let Some(ranks) = self.ranks.get() {
            return Ok(ranks);
        }
        let mut ranks = space(self.dag.nodes().len())?;
        ranks.extend(self.dag.nodes().enumerate().map(|(i, (id, _))| (id, i + 1)));
        ranks.sort_unstable();
        Ok(self.ranks.get_or_init(|| ranks))
    }

    // Public Placement fields can be assembled by a caller, or the result
    // can be from a different graph. Validate before emitting the first byte.
    fn replay<const REVERSE: bool>(
        &self,
        query_len: usize,
        q: &[u8],
        p: &Placement,
    ) -> Result<AlignmentStats, Error> {
        let h = &p.alignment;
        if p.end != h.walk.last().copied().unwrap_or(p.start) {
            return Err(Error::Alignment("end cut disagrees with walk"));
        }
        let mut total = 0usize;
        for run in &h.runs {
            if run.len == 0 {
                return Err(Error::Alignment("empty edit run"));
            }
            total = total.checked_add(run.len).ok_or(Error::TooLarge)?;
        }
        let stats = AlignmentStats::from_runs(&h.runs, query_len, h.walk.len());
        if total - stats.deletions != q.len() || total - stats.insertions != h.walk.len() {
            return Err(Error::Alignment(
                "edit lengths disagree with query range or walk",
            ));
        }
        self.check_walk::<REVERSE>(q, p)?;
        Ok(stats)
    }

    // Keep both walk loops in the graph library. Inlining them into a
    // downstream writer can leave out-of-line DAG access on every base.
    #[inline(never)]
    fn check_walk<const REVERSE: bool>(&self, q: &[u8], p: &Placement) -> Result<(), Error> {
        let h = &p.alignment;
        let ranks = self.index()?;
        let rank = |id| {
            ranks
                .binary_search_by_key(&id, |r| r.0)
                .map(|i| ranks[i].1)
                .map_err(|_| Error::Alignment("unknown byte ID"))
        };
        let mut prev = if p.start == SOURCE { 0 } else { rank(p.start)? };
        let mut pos = 0;
        let mut walk = h.walk.iter();
        for run in &h.runs {
            if run.op == Op::Insert {
                pos += run.len;
                continue;
            }
            for &id in walk.by_ref().take(run.len) {
                let v = rank(id)?;
                if !self.dag.incoming(v).contains(&prev) {
                    return Err(Error::Alignment("walk or start cut crosses a missing edge"));
                }
                if run.op != Op::Delete {
                    let byte = if REVERSE {
                        complement(q[q.len() - 1 - pos])
                    } else {
                        q[pos]
                    };
                    if (byte == self.dag.byte(v)) != (run.op == Op::Match) {
                        return Err(Error::Alignment("edit disagrees with query or graph label"));
                    }
                    pos += 1;
                }
                prev = v;
            }
        }
        Ok(())
    }

    /// Write one [GAF](https://github.com/lh3/gfatools/blob/master/doc/rGFA.md#the-graph-alignment-format-gaf)
    /// line in the supplied query orientation (`+`). Use the full original
    /// query. Returns `false` without output for a miss or no paired residues.
    /// The extended `cg` CIGAR includes charged gaps and `NM` counts edits.
    /// Query names are percent-escaped as in the CLI's PAF output.
    ///
    /// Returns an error for incompatible coordinates, edits, names or I/O.
    /// The first hit builds a reusable O(V) ID index for replay.
    #[inline]
    pub fn write_gaf(
        &self,
        out: impl Write,
        name: &str,
        query: &[u8],
        hit: Option<&Placement>,
    ) -> Result<bool, Error> {
        let Some(p) = hit else {
            return Ok(false);
        };
        let slice = query
            .get(p.alignment.query.clone())
            .ok_or(Error::Alignment("invalid query range"))?;
        let stats = self.replay::<false>(query.len(), slice, p)?;
        self.write_row(out, name, query.len(), Strand::Forward, p, stats)
    }

    /// Check the charged edits against the **original** query and this graph.
    /// Verifies both query ranges, the reverse alphabet, cuts, edges, walk,
    /// lengths and literal pair labels. No reverse query copy is needed.
    /// Returns statistics on the charged walk, even with no paired column.
    /// Optimum selection and scoring are outside this structural check.
    pub fn replay_stranded(
        &self,
        query: &[u8],
        hit: &StrandPlacement,
    ) -> Result<AlignmentStats, Error> {
        let slice = hit.checked_slice(query)?;
        match hit.strand {
            Strand::Forward => self.replay::<false>(query.len(), slice, &hit.oriented),
            Strand::Reverse => self.replay::<true>(query.len(), slice, &hit.oriented),
        }
    }

    /// As [`Self::write_gaf`], taking the **original** query and its winning
    /// strand. Field five is `+` or `-`. Query coordinates stay original,
    /// while the path and extended CIGAR stay in forward graph order.
    /// Checks the placement before emitting any bytes.
    pub fn write_stranded_gaf(
        &self,
        out: impl Write,
        name: &str,
        query: &[u8],
        hit: Option<&StrandPlacement>,
    ) -> Result<bool, Error> {
        let Some(hit) = hit else {
            return Ok(false);
        };
        let stats = self.replay_stranded(query, hit)?;
        self.write_row(out, name, query.len(), hit.strand, &hit.oriented, stats)
    }

    fn write_row(
        &self,
        mut out: impl Write,
        name: &str,
        query_len: usize,
        strand: Strand,
        p: &Placement,
        stats: AlignmentStats,
    ) -> Result<bool, Error> {
        if stats.matches + stats.mismatches == 0 {
            return Ok(false);
        }
        if name.is_empty() {
            return Err(Error::Unrepresentable("GAF requires a nonempty query name"));
        }
        let h = &p.alignment;
        let (mut start, mut end, mut length) = (0usize, h.walk.len(), h.walk.len());
        if let Some(m) = &self.mapping {
            start = self.coordinate(h.walk[0]).unwrap().1;
            length = 0;
            for (i, &id) in h.walk.iter().enumerate() {
                let s = m.at(id).unwrap();
                if i == 0 || id == s.ids.start {
                    if ambiguous(&s.name) {
                        return Err(Error::Unrepresentable(
                            "ambiguous GAF segment name, use TSV or JSON Lines",
                        ));
                    }
                    length = length.checked_add(s.ids.len()).ok_or(Error::TooLarge)?;
                }
                end = length - (s.ids.end - 1 - id);
            }
        }
        let range = strand.original(query_len, h.query.clone());
        query_id(&mut out, name)?;
        write!(out, "\t{query_len}\t{}\t{}", range.start, range.end)?;
        out.write_all(match strand {
            Strand::Forward => b"\t+\t",
            Strand::Reverse => b"\t-\t",
        })?;
        for (i, &id) in h.walk.iter().enumerate() {
            if let Some(m) = &self.mapping {
                let s = m.at(id).unwrap();
                if i == 0 || id == s.ids.start {
                    write!(out, ">{}", s.name)?;
                }
            } else {
                write!(out, ">v{id}")?;
            }
        }
        write!(
            out,
            "\t{length}\t{start}\t{end}\t{}\t{}\t255\tcg:Z:{}",
            stats.matches,
            stats.aligned_columns,
            p.cigar(CigarFormat::Extended)
        )?;
        if let Ok(edits) = u32::try_from(stats.edits) {
            write!(out, "\tNM:i:{edits}")?;
        }
        writeln!(out)?;
        Ok(true)
    }
}
