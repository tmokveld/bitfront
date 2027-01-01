//! GAF uses the length of every full segment on the charged path. The
//! stable cut before the walk can be outside that path.

use super::{Error, Mapping, SOURCE, Segment, Target, space};
use crate::{
    AlignmentStats, CigarFormat, Op,
    graph::{Placement, Strand, StrandPlacement, strand::complement},
};
use std::io::{self, Write};

pub(super) fn ambiguous(name: &str) -> bool {
    // An rGFA stable interval has a different meaning from a segment.
    let decimal = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    memchr::memchr2(b'<', b'>', name.as_bytes()).is_some()
        || name
            .rsplit_once(':')
            .and_then(|(_, rest)| rest.split_once('-'))
            .is_some_and(|(a, b)| decimal(a) && decimal(b))
}

fn query_id(out: &mut impl Write, name: &str) -> io::Result<()> {
    const HEX: &[u8; 16] = b"0123456789ABCDEF";
    let bytes = name.as_bytes();
    let mut from = 0;
    for (i, &b) in bytes.iter().enumerate() {
        if !b.is_ascii_graphic() || matches!(b, b'%' | b'*') {
            out.write_all(&bytes[from..i])?;
            out.write_all(&[b'%', HEX[usize::from(b >> 4)], HEX[usize::from(b & 15)]])?;
            from = i + 1;
        }
    }
    out.write_all(&bytes[from..])
}

// GFA construction and snapshot validation rule out branches within
// a segment. After replay has checked *every* edge, consume the rest
// of each segment in one step. Either boundary can cut a segment.
fn segments<'a>(
    map: &'a Mapping,
    mut walk: &'a [usize],
    vertices: usize,
) -> impl Iterator<Item = &'a Segment> {
    // A partition into V nonempty ranges has one ID per segment.
    // If the last ID is also V, the ID order covers exactly 1..=V.
    let singles = map.segments.len() == vertices;
    let dense = singles
        && map
            .by_id
            .last()
            .is_some_and(|&i| map.segments[i].ids.end == vertices + 1);
    let mut next = 0;
    std::iter::from_fn(move || {
        let (&id, rest) = walk.split_first()?;
        // Consecutive segments in ID order are common but not required.
        let i = if dense {
            id - 1
        } else if map
            .by_id
            .get(next)
            .is_some_and(|&i| map.segments[i].ids.contains(&id))
        {
            next
        } else {
            map.position(id).expect("mapped walk")
        };
        next = i + 1;
        let s = &map.segments[map.by_id[i]];
        walk = if singles {
            rest
        } else {
            &walk[(s.ids.end - id).min(walk.len())..]
        };
        Some(s)
    })
}

// One write per native byte, including its orientation and name prefix.
fn native_path(out: &mut impl Write, walk: &[usize]) -> io::Result<()> {
    let mut buf = [0; 2 + usize::MAX.ilog10() as usize + 1];
    for &id in walk {
        let mut i = buf.len();
        let mut n = id;
        loop {
            i -= 1;
            buf[i] = b'0' + (n % 10) as u8;
            n /= 10;
            if n == 0 {
                break;
            }
        }
        buf[i - 2..i].copy_from_slice(b">v");
        out.write_all(&buf[i - 2..])?;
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

    // Topological neighbors are common even with sparse IDs. Accept
    // a rank only after checking the stable ID stored in the DAG. A
    // dense ID can also be its own rank after a branch or a free cut.
    fn rank_after(&self, prev: usize, id: usize) -> Result<usize, Error> {
        let next = prev + 1;
        if next < self.dag.width() && self.dag.id(next) == id {
            return Ok(next);
        }
        if id != SOURCE && id < self.dag.width() && self.dag.id(id) == id {
            return Ok(id);
        }
        let ranks = self.index()?;
        ranks
            .binary_search_by_key(&id, |r| r.0)
            .map(|i| ranks[i].1)
            .map_err(|_| Error::Alignment("unknown byte ID"))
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
        let mut prev = if p.start == SOURCE {
            0
        } else {
            self.rank_after(0, p.start)?
        };
        let mut pos = 0;
        let mut walk = h.walk.iter();
        for run in &h.runs {
            if run.op == Op::Insert {
                pos += run.len;
                continue;
            }
            for &id in walk.by_ref().take(run.len) {
                let v = self.rank_after(prev, id)?;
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
    /// A reusable O(V) ID index is built only when replay needs a lookup
    /// beyond the next topological rank or an ID equal to its rank.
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
        let (start, end, length) = if let Some(m) = &self.mapping {
            if m.has_ambiguous_names
                && segments(m, &h.walk, self.dag.nodes().len()).any(|s| ambiguous(&s.name))
            {
                return Err(Error::Unrepresentable(
                    "ambiguous GAF segment name, use TSV or JSON Lines",
                ));
            }
            // Only the first and last segments can have uncharged bytes.
            let first = m.at(h.walk[0]).expect("mapped walk");
            let last = m.at(p.end).expect("mapped walk");
            let start = h.walk[0] - first.ids.start;
            let end = start + h.walk.len();
            let length = end + (last.ids.end - 1 - p.end);
            (start, end, length)
        } else {
            (0, h.walk.len(), h.walk.len())
        };
        let range = strand.original(query_len, h.query.clone());
        query_id(&mut out, name)?;
        write!(out, "\t{query_len}\t{}\t{}", range.start, range.end)?;
        out.write_all(match strand {
            Strand::Forward => b"\t+\t",
            Strand::Reverse => b"\t-\t",
        })?;
        if let Some(m) = &self.mapping {
            for s in segments(m, &h.walk, self.dag.nodes().len()) {
                out.write_all(b">")?;
                out.write_all(s.name.as_bytes())?;
            }
        } else {
            native_path(&mut out, &h.walk)?;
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Aligner;

    #[test]
    fn a_sequential_walk_does_not_build_the_general_index() {
        let t = Target::read_gfa(&b"S\ts\tACGT\tbi:Z:900\n"[..]).unwrap();
        let mut a = Aligner::new(2, 5, 1).unwrap();
        let full = a.align_infix(b"ACGT", t.dag()).unwrap();
        assert!(t.write_gaf(io::sink(), "q", b"ACGT", Some(&full)).unwrap());
        assert!(t.ranks.get().is_none());

        // The preceding cut is a sparse ID away from the first rank.
        let part = a.align_infix(b"GT", t.dag()).unwrap();
        assert_eq!(part.start, 901);
        assert!(t.write_gaf(io::sink(), "q", b"GT", Some(&part)).unwrap());
        let ranks = t.ranks.get().unwrap();
        assert_eq!(ranks.len(), 4);
        assert!(t.write_gaf(io::sink(), "q", b"GT", Some(&part)).unwrap());
        assert!(std::ptr::eq(ranks, t.ranks.get().unwrap()));
    }
}
