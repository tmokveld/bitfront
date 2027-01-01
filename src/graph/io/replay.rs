//! Shared structural checks for GAF and fixed-graph support. A caller
//! must check the original and oriented query ranges before replay.
use super::Error;
use crate::{
    AlignmentStats, Op,
    graph::{Dag, Placement, SOURCE, strand::complement},
};

// Return the statistics only after checking the walk. A second large
// Result boundary here can increase register pressure in GAF writers.
#[inline(always)]
pub(in crate::graph) fn checked(
    query_len: usize,
    q: &[u8],
    p: &Placement,
    check_walk: impl FnOnce() -> Result<(), Error>,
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
    check_walk()?;
    Ok(stats)
}

// Static ID lookup lets a support table supply its own index. Keep the
// writer's non-inlined boundary around both specializations of this loop.
#[inline(always)]
pub(in crate::graph) fn walk<const REVERSE: bool>(
    dag: &Dag,
    q: &[u8],
    p: &Placement,
    rank_after: impl Fn(usize, usize) -> Result<usize, Error>,
) -> Result<(), Error> {
    let h = &p.alignment;
    let mut prev = if p.start == SOURCE {
        0
    } else {
        rank_after(0, p.start)?
    };
    let mut pos = 0;
    let mut walk = h.walk.iter();
    for run in &h.runs {
        if run.op == Op::Insert {
            pos += run.len;
            continue;
        }
        for &id in walk.by_ref().take(run.len) {
            let v = rank_after(prev, id)?;
            if !dag.incoming(v).contains(&prev) {
                return Err(Error::Alignment("walk or start cut crosses a missing edge"));
            }
            if run.op != Op::Delete {
                let byte = if REVERSE {
                    complement(q[q.len() - 1 - pos])
                } else {
                    q[pos]
                };
                if (byte == dag.byte(v)) != (run.op == Op::Match) {
                    return Err(Error::Alignment("edit disagrees with query or graph label"));
                }
                pos += 1;
            }
            prev = v;
        }
    }
    Ok(())
}
