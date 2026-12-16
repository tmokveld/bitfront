use crate::{Op, Run};

/// Counts and fractions for a particular alignment path, not all optimal paths.
///
/// Gaps consume one input only. Free ends and local clipping are not part of
/// the path. Use [`crate::AlignmentSteps::stats`] on a returned alignment or
/// [`Self::from_runs`] with a run slice. Undefined fractions are `None`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AlignmentStats {
    /// Columns with two matching bytes.
    pub matches: usize,
    /// Columns with two differing bytes.
    pub mismatches: usize,
    /// Query-only bytes (`I`).
    pub insertions: usize,
    /// Target-only bytes (`D`).
    pub deletions: usize,
    /// Mismatches plus inserted and deleted bytes. Not a weighted score.
    pub edits: usize,
    /// Matches plus edits, including every byte in a gap.
    pub aligned_columns: usize,
    /// Insertion runs plus deletion runs. Opposing gaps count separately.
    pub gap_opens: usize,
    /// Number of contiguous groups of query-only bytes.
    pub insertion_runs: usize,
    /// Number of contiguous groups of target-only bytes.
    pub deletion_runs: usize,
    /// Matches divided by aligned columns, or `None` for an empty path.
    pub identity: Option<f64>,
    /// Query bytes consumed divided by original query length, if nonzero.
    pub query_coverage: Option<f64>,
    /// Target bytes consumed divided by original target length, if nonzero.
    pub target_coverage: Option<f64>,
}

impl AlignmentStats {
    /// Scan the path once, without constructing columns or a CIGAR string.
    /// Supply positive-length runs whose total length fits `usize`, and the
    /// original lengths before clipping. Adjacent runs of the same kind are
    /// treated as a single run even if the caller split them.
    pub fn from_runs(runs: &[Run], query_len: usize, target_len: usize) -> Self {
        let mut stats = Self::default();
        let mut previous = None;
        for &Run { op, len } in runs {
            match op {
                Op::Match => stats.matches += len,
                Op::Mismatch => stats.mismatches += len,
                Op::Insert => {
                    stats.insertions += len;
                    stats.insertion_runs += usize::from(previous != Some(op));
                }
                Op::Delete => {
                    stats.deletions += len;
                    stats.deletion_runs += usize::from(previous != Some(op));
                }
            }
            previous = Some(op);
        }
        stats.gap_opens = stats.insertion_runs + stats.deletion_runs;
        stats.edits = stats.mismatches + stats.insertions + stats.deletions;
        let columns = stats.matches + stats.edits;
        stats.aligned_columns = columns;
        let ratio = |n: usize, d: usize| (d != 0).then(|| n as f64 / d as f64);
        stats.identity = ratio(stats.matches, columns);
        stats.query_coverage = ratio(columns - stats.deletions, query_len);
        stats.target_coverage = ratio(columns - stats.insertions, target_len);
        stats
    }
}
