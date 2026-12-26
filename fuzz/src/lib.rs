// Mirror the library root for the test oracles without shipping them in Bitfront.
use bitfront::*;

#[path = "../../src/affine/tests/oracle.rs"]
pub mod affine_oracle;
#[path = "../../src/tests/batch/oracle.rs"]
pub mod batch_oracle;
#[path = "../../src/graph/tests/oracle.rs"]
pub mod graph_oracle;
#[path = "../../src/tests/local/oracle.rs"]
pub mod local_oracle;
#[path = "../../src/tests/oracle.rs"]
pub mod unit;

// Keep the query length independent of edits to the target. Zero-length inputs
// are useful, and limits bound the scalar reference work even on artifact replay.
pub fn pair(bytes: &[u8], split: u8, max_query: usize, max_target: usize) -> (&[u8], &[u8]) {
    let n = usize::from(split) % (bytes.len().min(max_query) + 1);
    let (query, target) = bytes.split_at(n);
    (query, &target[..target.len().min(max_target)])
}

// Keep the extra work small: one in eight flag patterns, short inputs only.
// Put the fuzzed pair between other shapes. Transposition and empty queries
// can turn valid free ends into per-slot errors, not failures of the batch.
pub fn check_batch(q: &[u8], t: &[u8], flags: u8, scoring: batch::Scoring) {
    if flags & 0x1c != 0x18 || q.len().max(t.len()) > 24 { return; }
    let mut a = batch::Aligner::new(scoring).unwrap();
    let shared = flags & 0x20 != 0;
    let pairs = if shared {
        [(t, t), (q, t), (&[][..], t), (&q[..q.len() / 2], t)]
    } else {
        [(t, q), (q, t), (q, &[][..]), (q, q)]
    };
    let expected = pairs.map(|(x, y)| batch_oracle::score(scoring, x, y));
    batch_oracle::location(scoring, q, t, expected[1], a.locate(q, t));
    assert_eq!(a.score_batch(&pairs), expected);
    batch_oracle::paths(scoring, &pairs, &expected, a.align_batch(&pairs).into_iter());

    // Partition the same work by both count and bytes. A different winning
    // path is fine, but every slot must still replay to its own optimum.
    use std::num::NonZeroUsize;
    a.set_batch_limits(
        NonZeroUsize::new(1 + usize::from(flags >> 6)).unwrap(),
        NonZeroUsize::new(1 + q.len() + t.len()).unwrap(),
    );
    if shared {
        let queries = pairs.map(|(x, _)| x);
        assert!(a.scores_against(queries, t).eq(expected));
        batch_oracle::paths(scoring, &pairs, &expected, a.alignments_against(queries, t));
    } else {
        assert!(a.scores(pairs).eq(expected));
        batch_oracle::paths(scoring, &pairs, &expected, a.alignments(pairs));
    }
}
