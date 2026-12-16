pub(super) const SCORES: &str =
    "pair_index\tquery_id\ttarget_id\tquery_length\ttarget_length\tstatus\tscore";
pub(super) const PATH: &str = "query_start\tquery_end\ttarget_start\ttarget_end\tcigar";
pub(super) const STATS: &str = "matches\tmismatches\tinsertions\tdeletions\tedits\taligned_columns\tgap_opens\tinsertion_runs\tdeletion_runs\tidentity\tquery_coverage\ttarget_coverage";

// Replay the wire CIGAR without using Bitfront's run/statistics implementation.
pub(super) fn replay(cigar: &str, q: &[u8], t: &[u8]) -> [usize; 9] {
    let (mut a, mut b) = (0, 0);
    let mut counts = [0; 9];
    let mut previous = 0;
    for run in cigar.split_inclusive(['=', 'X', 'I', 'D']) {
        let n: usize = run[..run.len() - 1].parse().unwrap();
        let op = run.as_bytes()[run.len() - 1];
        assert!(n > 0 && op != previous);
        previous = op;
        match op {
            b'=' | b'X' => {
                for i in 0..n {
                    assert_eq!(q[a + i] == t[b + i], op == b'=');
                }
                counts[usize::from(op == b'X')] += n;
            }
            b'I' => {
                counts[2] += n;
                counts[7] += 1;
            }
            b'D' => {
                counts[3] += n;
                counts[8] += 1;
            }
            _ => panic!("{run}"),
        }
        if op != b'D' {
            a += n;
        }
        if op != b'I' {
            b += n;
        }
    }
    assert_eq!((a, b), (q.len(), t.len()));
    counts[4] = counts[1] + counts[2] + counts[3];
    counts[5] = counts[0] + counts[4];
    counts[6] = counts[7] + counts[8];
    counts
}
