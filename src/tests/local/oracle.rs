//! Scalar similarity reference shared by the tests and the local benchmark.
//! No transformed penalties, diagonal pruning or Levenshtein calls.

pub fn smith_waterman(a: &[u8], b: &[u8]) -> usize {
    let (rows, cols) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let mut row = vec![0i32; cols.len()];
    let mut best = 0;
    for &x in rows {
        let (mut diagonal, mut left) = (0, 0);
        for (&y, above) in cols.iter().zip(&mut row) {
            let paired = diagonal + if x == y { 2 } else { -1 };
            left = 0.max(paired).max(left.max(*above) - 2);
            diagonal = std::mem::replace(above, left);
            best = best.max(left);
        }
    }
    best as usize
}

// Direct Gotoh recurrence in the original similarity units, independent of
// the wavefront transformation, strip layout, and endpoint recovery.
pub fn affine_score<const GLOBAL: bool>(
    a: &[u8], b: &[u8], [reward, mismatch, open, extend]: [usize; 4],
) -> i128 {
    let (rows, cols) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let floor = if GLOBAL { i128::MIN / 2 } else { 0 };
    let start = |i: usize| if GLOBAL && i > 0 { -(open as i128) - i as i128 * extend as i128 } else { 0 };
    let mut row: Vec<_> = (0..=cols.len()).map(|j| (start(j), floor)).collect();
    let mut best = 0;
    for (i, &x) in rows.iter().enumerate() {
        let mut diagonal = row[0].0;
        row[0].0 = start(i + 1);
        let mut left = row[0].0;
        let mut horizontal = floor;
        for (&y, (above, vertical)) in cols.iter().zip(&mut row[1..]) {
            *vertical = (*vertical - extend as i128).max(*above - open as i128 - extend as i128);
            horizontal = (horizontal - extend as i128).max(left - open as i128 - extend as i128);
            let paired = diagonal + if x == y { reward as i128 } else { -(mismatch as i128) };
            left = floor.max(paired).max(*vertical).max(horizontal);
            diagonal = std::mem::replace(above, left);
            best = best.max(left);
        }
    }
    if GLOBAL { row[cols.len()].0 } else { best }
}

pub fn replay_affine(
    q: &[u8], t: &[u8], [reward, mismatch, open, extend]: [usize; 4], score: usize,
    runs: impl Iterator<Item = (super::Op, usize)>,
) {
    use super::Op;
    let (mut i, mut j, mut total) = (0, 0, 0i128);
    let mut last = None;
    for (op, len) in runs {
        assert!(len > 0 && last != Some(op), "empty or unmerged local run");
        last = Some(op);
        match op {
            Op::Match | Op::Mismatch => {
                let cols = q[i..i + len].iter().zip(&t[j..j + len]);
                for (x, y) in cols { assert_eq!(x == y, op == Op::Match); }
                total += len as i128 * if op == Op::Match { reward as i128 } else { -(mismatch as i128) };
            }
            Op::Insert | Op::Delete => total -= open as i128 + len as i128 * extend as i128,
        }
        if op != Op::Delete { i += len; }
        if op != Op::Insert { j += len; }
    }
    assert_eq!((i, j, total), (q.len(), t.len(), score as i128));
}
