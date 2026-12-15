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

pub fn affine_score<const GLOBAL: bool>(
    a: &[u8], b: &[u8], [reward, mismatch, open, extend]: [usize; 4],
) -> i128 {
    gotoh::<GLOBAL, 1>(a, b, reward, mismatch, [(open, extend)])
}

pub fn two_piece_score<const GLOBAL: bool>(
    a: &[u8], b: &[u8], [reward, mismatch, o1, e1, o2, e2]: [usize; 6],
) -> i128 {
    gotoh::<GLOBAL, 2>(a, b, reward, mismatch, [(o1, e1), (o2, e2)])
}

// Original similarity units. A gap can open after a pair or an opposing
// gap, but never after another piece in the same direction.
fn gotoh<const GLOBAL: bool, const N: usize>(
    a: &[u8], b: &[u8], reward: usize, mismatch: usize, gaps: [(usize, usize); N],
) -> i128 {
    const NEG: i128 = i128::MIN / 2;
    let (rows, cols) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let gaps = gaps.map(|(o, e)| (o as i128, e as i128));
    let floor = if GLOBAL { NEG } else { 0 };
    let start = |i: usize| if GLOBAL && i > 0 {
        gaps.iter().map(|&(o, e)| -o - i as i128 * e).max().unwrap()
    } else { 0 };
    // Best overall, best not ending vertically, and each vertical piece.
    let mut row: Vec<_> = (0..=cols.len()).map(|j| {
        let h = start(j);
        (h, h, [NEG; N])
    }).collect();
    let mut best = 0;
    for (i, &x) in rows.iter().enumerate() {
        let mut diagonal = row[0].0;
        row[0].0 = start(i + 1);
        let mut left = row[0].0;
        let mut horizontal = [NEG; N];
        for (&y, (above, non_vertical, vertical)) in cols.iter().zip(&mut row[1..]) {
            let paired = diagonal + if x == y { reward as i128 } else { -(mismatch as i128) };
            let mut v = floor.max(paired);
            let mut h = v;
            for (p, &(open, extend)) in gaps.iter().enumerate() {
                vertical[p] = vertical[p].max(*non_vertical - open) - extend;
                horizontal[p] = horizontal[p].max(left - open) - extend;
                v = v.max(vertical[p]);
                h = h.max(horizontal[p]);
            }
            *non_vertical = h;
            left = v;
            diagonal = std::mem::replace(above, h.max(v));
            best = best.max(*above);
        }
    }
    if GLOBAL { row[cols.len()].0 } else { best }
}

pub fn single_piece([reward, mismatch, open, extend]: [usize; 4]) -> [usize; 6] {
    [reward, mismatch, open, extend, open, extend]
}

pub fn replay_affine(
    q: &[u8], t: &[u8], costs: [usize; 4], score: usize,
    runs: impl Iterator<Item = (super::Op, usize)>,
) {
    replay_two_piece(q, t, single_piece(costs), score, runs)
}

pub fn replay_two_piece(
    q: &[u8], t: &[u8], [reward, mismatch, o1, e1, o2, e2]: [usize; 6], score: usize,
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
            Op::Insert | Op::Delete => {
                let k = len as i128;
                total -= (o1 as i128 + k * e1 as i128).min(o2 as i128 + k * e2 as i128);
            }
        }
        if op != Op::Delete { i += len; }
        if op != Op::Insert { j += len; }
    }
    assert_eq!((i, j, total), (q.len(), t.len(), score as i128));
}
