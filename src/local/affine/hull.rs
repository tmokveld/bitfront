//! Certify a local score from maximal exact runs. With free clipping, an
//! end run worth at most the cheapest edit can be dropped along with the
//! bridge to the next run, without lowering the score. Repeat at both ends.
//! Either one run remains, or all matches lie inside the bounding box of
//! runs worth strictly more than an edit, including any weaker interior runs.

use super::Scoring;

/// Exact normalized score, or `None` to restart the ordinary search.
/// As for SIMD, the normalized score ceiling must fit in i32.
pub(super) fn score(q: &[u8], t: &[u8], costs: Scoring) -> Option<usize> {
    let (rows, cols) = if q.len() >= t.len() { (q, t) } else { (t, q) };
    let (m, n) = (rows.len(), cols.len());
    if n < 256 || m > 1 << 20 { return None; }

    // The first piece wins or ties at length one. Avoid high rewards,
    // similar prefixes and small alphabets before scanning either input.
    let gap = costs.gaps[0];
    let edit = costs.mismatch.min(gap.open.saturating_add(gap.extend));
    if edit < 2 * costs.reward || rows[8..16] == cols[8..16] { return None; }
    let mask = cols[..8].iter().fold(0u64, |mask, &x| mask | (1 << (x & 63)));
    if mask.count_ones() <= 4 { return None; }

    // Bound the exact number of equal byte pairs before building the index.
    let mut counts = [0u32; 256];
    for &x in cols { counts[x as usize] += 1; }
    let mut budget = (m as u64 * n as u64 / 64).min(1 << 20) as u32;
    for &x in rows { budget = budget.checked_sub(counts[x as usize])?; }

    // One-based column links, with zero terminating each byte's list.
    let mut head = [0u32; 256];
    let mut prev = Vec::new();
    prev.try_reserve_exact(n).ok()?;
    for (j, &x) in cols.iter().enumerate() {
        prev.push(std::mem::replace(&mut head[x as usize], (j + 1) as u32));
    }

    let mut longest = 0;
    let (mut height, mut width) = (m..0, n..0);
    for (i, &x) in rows.iter().enumerate() {
        let mut link = head[x as usize];
        while link != 0 {
            let j = link as usize - 1;
            link = prev[j];
            // Extend only at the start of a diagonal run, so the total
            // extension work is also bounded by the equal-pair count.
            if i != 0 && j != 0 && rows[i - 1] == cols[j - 1] { continue; }
            let mut len = 1;
            while i + len < m && j + len < n && rows[i + len] == cols[j + len] { len += 1; }
            longest = longest.max(len);
            if len * costs.reward > edit {
                height.start = height.start.min(i);
                height.end = height.end.max(i + len);
                width.start = width.start.min(j);
                width.end = width.end.max(j + len);
            }
        }
    }
    // Every match consumes one byte on each axis. An empty box has length zero.
    (height.len().min(width.len()) <= longest).then_some(longest * costs.reward)
}
