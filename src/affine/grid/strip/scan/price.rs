//! Inside a long untraced interval many events belong to the same
//! diagonal as the missing contact. Propose more contacts by looking
//! up shorter words locally. Price only the holes left between them.
//! Even a poor subdivision is a feasible replacement.

use super::{Decline, Guide, Model, Workspace, diagonal, grow, matching_ends};
use super::super::letter;

const K: usize = 7;
const SLOTS: usize = 1 << 12;

#[derive(Default)]
pub(super) struct Words(Vec<u16>);

impl Words {
    pub(super) fn price(
        &mut self, g: &mut Guide, pilot: &mut Workspace, model: Model, q: &[u8], t: &[u8],
    ) -> Result<(), Decline> {
        // Look up by the last six letters. Check all seven against
        // the actual bytes. The table is shared across intervals.
        // A stale position or a wrapped offset can suggest a match
        // but cannot make a false one pass the range and byte tests.
        if q.len().min(t.len()) >= K + 3 && t.len() <= u16::MAX as usize {
            grow(&mut self.0, SLOTS)?;
            let key = |word: usize, c| (word << 2 | letter(c) as usize) & (SLOTS - 1);
            let base = g.j as u16;
            let mut word = 0;
            for (j, &c) in t.iter().enumerate() {
                word = key(word, c);
                if j + 1 >= K { self.0[word] = base.wrapping_add((j + 1) as u16); }
            }
            let (mut i, mut j) = (0, 0);
            word = 0;
            for (at, &c) in q.iter().enumerate() {
                word = key(word, c);
                if at + 1 < i + K { continue; }
                let end = self.0[word].wrapping_sub(base) as usize;
                if end < j + K || end > t.len() { continue; }
                let (x, y) = (at + 1 - K, end - K);
                // Discourage a large change of diagonal at either end.
                let close = |a: usize, b: usize| a.abs_diff(b) <= 4 + a.max(b) / 6;
                if !close(x - i, y - j) || !close(q.len() - x, t.len() - y)
                    || q[x..x + K] != t[y..y + K] { continue; }
                part(g, pilot, model, &q[i..x], &t[j..y], K)?;
                (i, j) = (at + 1, end);
            }
            if i != 0 { return part(g, pilot, model, &q[i..], &t[j..], 0); }
        }
        let cost = pilot.compute::<false>(model, q, t, usize::MAX, usize::MAX)?.unwrap();
        g.pay(q.len(), t.len(), cost);
        Ok(())
    }
}

fn part(
    g: &mut Guide, pilot: &mut Workspace, model: Model, q: &[u8], t: &[u8], word: usize,
) -> Result<(), Decline> {
    let (a, b) = matching_ends(q, t);
    let (q, t) = (&q[a..q.len() - b], &t[a..t.len() - b]);
    let cost = if q.is_empty() || t.is_empty() {
        model.gap(q.len() + t.len()) as usize
    } else if q.len() == t.len() && diagonal(model, q, t) {
        q.iter().zip(t).filter(|(x, y)| x != y).count() * model.mismatch()
    } else {
        pilot.compute::<false>(model, q, t, usize::MAX, usize::MAX)?.unwrap()
    };
    g.flank::<false>(model, a)?;
    g.pay(q.len(), t.len(), cost);
    g.flank::<false>(model, b + word)
}
