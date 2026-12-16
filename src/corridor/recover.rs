//! Recover backwards from the certified sink. A narrow refill is acceptable
//! only at the required cost; otherwise grow it or decline the whole attempt.

use super::{STEP, alloc, grid::*};
use crate::{Alignment, Op, alignment::push_run, wavefront::matching_words};

const MAX_LANES: usize = 1024;

pub(super) fn recover(
    q: &[u8], t: &[u8], profile: &Profile, sites: &[Edge], d: usize, mut remaining: usize,
) -> Option<Alignment> {
    let mut runs = alloc(2 * d + 3)?;
    let mut tile = Vec::new();
    let mut storage = [DOWN; MAX_LANES];
    let (mut j, mut g) = (t.len(), d as i32);
    for (k, left) in sites.iter().enumerate().rev() {
        let a = &q[k * STEP..q.len().min((k + 1) * STEP)];
        let bottom = j.div_ceil(W);
        let mut count = a.len().div_ceil(W) + 2;
        let top = loop {
            let top = bottom.saturating_sub(count).max(left.first);
            if j < top * W { return None; }
            let width = bottom - top;
            remaining = remaining.checked_sub(width * a.len() * 2)?;
            tile.clear();
            tile.try_reserve_exact((a.len() + 1) * width).ok()?;
            let active = &mut storage[..width];
            let n = width.min(left.last().saturating_sub(top));
            if n > 0 {
                let offset = top - left.first;
                active[..n].copy_from_slice(&left.v[offset..offset + n]);
            }
            active[n..].fill(DOWN);
            tile.extend_from_slice(active);
            for &byte in a {
                profile.column(byte, top, active, RIGHT);
                tile.extend_from_slice(active);
            }
            let mut got = left.extended(top * W) + a.len() as i32;
            if let Some((tail, rest)) = active.split_last() {
                got += rest.iter().map(|v| v.sum()).sum::<i32>() + tail.part(j - (bottom - 1) * W);
            }
            if got == g { break top; }
            if top == left.first || count == MAX_LANES { return None; }
            count = (count * 2).min(MAX_LANES);
        };

        // Within this exact rectangle unit neighbor differences suffice for
        // traceback. Only the two checkpoint joins need absolute scores.
        let mut x = a.len();
        let width = bottom - top;
        while x != 0 && j > top * W {
            // A literal match always admits a diagonal predecessor. Don't
            // extend past the paid top edge or the incoming checkpoint.
            let same = matching_words::<true>(&a[..x], &t[top * W..j]);
            if same != 0 {
                push_run(&mut runs, Op::Match, same).ok()?;
                x -= same;
                j -= same;
                if x == 0 || j == top * W { break; }
            }
            // A positive vertical difference certifies a target-only step.
            // Otherwise query-only beats substitution iff the previous
            // column's vertical difference is negative. Ties are legal.
            let at = x * width + (j - 1) / W - top;
            let mask = 1u128 << ((j - 1) % W);
            let op = if tile[at].p & mask != 0 {
                j -= 1;
                Op::Delete
            } else if tile[at - width].m & mask != 0 {
                x -= 1;
                Op::Insert
            } else {
                x -= 1;
                j -= 1;
                Op::Mismatch
            };
            push_run(&mut runs, op, 1).ok()?;
            g -= 1;
        }
        push_run(&mut runs, Op::Insert, x).ok()?;
        g -= x as i32;
        // Anything beyond the retained edge used a paid vertical extension.
        let stop = j.min(left.last() * W);
        push_run(&mut runs, Op::Delete, j - stop).ok()?;
        g -= (j - stop) as i32;
        j = stop;
        if left.value(stop) != g { return None; }
    }
    if g != 0 || j != 0 { return None; }
    runs.reverse();
    Some(Alignment { score: d, target: 0..t.len(), runs })
}
