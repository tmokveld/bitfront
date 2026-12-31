//! Shared by the explicit DAG and progressive graph drivers.
use super::scripts;
use bitfront::{affine::Gap, graph::{Aligner, Dag, FreeEnds, LocalAligner, Placement, TwoPieceAligner}};
use bitfront_fuzz::{affine_oracle::{self, Costs}, graph_oracle::{self as oracle, Model, Path}};

#[path = "../../../src/graph/tests/intervals.rs"]
mod intervals;
use intervals::Objective::{self, *};

fn choose([op, x, y, z]: [u8; 4], m: usize) -> Objective {
    let clip = |n: u8| usize::from(n) % (m + 1);
    match op & 3 {
        0 => Prefix,
        1 => Infix,
        2 => Local(1 + usize::from(y % 8)),
        _ => Overlap([clip(x), clip(y), usize::from(z & 15), usize::from(z >> 4)]),
    }
}

// Start from a valid objective. Score on one view and recover on
// another, including a progressive graph and its saved snapshot.
fn bounded(
    views: [&Dag; 2], q: &[u8], costs: Costs<'_>, mode: Objective, limit: usize,
) -> Option<Placement> {
    let [g, d] = views;
    let x = costs.mismatch;
    let (o, e) = costs.gaps[0];
    let first = Gap { open: o, extend: e };
    let second = costs.gaps.get(1).map(|&(open, extend)| Gap { open, extend });
    let (score, hit) = match mode {
        Local(reward) => {
            let mut a = match second {
                None => LocalAligner::new(reward, x, o, e),
                Some(b) => LocalAligner::two_piece(reward, x, b, first),
            }.unwrap();
            (a.score_at_least(q, g, limit).unwrap(), a.align_at_least(q, d, limit).unwrap())
        }
        Overlap([query_prefix, query_suffix, graph_prefix, graph_suffix]) => {
            let free = FreeEnds { query_prefix, query_suffix, graph_prefix, graph_suffix };
            if let Some(b) = second {
                let mut a = TwoPieceAligner::new(x, b, first).unwrap();
                (a.score_overlap_at_most(q, g, free, limit).unwrap(), a.align_overlap_at_most(q, d, free, limit).unwrap())
            } else {
                let mut a = Aligner::new(x, o, e).unwrap();
                (a.score_overlap_at_most(q, g, free, limit).unwrap(), a.align_overlap_at_most(q, d, free, limit).unwrap())
            }
        }
        Prefix | Infix => {
            let mut a = TwoPieceAligner::new(x, second.unwrap_or(first), first).unwrap();
            if matches!(mode, Prefix) {
                (a.score_prefix_at_most(q, g, limit).unwrap(), a.align_prefix_at_most(q, d, limit).unwrap())
            } else {
                (a.score_infix_at_most(q, g, limit).unwrap(), a.align_infix_at_most(q, d, limit).unwrap())
            }
        }
    };
    assert_eq!(score, hit.as_ref().map(|p| p.alignment.score));
    hit
}

pub fn tiny(views: [&Dag; 2], paths: &[Path], q: &[u8], (mismatch, o, e): Model, bytes: [u8; 4]) {
    let mode = choose(bytes, q.len());
    let lines = [(o, e), (usize::from(bytes[1] % 7), 1 + usize::from(bytes[2] % 4))];
    let n = if matches!(mode, Local(_) | Overlap(_)) && bytes[0] & 4 == 0 { 1 } else { 2 };
    let costs = Costs { mismatch, gaps: &lines[..n] };
    let want = intervals::tiny(q, paths, costs, mode);
    let high = matches!(mode, Local(_));
    let k = want.as_ref().map_or(usize::MAX, |p| p.alignment.score);
    let got = bounded(views, q, costs, mode, k);
    assert_eq!(got, want);
    if let Some(hit) = got {
        intervals::replay(q, paths, costs, mode, &hit);
        if high || k != 0 {
            let miss = if high { k + 1 } else { k - 1 };
            assert!(bounded(views, q, costs, mode, miss).is_none());
        }
    }
}

// Compare with wide rows at a larger price unit. Clipped workers can
// divide out a common factor, so add one to a strictly losing price.
// Either the second line loses at every positive length, or a mismatch
// costs more than an insertion and a deletion (merging runs only helps).
// Thus every optimal script and tie survives, and the large trial has
// coprime fees above the lane limit.
pub fn scaled(views: [&Dag; 2], q: &[u8], bytes: [u8; 4]) {
    let mode = choose(bytes, q.len());
    let unbounded = if matches!(mode, Local(_)) { 0 } else { usize::MAX };
    let solve = |scale, limit| {
        let mode = if let Local(r) = mode { Local(r * scale) } else { mode };
        let (mismatch, second) = match mode {
            Local(_) | Overlap(_) if bytes[1] & 1 == 0 => (2 * scale, (0, 3 * scale + 1)),
            Local(_) | Overlap(_) => (6 * scale + 1, (4 * scale, scale)),
            Prefix | Infix => (6 * scale, (4 * scale, scale)),
        };
        let lines = [(0, 3 * scale), second];
        let costs = Costs { mismatch, gaps: &lines };
        bounded(views, q, costs, mode, limit)
    };
    let mut want = solve(65_536, unbounded).unwrap();
    assert_eq!(want.alignment.score % 65_536, 0);
    want.alignment.score /= 65_536;
    let k = want.alignment.score;
    assert_eq!(solve(1, k).as_ref(), Some(&want));
    if matches!(mode, Local(_)) {
        assert_eq!(solve(1, k + 1), None);
    } else if k != 0 {
        assert_eq!(solve(1, k - 1), None);
    }
}
