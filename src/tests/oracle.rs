//! Scalar scores and script validation shared by unit tests and fuzzing.

use crate::{
    Alignment, AlignmentSteps, Error, Op, Step, align, align_at_most, infix_align, infix_align_at_most,
    prefix_align, prefix_align_at_most, suffix_align, suffix_align_at_most,
};

pub fn scalar_row(a: &[u8], b: &[u8]) -> Vec<usize> {
    scalar_from(a, b, (0..=b.len()).collect())
}

pub fn scalar_infix(query: &[u8], target: &[u8]) -> usize {
    // Every start is free in the first row; every end is eligible in the last.
    scalar_from(query, target, vec![0; target.len() + 1]).into_iter().min().unwrap()
}

pub fn scalar_from(a: &[u8], b: &[u8], row: Vec<usize>) -> Vec<usize> {
    scalar_by(a, b, row, |x, y| x == y)
}

// Wagner–Fischer DP, independent of both the diagonal frontier and Myers.
pub fn scalar_by(a: &[u8], b: &[u8], mut row: Vec<usize>, equal: impl Fn(u8, u8) -> bool) -> Vec<usize> {
    for (i, &x) in a.iter().enumerate() {
        let mut diagonal = row[0];
        row[0] = i + 1;
        for (j, &y) in b.iter().enumerate() {
            let above = row[j + 1];
            row[j + 1] = (diagonal + usize::from(!equal(x, y))).min(above.min(row[j]) + 1);
            diagonal = above;
        }
    }
    row
}

pub fn scalar(a: &[u8], b: &[u8]) -> usize {
    scalar_row(a, b)[b.len()]
}

#[derive(Clone, Copy, Debug)]
pub enum Anchor {
    Global,
    Prefix,
    Suffix,
    Infix,
}

type Unbounded = fn(&[u8], &[u8]) -> Result<Alignment, Error>;
type Bounded = fn(&[u8], &[u8], usize) -> Result<Option<Alignment>, Error>;

fn take<'a>(rest: &mut &'a [u8], len: usize) -> &'a [u8] {
    let (head, tail) = rest.split_at_checked(len).expect("run overruns its input");
    *rest = tail;
    head
}

pub fn replay(anchor: Anchor, query: &[u8], target: &[u8], path: &Alignment, optimum: usize) {
    replay_by(anchor, query, target, path, optimum, |x, y| x == y);
}

pub fn replay_by(
    anchor: Anchor, mut query: &[u8], target: &[u8], path: &Alignment, optimum: usize,
    equal: impl Fn(u8, u8) -> bool,
) {
    let mut span = target.get(path.target.clone()).expect("invalid target range");
    match anchor {
        Anchor::Global => assert_eq!(path.target, 0..target.len()),
        Anchor::Prefix => assert_eq!(path.target.start, 0),
        Anchor::Suffix => assert_eq!(path.target.end, target.len()),
        Anchor::Infix => {} // Neither endpoint is pinned.
    }

    let mut cost = 0;
    let mut previous = None;
    let query_len = query.len();
    let mut steps = path.steps();
    for run in &path.runs {
        let q = query_len - query.len();
        let t = path.target.end - span.len();
        let (op, len) = (run.op, run.len);
        assert!(len > 0, "empty {op:?} run");
        assert_ne!(previous, Some(op), "adjacent {op:?} runs are not coalesced");
        previous = Some(op);
        match op {
            Op::Match | Op::Mismatch => {
                for (&x, &y) in take(&mut query, len).iter().zip(take(&mut span, len)) {
                    assert_eq!(equal(x, y), op == Op::Match, "{op:?} disagrees with {x} vs {y}");
                }
            }
            Op::Insert => { take(&mut query, len); }
            Op::Delete => { take(&mut span, len); }
        }
        assert_eq!(steps.next(), Some(Step {
            op, query: q..query_len - query.len(), target: t..path.target.end - span.len(),
        }));
        if op != Op::Match {
            cost += len;
        }
    }
    assert_eq!(steps.next(), None);
    assert!(query.is_empty(), "unconsumed query bytes");
    assert!(span.is_empty(), "unconsumed bytes in the aligned target range");
    assert_eq!(cost, path.score, "script disagrees with the reported score");
    assert_eq!(cost, optimum, "{anchor:?} script is not optimal");
}

pub fn check_paths(anchor: Anchor, query: &[u8], target: &[u8], score: usize, cutoffs: &[usize]) {
    let (unbounded, bounded): (Unbounded, Bounded) = match anchor {
        Anchor::Global => (align, align_at_most),
        Anchor::Prefix => (prefix_align, prefix_align_at_most),
        Anchor::Suffix => (suffix_align, suffix_align_at_most),
        Anchor::Infix => (infix_align, infix_align_at_most),
    };
    replay(anchor, query, target, &unbounded(query, target).unwrap(), score);
    for &k in cutoffs {
        let path = bounded(query, target, k).unwrap();
        assert_eq!(path.is_some(), score <= k, "{anchor:?}, optimum={score}, k={k}");
        if let Some(path) = path {
            replay(anchor, query, target, &path, score);
        }
    }
}
