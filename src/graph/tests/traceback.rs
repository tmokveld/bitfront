use super::super::{Alignment, Cell, scalar::KEEP_BYTES, trace};
use super::{Aligner, Dag, Error, Input, Model, S, STANDARD, T, example, replay};
use crate::Op::{Delete as D, Insert as I, Match as M};

pub(super) fn check(
    worker: &mut Aligner, dag: &Dag, g: &Input, q: &[u8], model: Model, expected: Option<usize>,
) -> Option<Alignment> {
    let Some(price) = expected else {
        assert_eq!(worker.align(q, dag), Err(Error::ScoreOverflow));
        assert_eq!(worker.align_at_most(q, dag, usize::MAX), Ok(None));
        for stride in 1..=q.len().clamp(1, 4) {
            assert_eq!(worker.core.prices.align(q, dag, usize::MAX, &mut worker.core.scratch, stride), Ok(None));
        }
        return None;
    };
    let path = worker.align(q, dag).unwrap();
    assert_eq!(path.score, price, "{q:?} {g:?} {model:?}");
    assert_eq!(path.query, 0..q.len());
    assert_eq!(replay(q, &g.spell(&path.walk), model, &path.runs), price as u128);
    if price != 0 {
        assert_eq!(worker.align_at_most(q, dag, price - 1), Ok(None));
    }
    for k in price..=price.saturating_add(1) {
        assert_eq!(worker.align_at_most(q, dag, k).unwrap().as_ref(), Some(&path));
    }
    // Cover every possible spacing on the tiny panel. Larger comparisons
    // include the full table and deliberately short final slabs.
    let mut compare = |stride| {
        if price > 0 {
            assert_eq!(worker.core.prices.align(q, dag, price - 1, &mut worker.core.scratch, stride), Ok(None));
        }
        for k in price..=price.saturating_add(1) {
            let other = worker.core.prices.align(q, dag, k, &mut worker.core.scratch, stride).unwrap();
            assert_eq!(other.as_ref(), Some(&path), "stride {stride} {model:?} {q:?} {g:?}");
        }
    };
    if q.len() <= 4 {
        for stride in 1..=q.len().max(1) { compare(stride); }
    } else {
        for stride in [1, 2, q.len().isqrt(), q.len() - 1, q.len()] { compare(stride); }
    }
    Some(path)
}

#[test]
fn a_more_expensive_insertion_crosses_the_checkpoint() {
    // At AC the completed price on CA is 4. The open insertion on A
    // costs 6 but extending it wins at the next layer.
    let g = Input::new(b"CA", &[(S, 2), (S, 1), (1, 2), (2, T)]);
    example(&g, b"ACG", STANDARD, 7, &[2], &[M, I, I]);
}

#[test]
fn deletions_stay_on_the_boundary_layer() {
    let g = Input::new(b"ACGT", &[(S, 2), (S, 1), (1, 2), (2, 3), (3, 4), (4, T)]);
    example(&g, b"AT", STANDARD, 7, &[1, 2, 3, 4], &[M, D, D, M]);
    example(&g, b"", STANDARD, 8, &[2, 3, 4], &[D; 3]);
}

#[test]
fn checkpoints_and_active_rows_share_one_bounded_cache() {
    let make = |n| {
        let input = Input::chain(&vec![b'A'; n]);
        Dag::new(&input.nodes, &input.edges).unwrap()
    };
    let (small, medium, large) = (make(1), make(600), make(1500));
    // Exercise the wide worker for all three sizes.
    let mut a = Aligner::new(usize::MAX, 5, 1).unwrap();
    let warm = a.align(b"A", &small).unwrap();
    let before = a.core.scratch.capacity();
    let q = vec![b'A'; 400];
    let b = trace::spacing::<1>(q.len(), large.width());
    let rows = b + q.len().div_ceil(b);
    assert!(rows * large.width() * size_of::<Cell>() > KEEP_BYTES);
    assert_eq!(a.align_at_most(&q, &large, 1104), Ok(None));
    assert_eq!(a.core.scratch.capacity(), before);
    let long = a.align(&q, &large).unwrap();
    assert_eq!(long.score, 1105);
    assert!(long.walk.iter().copied().eq(1..=1500));
    assert_eq!(a.core.scratch.capacity(), before);
    assert_eq!(a.align(b"A", &small), Ok(warm));
    let hit = a.align(&q, &medium).unwrap();
    assert_eq!(hit.score, 205);
    assert_eq!(a.core.scratch.len(), rows * medium.width());
    assert!(a.core.scratch.capacity() * size_of::<Cell>() <= KEEP_BYTES);
    let full = a.core.prices.align(&q, &medium, usize::MAX, &mut a.core.scratch, q.len());
    assert_eq!(full, Ok(Some(hit)));
    assert_eq!(a.core.scratch.len(), rows * medium.width());
    assert!(rows < q.len() / 2);
    assert_eq!(a.score(&q, &small), Ok(404));
    assert_eq!(a.core.scratch.len(), 2 * small.width());
}
