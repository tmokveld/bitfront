use super::super::Alignment;
use super::{Aligner, Dag, Error, Input, Model, replay};

pub(super) fn check(
    worker: &mut Aligner, dag: &Dag, g: &Input, q: &[u8], model: Model, expected: Option<usize>,
) -> Option<Alignment> {
    let Some(price) = expected else {
        assert_eq!(worker.align(q, dag), Err(Error::ScoreOverflow));
        assert_eq!(worker.align_at_most(q, dag, usize::MAX), Ok(None));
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
    Some(path)
}
