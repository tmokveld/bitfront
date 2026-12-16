// Included once per revision. Only `bf` (the library under test) differs.
use super::{Mode, Model, Pair, Task};
use bf::{Op, Run, affine, local, search};
use std::hint::black_box;

pub(super) fn replay(model: Model, q: &[u8], t: &[u8], score: usize, runs: &[Run]) {
    replay_with(model, q, t, score, runs, |a, b| a == b)
}

fn replay_with(model: Model, q: &[u8], t: &[u8], score: usize, runs: &[Run], matched: impl Fn(u8, u8) -> bool) {
    let [reward, mismatch, o, e, p, f] = model.costs();
    let (mut i, mut j, mut value) = (0, 0, 0i64);
    assert!(runs.windows(2).all(|w| w[0].op != w[1].op));
    for &Run { op, len } in runs {
        assert!(len > 0);
        match op {
            Op::Match | Op::Mismatch => {
                let columns = q[i..i + len].iter().zip(&t[j..j + len]);
                for (&a, &b) in columns { assert_eq!(matched(a, b), op == Op::Match); }
                value += if op == Op::Match { (reward * len) as i64 } else { -((mismatch * len) as i64) };
            }
            Op::Insert | Op::Delete => value -= (o + e * len).min(p + f * len) as i64,
        }
        if op != Op::Delete { i += len; }
        if op != Op::Insert { j += len; }
    }
    assert_eq!((i, j), (q.len(), t.len()));
    assert_eq!(value, if model.local() { score as i64 } else { -(score as i64) });
}

// Keep the entire result observable, including owned runs; project to scores
// only after the call. The timed path never executes the replay.
macro_rules! call {
    ($bound:expr, $full:expr, |$k:ident| $limited:expr) => {
        black_box(match $bound { Some($k) => $limited.unwrap(), None => Some($full.unwrap()) })
    };
}

pub(super) fn unit(mode: Mode) -> impl FnMut(&Pair, Task, bool) -> Option<usize> {
    move |pair, task, check| {
        let (q, t, bound) = pair.inputs();
        match task {
            Task::Score => match mode {
                Mode::Global => call!(bound, bf::distance(q, t), |k| bf::distance_at_most(q, t, k)),
                Mode::Prefix => call!(bound, bf::prefix_distance(q, t), |k| bf::prefix_distance_at_most(q, t, k)),
                Mode::Suffix => call!(bound, bf::suffix_distance(q, t), |k| bf::suffix_distance_at_most(q, t, k)),
                Mode::Infix => call!(bound, bf::infix_distance(q, t), |k| bf::infix_distance_at_most(q, t, k)),
            },
            Task::Locate => match mode {
                Mode::Prefix => call!(bound, bf::prefix_locate(q, t), |k| bf::prefix_locate_at_most(q, t, k)),
                Mode::Suffix => call!(bound, bf::suffix_locate(q, t), |k| bf::suffix_locate_at_most(q, t, k)),
                Mode::Infix => call!(bound, bf::infix_locate(q, t), |k| bf::infix_locate_at_most(q, t, k)),
                Mode::Global => unreachable!(),
            }.map(|hit| {
                if check {
                    if mode == Mode::Prefix { assert_eq!(hit.target.start, 0); }
                    if mode == Mode::Suffix { assert_eq!(hit.target.end, t.len()); }
                    assert_eq!(rust_edlib::distance(q, &t[hit.target]).unwrap(), hit.score);
                }
                hit.score
            }),
            Task::Path => {
                let hit = match mode {
                    Mode::Global => call!(bound, bf::align(q, t), |k| bf::align_at_most(q, t, k)),
                    Mode::Prefix => call!(bound, bf::prefix_align(q, t), |k| bf::prefix_align_at_most(q, t, k)),
                    Mode::Suffix => call!(bound, bf::suffix_align(q, t), |k| bf::suffix_align_at_most(q, t, k)),
                    Mode::Infix => call!(bound, bf::infix_align(q, t), |k| bf::infix_align_at_most(q, t, k)),
                }?;
                if check {
                    if matches!(mode, Mode::Global | Mode::Prefix) { assert_eq!(hit.target.start, 0); }
                    if matches!(mode, Mode::Global | Mode::Suffix) { assert_eq!(hit.target.end, t.len()); }
                    replay(Model::Edit(mode), q, &t[hit.target], hit.score, &hit.runs);
                }
                Some(hit.score)
            }
            Task::Summary => unreachable!(),
        }
    }
}

pub(super) fn affine(model: Model) -> impl FnMut(&Pair, Task, bool) -> Option<usize> {
    let [_, b, o, e, p, f] = model.costs();
    let m = match model.placement().unwrap() {
        Mode::Global => affine::Mode::Global,
        Mode::Infix => affine::Mode::Infix,
        Mode::Prefix => affine::Mode::Prefix,
        Mode::Suffix => affine::Mode::Suffix,
    };
    let mut a = if matches!(model, Model::Dual(_)) {
        affine::Aligner::two_piece(b, affine::Gap { open: o, extend: e }, affine::Gap { open: p, extend: f })
    } else {
        affine::Aligner::new(b, o, e)
    }.unwrap();
    move |pair, task, check| {
        let (q, t, bound) = pair.inputs();
        match task {
            Task::Score => call!(bound, a.score(q, t, m), |k| a.score_at_most(q, t, m, k)),
            Task::Locate => {
                let h = call!(bound, a.locate(q, t, m), |k| a.locate_at_most(q, t, m, k))?;
                if check {
                    assert_eq!(h.query, 0..q.len());
                    if matches!(m, affine::Mode::Global | affine::Mode::Prefix) { assert_eq!(h.target.start, 0); }
                    if matches!(m, affine::Mode::Global | affine::Mode::Suffix) { assert_eq!(h.target.end, t.len()); }
                    let span = &t[h.target];
                    if q.len() * span.len() <= 1_500_000 {
                        assert_eq!(-super::oracle::two_piece_score::<true>(q, span, model.costs()), h.score as i128);
                    } else {
                        assert_eq!(a.score(q, span, affine::Mode::Global).unwrap(), h.score);
                    }
                }
                Some(h.score)
            }
            Task::Summary => {
                let h = call!(bound, a.summary(q, t, m), |k| a.summary_at_most(q, t, m, k))?;
                if check {
                    let path = call!(bound, a.align(q, t, m), |k| a.align_at_most(q, t, m, k)).unwrap();
                    assert_eq!((&h.query, &h.target), (&path.query, &path.target));
                    replay(model, &q[h.query], &t[h.target], h.score, &path.runs);
                    assert_eq!(h.matches, path.runs.iter().filter(|r| r.op == Op::Match).map(|r| r.len).sum::<usize>());
                }
                Some(h.score)
            }
            Task::Path => {
                let hit = call!(bound, a.align(q, t, m), |k| a.align_at_most(q, t, m, k))?;
                if check {
                    assert_eq!(hit.query, 0..q.len());
                    if matches!(m, affine::Mode::Global | affine::Mode::Prefix) { assert_eq!(hit.target.start, 0); }
                    if matches!(m, affine::Mode::Global | affine::Mode::Suffix) { assert_eq!(hit.target.end, t.len()); }
                    replay(model, q, &t[hit.target], hit.score, &hit.runs);
                }
                Some(hit.score)
            }
        }
    }
}

pub(super) fn local(model: Model) -> impl FnMut(&Pair, Task, bool) -> Option<usize> {
    let [r, b, o, e, p, f] = model.costs();
    let mut a = if model == Model::LocalDual {
        local::Aligner::two_piece(r, b, affine::Gap { open: o, extend: e }, affine::Gap { open: p, extend: f })
    } else {
        local::Aligner::new(r, b, o, e)
    }.unwrap();
    move |pair, task, check| {
        let (q, t, bound) = pair.inputs();
        match task {
            Task::Score => call!(bound, a.score(q, t), |k| a.score_at_least(q, t, k)),
            Task::Locate => call!(bound, a.locate(q, t), |k| a.locate_at_least(q, t, k)).map(|h| {
                if check {
                    let score = super::oracle::two_piece_score::<true>(&q[h.query], &t[h.target], model.costs());
                    assert_eq!(score, h.score as i128);
                }
                h.score
            }),
            Task::Path => {
                let hit = call!(bound, a.align(q, t), |k| a.align_at_least(q, t, k))?;
                if check { replay(model, &q[hit.query], &t[hit.target], hit.score, &hit.runs); }
                Some(hit.score)
            }
            Task::Summary => unreachable!(),
        }
    }
}

pub(super) fn fixed(pair: &Pair, task: Task, check: bool) -> Option<usize> {
    let (q, t, bound) = pair.inputs();
    match task {
        Task::Score => call!(bound, local::score(q, t), |k| local::score_at_least(q, t, k)),
        Task::Locate => call!(bound, local::locate(q, t), |k| local::locate_at_least(q, t, k)).map(|h| {
            if check {
                let (a, b) = (&q[h.query], &t[h.target]);
                assert_eq!(rust_edlib::distance(a, b).unwrap(), h.edits);
                assert_eq!(a.len() + b.len(), h.score + 3 * h.edits);
            }
            h.score
        }),
        Task::Path => {
            let hit = call!(bound, local::align(q, t), |k| local::align_at_least(q, t, k))?;
            if check { replay(Model::Fixed, &q[hit.query], &t[hit.target], hit.score, &hit.runs); }
            Some(hit.score)
        }
        Task::Summary => unreachable!(),
    }
}

pub(super) fn panel<'a>(patterns: &[&'a [u8]], k: usize) -> search::Searcher<'a> {
    search::Searcher::new(black_box(patterns), k, search::Options::default()).unwrap()
}

type Hit = (usize, bool, usize, usize);

pub(super) fn endpoints<'a>(patterns: &[&'a [u8]], k: usize) -> impl FnMut(&[u8], Option<&mut Vec<Hit>>) + use<'a> {
    let a = panel(patterns, k);
    let mut buffers = search::Buffers::default();
    move |t, mut observed| {
        let mut finished = false;
        a.visit_batch(&[black_box(t)], &mut buffers, search::Detail::Endpoints, |index, event| {
            let event = black_box(event);
            if let Some(hits) = &mut observed {
                assert!(index == 0 && !finished);
                match event {
                    search::Event::Endpoint { pattern_index, strand, end, score, right_clip } => {
                        assert_eq!(right_clip, 0);
                        hits.push((pattern_index, strand == search::Strand::Reverse, end, score));
                    }
                    search::Event::End { found } => {
                        assert_eq!(found, !hits.is_empty());
                        finished = true;
                    }
                    search::Event::Match(_) => panic!("unexpected path in endpoint stream"),
                }
            }
            Ok::<_, std::convert::Infallible>(())
        }).unwrap();
        if observed.is_some() { assert!(finished); }
    }
}

pub(super) fn hits(panel: &search::Searcher<'_>, t: &[u8]) -> Vec<Hit> {
    panel.search(t).unwrap().into_iter().map(|hit| {
        let q = panel.pattern(hit.pattern_index, hit.strand).unwrap();
        let a = hit.alignment;
        // These panels use canonical patterns. The only ambiguity is N in the record.
        replay_with(Model::Edit(Mode::Infix), q, &t[a.target.clone()], a.score, &a.runs,
            |x, y| x == y || y == b'N');
        (hit.pattern_index, hit.strand == search::Strand::Reverse, a.target.end, a.score)
    }).collect()
}
