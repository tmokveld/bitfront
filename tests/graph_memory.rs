//! Refuse memory at every point of a graph call. Each call must return
//! the exact answer or report the shortage. It must never claim a miss.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

use bitfront::affine::Gap;
use bitfront::graph::{Aligner, Dag, Error, SINK, SOURCE, TwoPieceAligner};
use bitfront::poa::Graph;

#[derive(Clone, Copy)]
enum Rule { Never, Only(usize), From(usize), Above(usize) }

thread_local! {
    static RULE: Cell<Rule> = const { Cell::new(Rule::Never) };
    static COUNT: Cell<usize> = const { Cell::new(0) };
}

struct Strict;

#[global_allocator]
static STRICT: Strict = Strict;

fn refuse(size: usize) -> bool {
    let n = COUNT.get();
    COUNT.set(n + 1);
    match RULE.get() {
        Rule::Never => false,
        Rule::Only(k) => n == k,
        Rule::From(k) => n >= k,
        Rule::Above(bytes) => size > bytes,
    }
}

unsafe impl GlobalAlloc for Strict {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        if refuse(l.size()) { std::ptr::null_mut() } else { unsafe { System.alloc(l) } }
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        if refuse(n) { std::ptr::null_mut() } else { unsafe { System.realloc(p, l, n) } }
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) { unsafe { System.dealloc(p, l) } }
}

// Lift the rule before any assertion needs memory of its own.
fn under<R>(rule: Rule, call: impl FnOnce() -> R) -> (R, usize) {
    COUNT.set(0);
    RULE.set(rule);
    let answer = call();
    RULE.set(Rule::Never);
    (answer, COUNT.get())
}

// A chain with one alternative byte and optionally a distant shortcut.
fn fork(n: usize, shortcut: bool) -> (Dag, Vec<u8>) {
    let mut q: Vec<u8> = (0..n).map(|i| (i * 73 % 251) as u8).collect();
    let mut nodes: Vec<_> = q.iter().enumerate().map(|(i, &b)| (i + 1, b)).collect();
    let mut edges: Vec<_> = (1..n).map(|v| (v, v + 1)).collect();
    edges.extend([(SOURCE, 1), (n, SINK), (n / 3, n + 1), (n + 1, n / 3 + 2)]);
    if shortcut { edges.push((1, n)); }
    nodes.push((n + 1, 252));
    q[n / 3] = 252;
    (Dag::new(&nodes, &edges).unwrap(), q)
}

// Every refusal in turn, first alone and then with all later ones. The
// same worker has to recover without any help. Unoptimized builds are
// hundreds of times slower and try every fifth.
fn each<W, A: PartialEq + std::fmt::Debug>(
    fresh: impl Fn() -> W, call: impl Fn(&mut W) -> Result<A, Error>,
) -> (usize, usize) {
    let (want, count) = under(Rule::Never, || call(&mut fresh()));
    let want = want.unwrap();
    let (mut exact, mut short) = (0, 0);
    for k in (0..count).step_by(if cfg!(debug_assertions) { 5 } else { 1 }) {
        for rule in [Rule::Only(k), Rule::From(k)] {
            let mut worker = fresh();
            match under(rule, || call(&mut worker)).0 {
                Ok(got) => { assert_eq!(got, want); exact += 1; }
                Err(e) => { assert_eq!(e, Error::InputTooLong); short += 1; }
            }
            if matches!(rule, Rule::Only(_)) { assert_eq!(call(&mut worker).as_ref(), Ok(&want)); }
        }
    }
    (exact, short)
}

// The shortest query that starts with a wavefront. It finishes the
// first query and refuses the others after some work.
macro_rules! never_a_false_miss {
    ($name:ident, $new:expr, $score:ident, $align:ident) => {
        #[test]
        fn $name() {
            let (dag, mut easy) = fork(384, false);
            easy[300] = 254;
            let (mut mixed, mut late) = (easy.clone(), easy.clone());
            for i in (150..380).step_by(12) { mixed[i] = 254; }
            late[225..].fill(255);
            let mut total = (0, 0);
            let best = $new.$score(&easy, &dag, 9).unwrap().unwrap();
            for (q, k) in [(&easy, best - 1), (&easy, best), (&mixed, 999), (&late, 999)] {
                let score = each(|| $new, |a| a.$score(q, &dag, k));
                let align = each(|| $new, |a| a.$align(q, &dag, k));
                total.0 += score.0 + align.0;
                total.1 += score.1 + align.1;
            }
            // Refusals have to end both in another engine and in an error.
            assert!(total.0 > 20 && total.1 > 20, "{total:?}");
        }
    };
}

fn one() -> Aligner { Aligner::new(2, 5, 1).unwrap() }

fn two() -> TwoPieceAligner {
    TwoPieceAligner::new(4, Gap { open: 6, extend: 2 }, Gap { open: 24, extend: 1 }).unwrap()
}

never_a_false_miss!(global_calls_survive_refusals, one(), score_at_most, align_at_most);
never_a_false_miss!(prefix_calls_survive_refusals, one(), score_prefix_at_most, align_prefix_at_most);
never_a_false_miss!(infix_calls_survive_refusals, one(), score_infix_at_most, align_infix_at_most);
never_a_false_miss!(two_piece_calls_survive_refusals, two(), score_at_most, align_at_most);

#[test]
fn a_chain_needs_a_border_and_65_tiles() {
    let n = 999;
    let nodes: Vec<_> = (1..=n).map(|v| (v, b'A')).collect();
    let edges: Vec<_> = (0..n).map(|v| (v, v + 1)).chain([(n, SINK)]).collect();
    let dag = Dag::new(&nodes, &edges).unwrap();
    // One byte per price through 127 query bytes and two from there on.
    for (m, lane) in [(127, 1), (128, 2)] {
        let mut q = vec![b'A'; m];
        q[m / 2] = b'B';
        let bytes = lane * 3 * (1000 + 64 * 65);
        for (limit, want) in [(bytes, Ok(2)), (bytes - 1, Err(Error::InputTooLong))] {
            assert_eq!(under(Rule::Above(limit), || one().score_prefix(&q, &dag)).0, want);
        }
    }
}

#[test]
fn a_score_can_finish_with_only_two_wide_rows() {
    let (dag, mut q) = fork(512, true);
    q[200..].fill(255);
    // The shortcut keeps every tile of a strip in use. Two rows of three
    // 16-byte prices take 49,248 bytes.
    let bytes = 2 * (512 + 2) * 3 * 16;
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let want = [a.score(&q, &dag), a.score_prefix(&q, &dag), a.score_infix(&q, &dag)];
    for (limit, fits) in [(bytes, true), (bytes - 1, false)] {
        let mut a = Aligner::new(2, 5, 1).unwrap();
        let got = [
            under(Rule::Above(limit), || a.score(&q, &dag)).0,
            under(Rule::Above(limit), || a.score_prefix(&q, &dag)).0,
            under(Rule::Above(limit), || a.score_infix(&q, &dag)).0,
        ];
        assert_eq!(got, if fits { want } else { [Err(Error::InputTooLong); 3] });
        assert_eq!([a.score(&q, &dag), a.score_prefix(&q, &dag), a.score_infix(&q, &dag)], want);
    }
}

#[test]
fn a_refused_addition_leaves_the_graph_alone() {
    let (_, read) = fork(400, false);
    let mut other = read.clone();
    other[250..].reverse();
    other.drain(40..60);
    let start = || {
        let mut g = Graph::from_read(&read).unwrap();
        let mut a = Aligner::new(2, 5, 1).unwrap();
        g.add(&mut a, &read[..380]).unwrap();
        (g, a)
    };
    let rows = |g: &Graph| g.msa().map(Iterator::collect).collect::<Vec<Vec<_>>>();
    let (mut g, mut a) = start();
    let before = rows(&g);
    let (want, count) = under(Rule::Never, || g.add_with_path(&mut a, &other));
    let want = want.map(|added| (added.alignment, added.read_path.to_vec())).unwrap();
    let after = rows(&g);
    let mut failed = 0;
    for k in 0..count {
        for rule in [Rule::Only(k), Rule::From(k)] {
            let (mut g, mut a) = start();
            let mut got = under(rule, || g.add_with_path(&mut a, &other)).0
                .map(|added| (added.alignment, added.read_path.to_vec()));
            if got.is_err() {
                failed += 1;
                assert_eq!(rows(&g), before);
                got = g.add_with_path(&mut a, &other)
                    .map(|added| (added.alignment, added.read_path.to_vec()));
            }
            assert_eq!(got.as_ref(), Ok(&want));
            assert_eq!(rows(&g), after);
        }
    }
    assert!(failed > 0);
}
