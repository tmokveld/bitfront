//! Storage order, state carried across calls and graph shapes beyond the
//! exhaustive panel. Large cases have either few spellings or a known optimum.

use super::super::Alignment;
use super::{Aligner, Dag, Input, Model, S, STANDARD, T, affine_oracle as pair, minimum, scoring, scripts, traceback};
use crate::{Op, Run, affine};

struct Random(u64);

impl Random {
    fn below(&mut self, limit: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 32) as usize % limit
    }

    fn shuffle<T>(&mut self, items: &mut [T]) {
        for i in 1..items.len() { items.swap(i, self.below(i + 1)); }
    }

    fn text(&mut self, len: usize, alphabet: usize) -> Vec<u8> {
        (0..len).map(|_| self.below(alphabet) as u8).collect()
    }

    // Force an incoming edge at every non-source and a way out of every
    // non-sink, then add skips. The resulting DAG need not have a backbone
    // that passes through all vertices.
    fn graph(&mut self, n: usize, alphabet: usize, density: usize) -> Input {
        let mut g = Input::new(&self.text(n, alphabet), &[]);
        let mut order = (1..=n).collect::<Vec<_>>();
        self.shuffle(&mut order);
        order.insert(0, S);
        order.push(T);
        for v in 1..order.len() {
            g.edges.push((order[self.below(v)], order[v]));
        }
        for (i, &u) in order[..=n].iter().enumerate() {
            let next = &order[i + 1..];
            if !g.edges.iter().any(|e| e.0 == u) {
                g.edges.push((u, next[self.below(next.len())]));
            }
            for &v in next {
                if self.below(100) < density && !g.edges.contains(&(u, v)) {
                    g.edges.push((u, v));
                }
            }
        }
        g
    }
}

// Keep these small enough to enumerate every spelling and edit script.
// Renumber sparsely without preserving topological or physical order.
pub(super) fn tiny_graphs(seed: u64, trials: usize, mut visit: impl FnMut(Input, Vec<u8>)) {
    let mut r = Random(seed);
    for _ in 0..trials {
        let n = r.below(6);
        let m = r.below(6);
        let alphabet = [1, 2, 4, 256][r.below(4)];
        let density = r.below(80);
        let mut g = r.graph(n, alphabet, density);
        let sparse = |id| match id { S | T => id, _ => T - id * 3817 };
        for (id, _) in &mut g.nodes { *id = sparse(*id); }
        for (a, b) in &mut g.edges { *a = sparse(*a); *b = sparse(*b); }
        r.shuffle(&mut g.nodes);
        r.shuffle(&mut g.edges);
        visit(g, r.text(m, alphabet));
    }
}

fn exercise(
    worker: &mut Aligner, model: Model, g: &Input, q: &[u8], expected: Option<usize>,
) -> Option<Alignment> {
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    scoring::check(worker, &dag, q, expected);
    traceback::check(worker, &dag, g, q, model, expected)
}

fn campaign(seed: u64, trials: usize) {
    let max = usize::MAX;
    let mut random = Random(seed);
    let mut workers = [
        STANDARD, (1, 0, 1), (15, 5, 1), (6, 0, 3), (1, 13, 7),
        (max, 0, max / 2), (3, max, 1), (max / 3, max - 1, 1),
    ].map(|m| (m, Aligner::new(m.0, m.1, m.2).unwrap()));
    for trial in 0..trials {
        let (model, worker) = &mut workers[trial % workers.len()];
        let n = random.below(10);
        let m = random.below(13);
        let alphabet = [1, 2, 4, 256][random.below(4)];
        let density = random.below(50);
        let mut g = random.graph(n, alphabet, density);
        let q = random.text(m, alphabet);
        let paths = g.paths().unwrap();
        let expected = minimum(&paths, &q, *model);
        let hit = exercise(worker, *model, &g, &q, expected);
        if n <= 5 && m <= 5 && let Some(hit) = &hit {
            let answers = paths.iter().map(|p| scripts::tiny(&q, &p.text, *model)).collect::<Vec<_>>();
            let (walk, script) = scripts::winner(&paths, answers.iter());
            assert_eq!(hit.walk, walk.ids);
            assert_eq!(hit.runs, script.runs());
        }

        random.shuffle(&mut g.nodes);
        random.shuffle(&mut g.edges);
        let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
        dag.reverse_incoming();
        assert_eq!(worker.align_at_most(&q, &dag, usize::MAX).unwrap(), hit, "{seed} {trial}");
    }
}

#[test]
fn randomized_paths_permutations_and_reuse() { campaign(0x8e93_62f0_c141_c08b, 800); }

#[test]
#[ignore = "extended randomized release comparison"]
fn extended_random_graphs() { campaign(0x1af6_d302_2841_ed03, 50_000); }

#[test]
fn independent_pairwise_scores_on_single_paths() {
    let mut random = Random(0x26dd_c391_6c96_0031);
    for (x, o, e) in [STANDARD, (1, 0, 1), (15, 5, 1), (3, 7, 2)] {
        let mut a = Aligner::new(x, o, e).unwrap();
        let mut linear = affine::Aligner::new(x, o, e).unwrap();
        let costs = pair::Costs { mismatch: x, gaps: &[(o, e)] };
        for (n, m) in [(0, 4096), (2048, 4), (64, 129), (118, 63), (192, 193), (35, 0)] {
            let target = random.text(n, 4);
            let query = random.text(m, 4);
            let mut g = Input::chain(&target);
            g.nodes.reverse();
            g.edges.reverse();
            let expected = pair::global_score(&query, &target, costs);
            assert_eq!(linear.score(&query, &target, affine::Mode::Global), Ok(expected));
            let graph = exercise(&mut a, (x, o, e), &g, &query, Some(expected)).unwrap();
            assert!(graph.walk.iter().copied().eq(1..=n));
            // Pairwise ties can choose a different script.
            let path = linear.align(&query, &target, affine::Mode::Global).unwrap();
            assert_eq!(path.score, expected);
            pair::replay(&query, &target, affine::Mode::Global, costs, &path);
        }
    }
}

#[test]
fn nested_bubbles_and_long_gaps_at_joins() {
    let mut g = Input::chain(b"ACGGGCTA");
    // A shortcut encloses a second bubble. Several routes reach the
    // same final three vertices. The inner bubble has a direct end.
    g.edges.extend([(1, 6), (2, 5), (S, 2), (4, T)]);
    let paths = g.paths().unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    for q in [b"ACTA".as_slice(), b"ACGG", b"A", b"GGGCTA", b""] {
        exercise(&mut a, STANDARD, &g, q, minimum(&paths, q, STANDARD));
    }

    // A long query-only gap follows the shared C. Moving it to a flank
    // or switching branches cannot improve the length lower bound.
    let q = [b"AC".as_slice(), &[b'X'; 257], b"GGGCTA"].concat();
    let hit = exercise(&mut a, STANDARD, &g, &q, minimum(&paths, &q, STANDARD)).unwrap();
    assert_eq!(hit.runs, [
        Run { op: Op::Match, len: 2 }, Run { op: Op::Insert, len: 257 },
        Run { op: Op::Match, len: 6 },
    ]);

    // Deleting the long run after A uses the open deletion even
    // where entering a shared vertex from the source looks cheaper.
    let mut g = Input::chain(&[b"A".as_slice(), &[b'Z'; 300], b"C"].concat());
    g.edges.push((S, 2));
    let hit = exercise(&mut a, STANDARD, &g, b"AC", minimum(&g.paths().unwrap(), b"AC", STANDARD)).unwrap();
    assert_eq!(hit.walk.len(), 302);
    assert_eq!(hit.runs[1], Run { op: Op::Delete, len: 300 });
}

#[test]
fn dense_joins_past_byte_degree_and_alternating_outliers() {
    const N: usize = 300;
    let mut g = Input::new(&[b'X'; 2 * N + 1], &[]);
    for i in 1..=N {
        g.edges.extend([(S, i), (N + i, 2 * N + 1)]);
        g.edges.extend((N + 1..=2 * N).map(|j| (i, j)));
    }
    g.edges.push((2 * N + 1, T));
    g.nodes[N - 1].1 = b'A';
    g.nodes[2 * N - 1].1 = b'B';
    g.nodes[2 * N].1 = b'C';
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let unique = exercise(&mut a, STANDARD, &g, b"ABC", Some(0)).unwrap();
    assert_eq!(unique.walk, [N, 2 * N, 2 * N + 1]);
    exercise(&mut a, STANDARD, &Input::chain(b""), b"A", Some(6));
    g.edges.reverse();
    let tied = exercise(&mut a, STANDARD, &g, b"", Some(8)).unwrap();
    assert_eq!(tied.walk, [1, N + 1, 2 * N + 1]);
    exercise(&mut a, STANDARD, &Input::chain(b"XX"), b"X", Some(6));
    assert_eq!(exercise(&mut a, STANDARD, &g, b"ABC", Some(0)), Some(unique));
}

#[test]
fn very_different_path_lengths_and_homopolymer_ties() {
    let mut g = Input::chain(&[b'A'; 321]);
    g.edges.extend([(S, T), (1, T), (S, 321)]);
    let paths = g.paths().unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    for n in [0, 1, 161, 315, 2] {
        let query = vec![b'A'; n];
        let price = paths.iter().map(|p| {
            pair::global_score(&query, &p.text, pair::Costs { mismatch: 2, gaps: &[(5, 1)] })
        }).min();
        let hit = exercise(&mut a, STANDARD, &g, &query, price).unwrap();
        if n == 161 { assert_eq!(hit.walk, [1]); }
        if n == 315 { assert_eq!(hit.walk.len(), 321); }
    }
}

#[test]
fn maximum_price_with_insertion_and_deletion_at_slab_boundaries() {
    let short = [b'A'; 224];
    let long = [&short[..112], &[b'C'; 16], &short[112..]].concat();
    let model = (usize::MAX, usize::MAX - 16, 1);
    let mut worker = Aligner::new(model.0, model.1, model.2).unwrap();
    for (q, t, gap) in [
        (short.as_slice(), long.as_slice(), Op::Delete),
        (long.as_slice(), short.as_slice(), Op::Insert),
    ] {
        // Every nonempty walk has length t.len(). A single gap of 16
        // attains the length lower bound, exactly usize::MAX. At stride
        // 14 the deletion stays on layer 112. The insertion spans 120
        // at stride 15. Node 120 has an identically labelled rival.
        let mut g = Input::chain(t);
        g.nodes.push((T - 1, t[119]));
        g.edges.extend([(119, T - 1), (T - 1, 121), (S, T)]);
        exercise(&mut worker, model, &g, &[0; 260], None);
        let hit = exercise(&mut worker, model, &g, q, Some(usize::MAX)).unwrap();
        assert!(hit.walk.iter().copied().eq(1..=t.len()));
        assert_eq!(hit.runs, [
            Run { op: Op::Match, len: 112 }, Run { op: gap, len: 16 },
            Run { op: Op::Match, len: 112 },
        ]);
    }
}

fn whole_cases(seed: u64, count: usize) {
    use super::whole::{Reference, replay};
    use crate::affine::Gap;
    use crate::graph::{Ends, TwoPieceAligner, adaptive::{Engine, Force}};

    fn compare<const N: usize, const F: usize>(
        core: &mut crate::graph::adaptive::Worker<N, F>, ends: Ends, q: &[u8], dag: &Dag,
        want: &crate::graph::Placement,
    ) {
        let price = want.alignment.score;
        for (force, engine) in [
            (Force::Auto, None), (Force::Wide, Some(Engine::Wide)),
            (Force::Wave, Some(Engine::Wave)), (Force::Strips, Some(Engine::Strips)),
        ] {
            core.control.force = force;
            for k in [price.saturating_sub(1), price, price + 1, usize::MAX] {
                let check = |got| if let Some(e) = engine { assert_eq!(got, Some(e), "{force:?}") };
                assert_eq!(core.score(ends, q, dag, k), Ok((k >= price).then_some(price)));
                check(core.control.last.engine);
                let result = core.place(ends, q, dag, k).unwrap();
                assert_eq!(result.as_ref(), (k >= price).then_some(want), "{force:?} {q:?} {dag:?}");
                check(core.control.last.engine);
            }
        }
        core.control.force = Force::Auto;
    }

    let mut random = Random(seed);
    for trial in 0..count {
        let n = 16 + random.below(47);
        let m = [24, 31, 32, 47, 63, 64, 65, 77, 127, 129][trial % 10];
        let alphabet = [1, 2, 4, 10, 256][random.below(5)];
        let density = [0, 1, 5, 20][random.below(4)];
        let mut g = random.graph(n, alphabet, density);
        let sparse = |id| match id { S | T => id, _ => T - id * 1327 };
        for (id, _) in &mut g.nodes { *id = sparse(*id); }
        for (a, b) in &mut g.edges { *a = sparse(*a); *b = sparse(*b); }
        random.shuffle(&mut g.nodes);
        random.shuffle(&mut g.edges);
        let q = random.text(m, alphabet);
        let reference = Reference::new(&g);
        let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
        if trial % 2 == 0 { dag.reverse_incoming(); }
        let mismatch = [1, 4, 7, 21][random.below(4)];
        let lines = [
            [(0, 3), (4, 1)], [(1, 2), (1, 2)], [(9, 1), (0, 4)],
            [(3, 2), (12, 2)], [(7, 5), (4, 6)], [(0, 1), (0, 1)],
        ][random.below(6)];
        let [(o, e), (a, b)] = lines;
        let mut one = Aligner::new(mismatch, o, e).unwrap();
        let mut two = TwoPieceAligner::new(mismatch,
            Gap { open: o, extend: e }, Gap { open: a, extend: b }).unwrap();
        for gaps in [&lines[..1], &lines[..]] {
            super::clipped::matrix(&reference, &dag, &q, pair::Costs { mismatch, gaps }, trial);
        }
        for ends in [Ends::Global, Ends::Prefix, Ends::Infix] {
            let costs = pair::Costs { mismatch, gaps: &lines[..1] };
            let want = reference.solve(&q, ends, costs);
            replay(&g, &q, costs, ends, &want);
            compare(&mut one.core, ends, &q, &dag, &want);
            let costs = pair::Costs { mismatch, gaps: &lines };
            let both = reference.solve(&q, ends, costs);
            replay(&g, &q, costs, ends, &both);
            if lines[0] == lines[1] { assert_eq!(both, want); }
            compare(&mut two.core, ends, &q, &dag, &both);
        }
    }
    eprintln!("whole gap reference seed {seed:#x}, {count} DAGs, six whole-query and four clipped configurations");
}

#[test]
fn whole_runs_and_cuts() { whole_cases(0xb3a9_c497_0f12_c656, if cfg!(debug_assertions) { 6 } else { 40 }); }

#[test]
#[ignore = "independent whole-run prices and stable keys on larger DAGs"]
fn extended_whole_runs_and_cuts() { whole_cases(0x7cc2_3aa4_5453_1715, 800); }
