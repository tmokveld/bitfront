use super::{MODELS, Model, S, STANDARD, T, Table, check::{observe, snapshot}, construction, oracle};
use crate::{affine::tests::oracle as pair, graph::{Aligner, Dag, Error}, poa::Graph};

struct Random(u64);

impl Random {
    fn pick(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 32) as usize % n
    }
    fn shuffle<T>(&mut self, values: &mut [T]) {
        for i in 1..values.len() { values.swap(i, self.pick(i + 1)); }
    }
}

// Large streams can have exponentially many walks. Check the one-path
// starting price independently, then replay and apply every chosen script
// to the dense reference. Keep a second graph with forced trace spacing.
fn layouts(reads: &[&[u8]], model: Model, random: &mut Random) -> usize {
    let (x, o, e) = model;
    let mut a = Aligner::new(x, o, e).unwrap();
    let mut g = Graph::from_read(reads[0]).unwrap();
    let mut forced = Graph::from_read(reads[0]).unwrap();
    let mut check = construction::alternatives(reads[0], model);
    let mut retries = 0;
    let mut table = Table::first(reads[0]);
    let mut old = observe(&g, &reads[..1]);
    for (i, &read) in reads.iter().enumerate().skip(1) {
        let saved = g.snapshot().unwrap();
        let mut input = old.input();
        random.shuffle(&mut input.nodes);
        random.shuffle(&mut input.edges);
        let mut reordered = Dag::new(&input.nodes, &input.edges).unwrap();
        reordered.reverse_incoming();
        let hit = g.add(&mut a, read).unwrap();
        let text = input.spell(&hit.walk);
        assert_eq!(oracle::replay(read, &text, model, &hit.runs), hit.score as u128);
        if i == 1 {
            let costs = pair::Costs { mismatch: x, gaps: &[(o, e)] };
            assert_eq!(pair::global_score(read, reads[0], costs), hit.score);
        }
        assert_eq!(a.score(read, &saved), Ok(hit.score));
        snapshot(&saved, &old);
        let full = read.len().max(1);
        let strides = [full, 1, 2, 7, full.isqrt()];
        for stride in strides {
            assert_eq!(a.with_stride(read, &reordered, stride).unwrap(), hit);
        }
        forced.dag.reverse_incoming();
        let other = a.with_stride(read, forced.dag(), strides[i % strides.len()]).unwrap();
        assert_eq!(other, hit);
        forced.record(read, &other).unwrap();
        table.record(read, &hit.walk, &hit.runs);
        old = observe(&g, &reads[..=i]);
        assert_eq!(old, observe(&forced, &reads[..=i]));
        retries += check(&reads[..=i], &hit, &old);
        assert_eq!(old, table.state());
    }
    retries
}

fn campaign(seed: u64, small: usize, large: usize) -> usize {
    let mut rng = Random(seed);
    for i in 0..small {
        let alphabet = [1, 2, 4, 256][rng.pick(4)];
        let reads: Vec<Vec<u8>> = (0..2 + rng.pick(3)).map(|_| {
            (0..rng.pick(5)).map(|_| rng.pick(alphabet) as u8).collect()
        }).collect();
        let refs: Vec<_> = reads.iter().map(Vec::as_slice).collect();
        let model = [STANDARD, MODELS[1], MODELS[2], (3, 0, 2), (4, 1, 3)][i % 5];
        construction::compare(&refs, model);
    }
    let mut retries = 0;
    for i in 0..large {
        let n = 8 + rng.pick(85);
        let alphabet = [1, 2, 4, 256][rng.pick(4)];
        let mut reads = vec![(0..n).map(|_| rng.pick(alphabet) as u8).collect::<Vec<_>>()];
        for _ in 0..3 + rng.pick(6) {
            let mut read = reads[0].clone();
            for _ in 0..rng.pick(n / 2) {
                let j = rng.pick(read.len());
                let byte = rng.pick(alphabet) as u8;
                match rng.pick(3) {
                    0 => read[j] = byte,
                    1 => read.insert(j, byte),
                    _ => { read.remove(j); }
                }
            }
            reads.push(read);
        }
        rng.shuffle(&mut reads);
        let refs: Vec<_> = reads.iter().map(Vec::as_slice).collect();
        retries += layouts(&refs, MODELS[i % MODELS.len()], &mut rng);
    }
    eprintln!("seed {seed:#x}, {small} enumerated and {large} forced-layout streams, {retries} trace retries");
    retries
}

#[test]
fn random_streams() { assert_eq!(campaign(0x4f83_ccaa_036e_991d, 160, 6), 0); }

#[test]
#[ignore = "extended progressive script, storage and recovery checks"]
fn extended_streams() {
    // Even a forced wavefront observes the depth cap. A steep mismatch
    // fee produces long histories on five first additions in this set.
    assert!(campaign(0xd91f_ef36_1717_c381, 20_000, 400) <= 5);
}

#[test]
fn full_alphabet_in_one_column_and_a_join_of_degree_257() {
    let reads = (0..=255).map(|b| [b, 42]).collect::<Vec<_>>();
    let mut refs = reads.iter().map(|r| &r[..]).collect::<Vec<_>>();
    refs.push(&[42]);
    let mut g = Graph::from_read(refs[0]).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    for &r in &refs[1..] { g.add(&mut a, r).unwrap(); }
    let state = observe(&g, &refs);
    assert_eq!(state.nodes.len(), 257);
    assert_eq!(state.order, [0, 1]);
    assert_eq!(state.nodes.values().filter(|n| n.1 == 0).count(), 256);
    assert_eq!(state.edges.keys().filter(|e| e.1 == 2).count(), 257);
    assert_eq!(state.edges[&(S, 2)], 1);
    assert_eq!(state.edges[&(2, T)], 257);
    for &r in &refs { assert_eq!(a.score(r, g.dag()), Ok(0)); }
}

#[test]
fn literal_repeats_and_nested_deletions() {
    let all = (0..=255).collect::<Vec<_>>();
    let mut g = Graph::from_read(&all).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    for _ in 0..3 { assert_eq!(g.add(&mut a, &all).unwrap().score, 0); }
    let state = observe(&g, &[all.as_slice(); 4]);
    assert_eq!((state.nodes.len(), state.order.len()), (256, 256));
    assert!(state.edges.values().all(|&n| n == 4));

    let mut rng = Random(0x1122_1377_fdcc_a013);
    let chain = b"ACGT".repeat(32);
    let inner = [&chain[..30], &chain[51..]].concat();
    let outer = [&chain[..11], &chain[93..]].concat();
    let wide = [b"ACT".as_slice(), &[42; 131], b"TG"].concat();
    let reads = [&chain[..], &inner, &outer, b"ACGT", b"", &wide, b"TT", &chain];
    assert_eq!(layouts(&reads, STANDARD, &mut rng), 0);
    // Make both bypass positions unambiguous with unique flanks.
    let mut g = Graph::from_read(&all).unwrap();
    for (lo, hi) in [(80, 100), (20, 180)] {
        let bypass = [&all[..lo], &all[hi..]].concat();
        g.add(&mut a, &bypass).unwrap();
        assert!(g.edges().iter().any(|e| (e.from, e.to, e.support) == (lo, hi + 1, 1)));
    }
}

#[test]
#[ignore = "large outliers with full and short checkpoint spacings"]
fn long_chains_alternating_workspaces_and_bypasses() {
    let mut rng = Random(0x4500_170e_a659_b339);
    let chain = b"ACAT".repeat(256);
    let mut insertion = chain.clone();
    insertion.splice(399..399, [b'X'; 257]);
    let homopolymer = [b'A'; 511];
    let reads = [&chain[..], &insertion, b"A", &homopolymer, b"", &chain, b"-"];
    assert!(layouts(&reads, STANDARD, &mut rng) <= 2);
    let text = (0..40_000).map(|_| rng.pick(256) as u8).collect::<Vec<_>>();
    let mut g = Graph::from_read(&text).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let hit = g.add(&mut a, b"").unwrap();
    assert_eq!(hit.walk.len(), text.len());
    assert_eq!(hit.score, 40_005);
    observe(&g, &[&text, b""]);
}

#[test]
fn failed_attempts_do_not_shift_ids_or_lose_an_endpoint() {
    let mut high = Aligner::new(3, usize::MAX, 1).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut g = Graph::from_read(b"").unwrap();
    let mut clean = Graph::from_read(b"").unwrap();
    let reads: &[&[u8]] = &[b"", b"AA", b"CA", b"CCA", b"", b"\0\xff-"];
    for (i, &r) in reads.iter().enumerate().skip(1) {
        let before = observe(&g, &reads[..i]);
        for n in [19, 14, 12] {
            assert_eq!(g.add(&mut high, &vec![1; n]), Err(Error::ScoreOverflow));
            assert_eq!(observe(&g, &reads[..i]), before);
            assert_eq!(high.score(b"", g.dag()), Ok(0));
        }
        assert_eq!(g.add(&mut a, r).unwrap(), clean.add(&mut a, r).unwrap());
        assert_eq!(observe(&g, &reads[..=i]), observe(&clean, &reads[..=i]));
    }
}

#[test]
fn adaptive_stream_preserves_every_prefix_and_failed_addition() {
    use crate::graph::tests::{Engine, Force, Stop};

    let base = (0..512).map(|j| (j * 71 % 251) as u8).collect::<Vec<_>>();
    let mut fork = base.clone();
    fork[128] = 252;
    let mut edits = fork.clone();
    edits[384] = 253;
    let mut hard = fork.clone();
    hard[256..].fill(255);
    let reads: &[&[u8]] = &[&base, &fork, &edits, &fork, &hard, &base[..120], &edits];

    let mut table = Table::first(&base);
    let mut automatic = Graph::from_read(&base).unwrap();
    let mut scalar = Graph::from_read(&base).unwrap();
    let mut packed = Graph::from_read(&base).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut wide = Aligner::new(2, 5, 1).unwrap();
    let mut strips = Aligner::new(2, 5, 1).unwrap();
    wide.force(Force::Wide);
    strips.force(Force::Strips);
    let mut costly = Aligner::new(1, usize::MAX, 1).unwrap();
    let mut old = observe(&automatic, &reads[..1]);
    for (i, &read) in reads.iter().enumerate().skip(1) {
        let snapshot_before = automatic.snapshot().unwrap();
        assert_eq!(automatic.add(&mut costly, &[0; 19]), Err(Error::ScoreOverflow));
        assert_eq!(observe(&automatic, &reads[..i]), old);
        assert_eq!(costly.score(&base, automatic.dag()), Ok(0));
        let hit = automatic.add(&mut a, read).unwrap();
        assert_eq!(scalar.add(&mut wide, read).unwrap(), hit);
        assert_eq!(wide.route().engine, Some(Engine::Wide));
        assert_eq!(packed.add(&mut strips, read).unwrap(), hit);
        assert_eq!(strips.route().engine, Some(Engine::Strips));
        let route = a.route();
        match i {
            1..=3 => {
                assert_eq!(route.wave, Some(Ok(true)));
                assert_eq!(route.engine, Some(Engine::Wave));
            }
            4 => {
                assert!(matches!(route.wave, Some(Err(Stop::Price | Stop::Work))), "{route:?}");
                assert!(route.strips);
                assert_eq!(route.engine, Some(Engine::Strips));
            }
            5 => {
                assert_eq!(route.wave, None);
                assert_eq!(route.engine, Some(Engine::Strips));
            }
            _ => {}
        }
        let text = old.input().spell(&hit.walk);
        assert_eq!(oracle::replay(read, &text, STANDARD, &hit.runs), hit.score as u128);
        snapshot(&snapshot_before, &old);
        table.record(read, &hit.walk, &hit.runs);
        old = observe(&automatic, &reads[..=i]);
        assert_eq!(old, table.state());
        assert_eq!(old, observe(&scalar, &reads[..=i]));
        assert_eq!(old, observe(&packed, &reads[..=i]));
    }
}
