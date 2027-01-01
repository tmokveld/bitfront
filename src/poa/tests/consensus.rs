use super::{S, T, check::observe};
use crate::{graph::{Aligner, Error}, poa::{Consensus, Edge, Graph}};

fn build(groups: &[(&[u8], usize)]) -> Graph {
    let reads: Vec<_> = groups.iter().flat_map(|&(r, n)| std::iter::repeat_n(r, n)).collect();
    let mut g = Graph::from_read(reads[0]).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    for &r in &reads[1..] { g.add(&mut a, r).unwrap(); }
    observe(&g, &reads);
    g
}

fn check(g: &Graph, sequence: &[u8], walk: &[usize], support: &[usize]) {
    let actual = g.consensus().unwrap();
    assert_eq!(actual.walk, walk);
    assert_eq!(actual.sequence, sequence);
    assert_eq!(actual.edge_support, support);
    assert_eq!(actual.total_support, support.iter().map(|&w| w as u128).sum::<u128>());
}

#[test]
fn tied_deletion_changes_the_next_vote_and_price() {
    // AA then A can delete either A. The reverse pair wins, so the
    // shorter read starts at vertex 2. Deleting the last A instead
    // costs the new leading A its vote. With AAB as the third read
    // that same change leaves no exact path for AB.
    for n in [2, 385, 2049] {
        let a = vec![b'A'; n + 1];
        let g = build(&[(&a[..n], 1), (&a[..n - 1], 1), (&a, 1)]);
        assert!(g.paths().nth(1).unwrap().iter().copied().eq(2..=n));
        let result = g.consensus().unwrap();
        assert_eq!(result.sequence, a);
        assert_eq!(result.walk[0], n + 1);
        assert!(result.walk[1..].iter().copied().eq(1..=n));
    }
    let g = build(&[(b"AA", 1), (b"A", 1), (b"AAB", 1)]);
    let hit = Aligner::new(2, 5, 1).unwrap().align(b"AB", g.dag()).unwrap();
    assert_eq!((hit.score, hit.walk), (0, vec![2, 3]));
}

#[test]
fn long_minority_detour() {
    let g = build(&[(b"AC", 6), (b"AGTC", 4)]);
    for (from, to, support) in [(S, 1, 10), (1, 2, 6), (1, 3, 4), (3, 4, 4), (4, 2, 4), (2, T, 10)] {
        assert!(g.edges().contains(&Edge { from, to, support }));
    }
    // At C, 6 beats 4 even though 6 loses to the detour's 4+4+4.
    check(&g, b"AC", &[1, 2], &[10, 6, 10]);
    assert_eq!(g.consensus().unwrap().total_support, 26);
    let reverse = build(&[(b"AGTC", 4), (b"AC", 6)]);
    check(&reverse, b"AC", &[1, 4], &[10, 6, 10]);
    let long = [b"A".as_slice(), &[b'G'; 259], b"C"].concat();
    check(&build(&[(b"AC", 2), (&long, 1)]), b"AC", &[1, 2], &[3, 2, 3]);
    for n in [1, 5] {
        let tied = build(&[(b"AC", n), (b"AGTC", n)]);
        check(&tied, b"AGTC", &[1, 3, 4, 2], &[2*n, n, n, n, 2*n]);
    }
}

#[test]
fn edge_beats_predecessor_coverage_then_break_ties_by_prefix_and_id() {
    let g = build(&[(b"AC", 3), (b"GC", 2), (b"GT", 2)]);
    assert_eq!(g.node(3).unwrap().support, 4); // G more common than A
    check(&g, b"AC", &[1, 2], &[3, 3, 5]);
    let tied = build(&[(b"AC", 1), (b"GC", 1), (b"GT", 1)]);
    check(&tied, b"GC", &[3, 2], &[2, 1, 2]);
    let mut exact = build(&[(b"AC", 1), (b"GC", 1)]);
    check(&exact, b"AC", &[1, 2], &[1, 1, 2]);
    // Scramble both storage orders for this read-only operation.
    exact.edges.reverse();
    exact.dag.reverse_incoming();
    check(&exact, b"AC", &[1, 2], &[1, 1, 2]);
    check(&build(&[(b"GC", 1), (b"AC", 1)]), b"GC", &[1, 2], &[1, 1, 2]);
}

#[test]
fn leading_trailing_and_competing_empty_edges() {
    check(&build(&[(b"C", 3), (b"AC", 2)]), b"C", &[1], &[3, 5]);
    check(&build(&[(b"C", 3), (b"CA", 2)]), b"C", &[1], &[5, 3]);
    check(&build(&[(b"A", 2), (b"AGTT", 1)]), b"A", &[1], &[3, 2]);
    check(&build(&[(b"A", 1), (b"AC", 1)]), b"AC", &[1, 2], &[2, 1, 1]);
    check(&build(&[(b"", 3)]), b"", &[], &[3]);
    check(&build(&[(b"", 1), (b"A", 1)]), b"A", &[1], &[1, 1]);
    check(&build(&[(b"A", 1), (b"", 2)]), b"", &[], &[2]);
    // No single nonempty final edge has support two.
    check(&build(&[(b"", 2), (b"A", 1), (b"C", 1), (b"G", 1)]), b"", &[], &[2]);
    check(&build(&[(b"AA", 1), (b"A", 2)]), b"A", &[2], &[2, 3]);
}

#[test]
fn recombinant_is_read_only_and_owns_its_counts() {
    let mut g = build(&[(b"ACT", 2), (b"ACG", 2), (b"GCA", 3)]);
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let frozen = g.snapshot().unwrap();
    let hit = a.align(b"ACA", &frozen).unwrap();
    let before = format!("{g:?}");
    let selected = g.consensus().unwrap();
    assert!(g.paths().all(|p| p != selected.walk));
    assert_eq!(selected, Consensus {
        sequence: b"ACA".to_vec(), walk: vec![1, 2, 6],
        edge_support: vec![4, 4, 3, 3], total_support: 14,
    });
    assert_eq!(a.align(b"ACA", g.dag()).unwrap(), hit);
    let mut costly = Aligner::new(2, usize::MAX, 1).unwrap();
    assert_eq!(g.add(&mut costly, b""), Err(Error::ScoreOverflow));
    assert_eq!(g.consensus().unwrap(), selected);
    assert_eq!(format!("{g:?}"), before);
    assert_eq!(g.add(&mut a, b"ACA").unwrap(), hit);
    check(&g, b"ACA", &[1, 2, 6], &[5, 5, 4, 4]);
    drop(g);
    assert_eq!(selected.edge_support, [4, 4, 3, 3]);
    assert_eq!(a.align(b"ACA", &frozen).unwrap(), hit);
}

#[test]
fn wide_accumulation_preserves_the_winner() {
    let mut g = build(&[(b"AC", 1), (b"AGTC", 1)]);
    // Simulate n copies of each read without materializing them.
    // At C the winning prefix has weight 4n versus 2n. Wrapping usize
    // would give the opposite order, even on 64-bit hosts.
    let n = usize::MAX / 2;
    for e in &mut g.edges { e.support *= n; }
    check(&g, b"AGTC", &[1, 3, 4, 2], &[2*n, n, n, n, 2*n]);
    assert_eq!(g.consensus().unwrap().total_support, 7 * n as u128);
}

#[test]
fn every_short_stream_has_the_best_signed_walk() {
    // Exhaust all ordered streams of up to four words over two bytes,
    // including absent, empty and recombined alternatives.
    let words: &[&[u8]] = &[b"", b"A", b"B", b"AA", b"AB", b"BA", b"BB"];
    let mut streams = 0;
    for model in super::MODELS {
        let mut worker = Aligner::new(model.0, model.1, model.2).unwrap();
        for depth in 1..=4 {
            for mut code in 0..words.len().pow(depth) {
                let mut reads = Vec::new();
                for _ in 0..depth {
                    reads.push(words[code % words.len()]);
                    code /= words.len();
                }
                let g = Graph::from_reads(&reads, &mut worker).unwrap();
                let state = observe(&g, &reads);
                super::choices::robust(&g, &state);
                for key in [0, 27, 28, 76, 91, 140, 201, 255] {
                    super::choices::additive(&g, &state, key);
                }
                streams += 1;
            }
        }
    }
    assert_eq!(streams, 8_400);
}

#[test]
fn weighted_products_and_sums_are_checked() {
    use crate::poa::{ConsensusError, ConsensusMethod::Weighted, ConsensusWeights};
    let mut g = Graph::from_read(b"AA").unwrap();
    for e in &mut g.edges { e.support = usize::MAX; }
    for weight in [i64::MIN, i64::MAX] {
        let w = ConsensusWeights { edge_weight: weight, ..Default::default() };
        let actual = g.consensus_with(Weighted(w));
        if usize::BITS == 64 {
            assert_eq!(actual, Err(ConsensusError::ScoreOverflow));
        } else {
            assert_eq!(actual.unwrap().sequence, b"AA");
        }
    }
}

#[test]
#[cfg(target_pointer_width = "64")]
fn overflowing_transition_fails_before_the_path_is_filtered_out() {
    use crate::poa::{ConsensusError, ConsensusMethod::Weighted, ConsensusWeights};
    let mut g = build(&[(b"A", 4)]);
    // Both products fit. Their sum does not, even before accumulating
    // a prefix. The sink edge is below threshold and cannot rescue it.
    g.edges.iter_mut().find(|e| e.from == 0).unwrap().support = usize::MAX;
    for weight in [i64::MIN, i64::MAX] {
        let w = ConsensusWeights {
            edge_weight: weight, node_weight: weight, min_edge_support: usize::MAX,
        };
        assert_eq!(g.consensus_with(Weighted(w)), Err(ConsensusError::ScoreOverflow));
    }
}
