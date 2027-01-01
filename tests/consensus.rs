//! Public callers. Reconstruct every count from the read paths.
use bitfront::{
    graph::{Aligner, SINK, SOURCE},
    poa::{Consensus, ConsensusError, ConsensusMethod, ConsensusWeights, Graph},
};
use std::collections::BTreeMap;
use ConsensusMethod::{HeaviestPath, Incoming, Weighted};

fn graph(reads: &[&[u8]]) -> Graph {
    Graph::from_reads(reads, &mut Aligner::new(2, 5, 1).unwrap()).unwrap()
}

fn steps(ids: &[usize]) -> impl Iterator<Item = (usize, usize)> {
    [SOURCE].into_iter().chain(ids.iter().copied()).zip(ids.iter().copied().chain([SINK]))
}

fn replay(g: &Graph, c: &Consensus) {
    let mut support = BTreeMap::new();
    for p in g.paths() {
        for pair in steps(p) {
            *support.entry(pair).or_insert(0usize) += 1;
        }
    }
    let sequence: Vec<_> = c.walk.iter().map(|&v| g.node(v).unwrap().byte).collect();
    let counts: Vec<_> = steps(&c.walk).map(|pair| support[&pair]).collect();
    assert_eq!(c.sequence, sequence);
    assert_eq!(c.edge_support, counts);
    assert_eq!(c.total_support, counts.iter().map(|&n| n as u128).sum::<u128>());
    assert_eq!(&g.consensus_from_walk(&c.walk).unwrap(), c);
}

#[test]
fn choose_a_read_or_recombine() {
    let g = graph(&[b"AC", b"AGC", b"AC"]);
    let longest = g.paths().rev().max_by_key(|p| p.len()).unwrap();
    let custom = g.consensus_from_walk(longest).unwrap();
    assert_eq!(custom.sequence, b"AGC");
    assert_eq!(custom.edge_support, [3, 1, 1, 3]);
    assert_eq!(custom.total_support, 8);
    assert_eq!(g.consensus().unwrap().sequence, b"AC");
    replay(&g, &custom);
    replay(&g, &g.consensus().unwrap());

    let g = graph(&[b"AXXC", b"AXXC", b"AXXE", b"AXXE", b"BXXD", b"BXXD", b"BXXD"]);
    let mut pairs = BTreeMap::new();
    for p in g.paths() {
        *pairs.entry((p[0], p[3])).or_insert(0) += 1;
    }
    let linked = g.paths().rev().max_by_key(|p| pairs[&(p[0], p[3])]).unwrap();
    let c = g.consensus_from_walk(linked).unwrap();
    assert_eq!(c.sequence, b"BXXD");
    let recombinant = g.consensus_from_walk(&[1, 2, 3, 7]).unwrap();
    assert!(g.paths().all(|p| p != recombinant.walk));
    assert_eq!(recombinant.sequence, b"AXXD");
    assert_eq!(recombinant, g.consensus().unwrap());
    replay(&g, &c);
    replay(&g, &recombinant);
}

#[test]
fn reject_bad_steps_without_changing_the_graph() {
    use ConsensusError::*;
    let g = graph(&[b"ABCD"]);
    let saved = g.consensus().unwrap();
    for id in [SOURCE, SINK, 5, usize::MAX - 1] {
        assert_eq!(g.consensus_from_walk(&[1, id]), Err(InvalidNode { position: 1, id }));
    }
    for (p, position, from, to) in [
        (&[][..], 0, SOURCE, SINK), (&[2, 3, 4], 0, SOURCE, 2),
        (&[1, 3, 4], 1, 1, 3), (&[1, 2], 2, 2, SINK),
    ] {
        assert_eq!(g.consensus_from_walk(p), Err(MissingEdge { position, from, to }));
    }
    assert_eq!(g.consensus_from_walk(&[1, 2, 1]), Err(RepeatedNode { position: 2, id: 1 }));
    assert_eq!(g.consensus_from_walk(&[1, 2, 3, 4, 1]), Err(WalkTooLong { position: 4, id: 1 }));
    assert_eq!(g.consensus().unwrap(), saved);
    replay(&g, &saved);
}

#[test]
fn adjacent_edges_can_share_just_one_endpoint() {
    let g = graph(&[b"", b"", b"A"]);
    // The neighboring source edge goes to the sink too, with count 2.
    let a = g.consensus_from_walk(&[1]).unwrap();
    assert_eq!(a.edge_support, [1, 1]);
    replay(&g, &a);
    let g = graph(&[b"AC", b"AGC", b"AC"]);
    // A has two successors. ID 3 is followed by a lower ID.
    let inserted = g.consensus_from_walk(&[1, 3, 2]).unwrap();
    assert_eq!(inserted.edge_support, [3, 1, 1, 3]);
    replay(&g, &inserted);
}

#[test]
fn choose_the_objective_and_keep_raw_counts() {
    let g = graph(&[b"A", b"A", b"A", b"BCD", b"BCD"]);
    let a = g.consensus().unwrap();
    let bcd = g.consensus_with(HeaviestPath).unwrap();
    assert_eq!(a.sequence, b"A");
    assert_eq!(a.edge_support, [3, 3]);
    assert_eq!(a.total_support, 6);
    assert_eq!(bcd.sequence, b"BCD");
    assert_eq!(bcd.edge_support, [2, 2, 2, 2]);
    assert_eq!(bcd.total_support, 8);
    let threshold = |min_edge_support| Weighted(ConsensusWeights {
        min_edge_support, ..Default::default()
    });
    assert_eq!(g.consensus_with(Incoming).unwrap(), a);
    assert_eq!(g.consensus_with(threshold(0)).unwrap(), bcd);
    assert_eq!(g.consensus_with(threshold(3)).unwrap(), a);
    assert_eq!(g.consensus_with(threshold(4)), Err(ConsensusError::NoPath));
    let squared = g.consensus_by(|edge| Some((edge.support as i128).pow(2))).unwrap();
    assert_eq!(squared, a);
    let by_node = g.consensus_by(|edge| {
        Some(g.node(edge.to).map_or(0, |node| node.support as i128))
    });
    assert_eq!(by_node.unwrap(), bcd);
    let mut calls = 0;
    let failure = g.try_consensus_by(|edge| {
        calls += 1;
        if edge.to == SINK { Err("stop") } else { Ok(Some(0)) }
    });
    assert!(matches!(failure, Err(ConsensusError::Scorer { error: "stop", .. })));
    assert!(calls <= g.edges().len());
    replay(&g, &a);
    replay(&g, &bcd);
}

#[test]
fn direct_edge_negative_scores_and_all_representable_values() {
    use ConsensusError::{NoPath, ScoreOverflow};
    let empty = graph(&[b"", b""]);
    for value in [i128::MIN, -1, 0, i128::MAX] {
        let direct = empty.consensus_by(|_| Some(value)).unwrap();
        assert_eq!(direct.edge_support, [2]);
        assert_eq!(direct.total_support, 2);
        replay(&empty, &direct);
    }
    let g = graph(&[b"A", b""]);
    assert!(g.consensus_by(|_| Some(0)).unwrap().walk.is_empty());
    assert!(g.consensus_by(|_| Some(-1)).unwrap().walk.is_empty());
    assert_eq!(g.consensus_by(|e| (e.from != SOURCE).then_some(0)), Err(NoPath));
    assert_eq!(g.consensus_by(|e| (e.to != SINK).then_some(0)), Err(NoPath));
    assert_eq!(g.consensus_by(|_| None), Err(NoPath));
    for value in [i128::MIN, i128::MAX] {
        assert_eq!(g.consensus_by(|_| Some(value)), Err(ScoreOverflow));
        let c = g.consensus_by(|e| {
            if (e.from, e.to) == (SOURCE, SINK) {
                None
            } else {
                Some(if e.to == SINK { 0 } else { value })
            }
        }).unwrap();
        assert_eq!(c.sequence, b"A");
        replay(&g, &c);
    }
    assert_eq!(g.consensus().unwrap().sequence, b"A");

    // B already has a complete offer of zero. A's losing offer would
    // underflow and must fail the request even though B could win.
    let g = graph(&[b"A", b"B"]);
    assert_eq!(g.consensus_by(|e| Some(match (e.from, e.to) {
        (SOURCE, 1) => i128::MIN,
        (1, SINK) => -1,
        _ => 0,
    })), Err(ScoreOverflow));
    assert_eq!(g.consensus_by(|e| match (e.from, e.to) {
        (SOURCE, 1) => None,
        (1, SINK) => Some(i128::MIN),
        _ => Some(0),
    }).unwrap().sequence, b"B");
}

#[test]
fn callback_order_includes_unreachable_edges_and_stops_on_errors() {
    let g = graph(&[b"AC", b"AGC", b"BGC", b"", b"BC"]);
    let mut expected = Vec::new();
    for v in g.dag().nodes().map(|(id, _)| id).chain([SINK]) {
        let mut edges: Vec<_> = g.edges().iter().copied().filter(|e| e.to == v).collect();
        edges.sort_by_key(|e| std::cmp::Reverse(e.from));
        expected.extend(edges);
    }
    let mut seen = Vec::new();
    let err = g.consensus_by(|edge| {
        seen.push(edge);
        (edge.from != SOURCE).then_some(i128::MAX)
    });
    assert_eq!(err, Err(ConsensusError::NoPath));
    assert_eq!(seen, expected);
    for (at, &edge) in expected.iter().enumerate() {
        seen.clear();
        let err = g.try_consensus_by(|e| {
            seen.push(e);
            if e == edge { Err(at) } else { Ok(Some(1)) }
        });
        assert_eq!(err, Err(ConsensusError::Scorer { edge, error: at }));
        assert_eq!(seen, expected[..=at]);
    }
    let scored = g.try_consensus_by(|e| Ok::<_, ()>(Some(e.support as i128))).unwrap();
    assert_eq!(scored, g.consensus_with(HeaviestPath).unwrap());
    replay(&g, &scored);
}

#[test]
fn identical_spellings_can_have_distinct_evidence_and_ties() {
    let g = graph(&[b"A", b"AA", b"AB", b"AAB"]);
    let left = g.consensus_from_walk(&[1, 4]).unwrap();
    let right = g.consensus_from_walk(&[2, 3]).unwrap();
    assert_eq!(left.sequence, b"AB");
    assert_eq!(left.sequence, right.sequence);
    assert_ne!(left.edge_support, right.edge_support);
    // Two disjoint AB walks tie. The smaller last ID wins even though
    // it has the larger first ID. Reverse storage and prefix order differ.
    let paths = [left.walk.as_slice(), right.walk.as_slice()];
    let winner = g.consensus_by(|e| {
        paths.iter().any(|p| steps(p).any(|pair| pair == (e.from, e.to))).then_some(0)
    }).unwrap();
    assert_eq!(winner, right);
    replay(&g, &winner);
}

#[test]
fn selections_between_additions_do_not_change_later_results() {
    let mut g = Graph::from_read(b"").unwrap();
    let mut control = Graph::from_read(b"").unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut b = Aligner::new(2, 5, 1).unwrap();
    let bytes: Vec<u8> = (0..=255).collect();
    for read in [&bytes[..], &bytes, &bytes[1..], b"\0-\xff", b"", b"XX", b"X", b"XX"] {
        let before = format!("{g:?}");
        let earlier = g.snapshot().unwrap();
        let saved: Vec<_> = g.msa().map(|r| r.collect::<Vec<_>>()).collect();
        let c = g.consensus().unwrap();
        for m in [Incoming, HeaviestPath, ConsensusMethod::Robust, Weighted(ConsensusWeights {
            node_weight: -100, ..Default::default()
        })] {
            replay(&g, &g.consensus_with(m).unwrap());
        }
        assert!(g.consensus_from_walk(&[SINK]).is_err());
        assert!(g.consensus_by(|_| None).is_err());
        for p in g.paths() { replay(&g, &g.consensus_from_walk(p).unwrap()); }
        assert_eq!(format!("{g:?}"), before);
        assert_eq!(g.msa().map(|r| r.collect::<Vec<_>>()).collect::<Vec<_>>(), saved);
        assert_eq!(c, control.consensus().unwrap());
        let hit = g.add(&mut a, read).unwrap();
        assert_eq!(hit, control.add(&mut b, read).unwrap());
        assert_eq!(hit, Aligner::new(2, 5, 1).unwrap().align(read, &earlier).unwrap());
        assert_eq!(format!("{g:?}"), format!("{control:?}"));
        assert_eq!(g.consensus(), control.consensus());
    }
}

// Enumerate every score table on this graph, including reachability
// failures and ties between paths of unequal lengths. The list of walks
// comes directly from the two starts into A and the direct edge.
#[test]
fn score_every_assignment_on_a_fork_and_an_empty_alternative() {
    let g = graph(&[b"A", b"AA", b""]);
    let paths = [&[][..], &[1], &[2, 1]];
    let mut pairs: Vec<_> = g.edges().iter().map(|e| (e.from, e.to)).collect();
    pairs.sort_unstable();
    assert_eq!(pairs, [(0, 1), (0, 2), (0, SINK), (1, SINK), (2, 1)]);
    for mut code in 0..4usize.pow(pairs.len() as u32) {
        let lookup: BTreeMap<_, _> = pairs.iter().map(|&pair| {
            let score = [None, Some(-2), Some(0), Some(2)][code % 4];
            code /= 4;
            (pair, score)
        }).collect();
        let expected = paths.iter().filter_map(|&p| {
            let total = steps(p).map(|pair| lookup[&pair]).sum::<Option<i128>>()?;
            Some((total, p))
        }).max_by(|(a, x), (b, y)| a.cmp(b).then_with(|| y.iter().rev().cmp(x.iter().rev())));
        let got = g.consensus_by(|e| lookup[&(e.from, e.to)]);
        if let Some((_, ids)) = expected {
            let c = got.unwrap();
            assert_eq!(c.walk, ids);
            replay(&g, &c);
        } else {
            assert_eq!(got, Err(ConsensusError::NoPath));
        }
    }
}

#[test]
fn equal_lengths_can_hide_shifted_deletions() {
    // Each read lacks five consecutive letters, starting at 0, 10 or 21.
    // At every raw offset two reads agree, but the plurality loses KLMNO.
    let truth = b"ABCDEFGHIJKLMNOPQRSTUVWXYZ";
    let reads = [0, 10, 21].map(|i| [&truth[..i], &truth[i + 5..]].concat());
    let g = graph(&reads.each_ref().map(Vec::as_slice));
    let draft: Vec<_> = (0..reads[0].len()).map(|i| {
        let [x, y, z] = reads.each_ref().map(|r| r[i]);
        if x == y || x == z { x } else { assert_eq!(y, z); y }
    }).collect();
    assert_eq!(draft, b"ABCDEFGHIJPQRSTUVWXYZ");
    let mut unit = Aligner::new(1, 0, 1).unwrap();
    let hit = unit.align(&draft, g.dag()).unwrap();
    assert_eq!(hit.score, 0);
    let chosen = g.consensus_from_walk(&hit.walk).unwrap();
    assert_eq!(chosen.sequence, draft);
    assert_eq!(bitfront::distance(truth, &chosen.sequence).unwrap(), 5);
    let recovered = g.consensus().unwrap();
    assert_eq!(recovered.sequence, truth);
    // All observations have the same length. Robust accepts the shorter
    // plurality in this case and loses five bytes to incoming.
    let guess = g.consensus_with(ConsensusMethod::Robust).unwrap();
    assert_eq!(guess.sequence, draft);
    replay(&g, &guess);
    assert!(g.paths().all(|p| p != recovered.walk));
    replay(&g, &chosen);
    replay(&g, &recovered);
}

#[test]
fn projecting_a_draft_can_move_away_from_a_reachable_truth() {
    // The only spellings are empty and AA. Each costs one against A.
    let g = graph(&[b"", b"AA"]);
    let mut unit = Aligner::new(1, 0, 1).unwrap();
    let hit = unit.align(b"A", g.dag()).unwrap();
    assert_eq!(hit.score, 1);
    assert!(hit.walk.is_empty()); // source is the smaller terminal predecessor
    assert!(g.consensus_from_walk(&[1]).is_err());
    let projected = g.consensus_from_walk(&hit.walk).unwrap();
    assert_eq!(projected.edge_support, [1]);
    assert_eq!(bitfront::distance(&projected.sequence, b"AA").unwrap(), 2);
    assert_eq!(unit.score(b"AA", g.dag()).unwrap(), 0);
    replay(&g, &projected);
}

#[test]
fn an_extra_copy_can_outweigh_a_majority() {
    // Both labels are possible. Scoring the same evidence against a
    // different label changes which rule wins, without changing a vote.
    let g = graph(&[b"XY", b"XY", b"XYXY"]);
    let a = g.consensus().unwrap();
    let b = g.consensus_with(HeaviestPath).unwrap();
    assert_eq!(a.sequence, b"XY");
    assert_eq!(a.edge_support, [2, 3, 3]);
    assert_eq!(b.sequence, b"XYXY");
    assert_eq!(b.edge_support, [1, 1, 1, 3, 3]);
    assert_eq!(bitfront::distance(&a.sequence, &b.sequence).unwrap(), 2);
    for c in [&a, &b] { replay(&g, c); }
    assert_eq!(g.consensus().unwrap(), a);
}

#[test]
fn robust_can_change_repeat_length_with_original_edge_counts() {
    let mut g = graph(&[b"AAA", b"AA", b"AAAA"]);
    let old = g.consensus().unwrap();
    assert_eq!(old.sequence, b"AAAA");
    let result = g.consensus_with(ConsensusMethod::Robust).unwrap();
    assert_eq!(result.sequence, b"AAA");
    assert_eq!(result.walk, [1, 2, 3]);
    assert_eq!(result.edge_support, [1, 2, 3, 3]);
    assert_eq!(result.total_support, 9);
    replay(&g, &result);
    assert_eq!(g.consensus().unwrap(), old);
    assert_eq!(g.consensus_with(ConsensusMethod::Robust).unwrap(), result);

    // A subsequent update yields exactly the same graph as uninterrupted construction.
    g.add(&mut Aligner::new(2, 5, 1).unwrap(), b"A-").unwrap();
    let other = graph(&[b"AAA", b"AA", b"AAAA", b"A-"]);
    assert!(g.paths().eq(other.paths()));
    assert_eq!(g.edges(), other.edges());
    assert_eq!(g.consensus().unwrap(), other.consensus().unwrap());
    assert_eq!(g.consensus_with(ConsensusMethod::Robust), other.consensus_with(ConsensusMethod::Robust));
    assert_eq!(result.sequence, b"AAA");
}

#[test]
fn robust_handles_empty_and_literal_bytes_and_refuses_excess_work() {
    let bytes: Vec<u8> = (0..=255).collect();
    for word in [b"".as_slice(), &bytes] {
        let g = graph(&[word, word, word]);
        let result = g.consensus_with(ConsensusMethod::Robust).unwrap();
        replay(&g, &result);
        assert_eq!(result.sequence, word);
        assert_eq!(result, g.consensus().unwrap());
    }
    let g = graph(&[b"".as_slice(); 513]);
    assert!(matches!(g.consensus_with(ConsensusMethod::Robust),
        Err(ConsensusError::RobustLimit { limit: 512, .. })));
    assert_eq!(g.consensus().unwrap().edge_support, [513]);
}

#[test]
fn robust_can_recombine_or_reject_a_long_insertion() {
    let g = graph(&[b"AA", b"AAB", b"BAA"]);
    let c = g.consensus_with(ConsensusMethod::Robust).unwrap();
    assert_eq!(c.sequence, b"AAA");
    assert_eq!(c.walk, [1, 2, 5]);
    assert!(g.paths().all(|p| p != c.walk));
    replay(&g, &c);
    // AA is nearer to the reads in total. Robust need not minimize this sum.
    let sum = |s: &[u8]| [b"AA".as_slice(), b"AAB", b"BAA"].into_iter()
        .map(|r| bitfront::distance(s, r).unwrap()).sum::<usize>();
    assert!(sum(b"AA") < sum(&c.sequence));

    let long = [b"A".as_slice(), &[b'G'; 259], b"C"].concat();
    for reads in [[b"AC".as_slice(), b"AC", &long], [&long, b"AC", b"AC"]] {
        let g = graph(&reads);
        let answer = g.consensus_with(ConsensusMethod::Robust).unwrap();
        assert_eq!(answer.sequence, b"AC");
        replay(&g, &answer);
    }
}

#[test]
fn robust_dimension_limits_are_inclusive_and_local_to_that_method() {
    use ConsensusError::RobustLimit;
    use ConsensusMethod::Robust;

    // 512 observations and 131,072 bytes. One more byte crosses the
    // volume budget while keeping the same depth.
    let word = [b'-'; 256];
    let mut g = graph(&[word.as_slice(); 511]);
    let mut a = Aligner::new(2, 5, 1).unwrap();
    g.add(&mut a, &word).unwrap();
    let c = g.consensus_with(Robust).unwrap();
    assert_eq!(c.sequence, word);
    assert_eq!(c.edge_support, [512; 257]);

    let mut g = graph(&[word.as_slice(); 511]);
    g.add(&mut a, &[b'-'; 257]).unwrap();
    assert!(matches!(g.consensus_with(Robust), Err(RobustLimit { limit: 131_072, .. })));
    assert_eq!(g.consensus().unwrap().sequence, word);

    // Refuse a dense product before constructing a draft. The cheaper
    // incoming vote still works and needs no alignment workspace.
    for (len, limit) in [(18_432, 300_000_000), (18_433, 18_432)] {
        let g = Graph::from_read(&vec![0xff; len]).unwrap();
        assert!(matches!(g.consensus_with(Robust), Err(RobustLimit { limit: n, .. }) if n == limit));
        assert_eq!(g.consensus().unwrap().walk.len(), len);
    }
}

// Enumerate directly from the recorded read transitions, including the empty path.
fn spellings(g: &Graph) -> std::collections::BTreeSet<Vec<u8>> {
    use std::collections::BTreeSet;
    let edges: BTreeSet<_> = g.paths().flat_map(steps).collect();
    let mut words = BTreeSet::new();
    let mut stack = vec![(SOURCE, Vec::new())];
    while let Some((from, word)) = stack.pop() {
        for &(_, to) in edges.range((from, 0)..=(from, usize::MAX)) {
            if to == SINK {
                words.insert(word.clone());
            } else {
                let mut next = word.clone();
                next.push(g.node(to).unwrap().byte);
                stack.push((to, next));
            }
        }
    }
    words
}

#[test]
fn template_can_leave_the_graph_even_when_revision_stops() {
    let reads: [&[u8]; 4] = [b"AA", b"AB", b"BC", b"CC"];
    let g = graph(&reads);
    let words = spellings(&g);
    assert_eq!(words, reads.map(<[u8]>::to_vec).into());
    let incoming = g.consensus().unwrap();
    let supported = g.consensus_with(ConsensusMethod::Robust).unwrap();
    let estimate = bitfront::estimate_template(reads).unwrap();
    assert_eq!(estimate, b"AC");
    assert_eq!(g.estimate_template().unwrap(), estimate);
    assert!(!words.contains(&estimate));
    assert_eq!(incoming.sequence, b"BC");
    assert_eq!(supported.sequence, b"AA");
    assert_eq!(supported.walk, [1, 2]);
    assert_eq!(supported.edge_support, [2, 1, 1]);
    replay(&g, &supported);
    assert_eq!(g.consensus().unwrap(), incoming);
    assert!(g.paths().eq(graph(&reads).paths()));
}

#[test]
fn estimates_observe_bytes_multiplicity_and_order() {
    use bitfront::estimate_template;
    assert_eq!(estimate_template([""]).unwrap(), b"");
    assert_eq!(estimate_template(["", "", ""]).unwrap(), b"");
    assert_eq!(estimate_template(["", "AA"]).unwrap(), b"AA");
    assert_eq!(estimate_template(["A", "B"]).unwrap(), b"A");
    assert_eq!(estimate_template(["B", "A"]).unwrap(), b"B");
    assert_eq!(estimate_template(["A", "B", "B"]).unwrap(), b"B");
    let all: Vec<_> = (0..=255).collect();
    for read in [all.as_slice(), b"\0-\xff\n\r"] {
        assert_eq!(estimate_template([read]).unwrap(), read);
        assert_eq!(estimate_template([read, read, read]).unwrap(), read);
    }
    // Large alphabet and high depth exercise the supported baseline.
    for reads in [
        vec![all.as_slice(), &all[..254], &all],
        (0..129).map(|i| if i < 10 { b"A".as_slice() } else { b"B" }).collect(),
    ] {
        let g = graph(&reads);
        let estimate = estimate_template(&reads).unwrap();
        assert_eq!(estimate, g.consensus_with(ConsensusMethod::Robust).unwrap().sequence);
        assert_eq!(estimate, g.estimate_template().unwrap());
    }
}

#[test]
fn estimate_short_streams_match_incremental_graphs_and_preserve_evidence() {
    use bitfront::poa::TemplateReads;
    let words: [&[u8]; 7] = [b"", b"-", b"\0", b"--", b"-\0", b"\0-", b"\0\0"];
    for (m, o, e) in [(2, 5, 1), (3, 2, 1), (1, 0, 1)] {
        let mut a = Aligner::new(m, o, e).unwrap();
        for len in 1..=3 {
            for mut n in 0..words.len().pow(len) {
                let mut batch = TemplateReads::default();
                let mut reads = Vec::new();
                for _ in 0..len {
                    let word = words[n % words.len()];
                    reads.push(word);
                    batch.push(word).unwrap();
                    n /= words.len();
                }
                let mut g = Graph::from_read(reads[0]).unwrap();
                for &read in &reads[1..] {
                    g.add(&mut a, read).unwrap();
                }
                let old = g.consensus().unwrap();
                let estimate = batch.estimate(&mut a).unwrap();
                assert_eq!(g.estimate_template().unwrap(), estimate);
                if (m, o, e) == (2, 5, 1) {
                    assert_eq!(bitfront::estimate_template(&reads).unwrap(), estimate);
                }
                if reads.iter().all(|&r| r == reads[0]) {
                    assert_eq!(estimate, reads[0]);
                }
                let supported = g.consensus_with(ConsensusMethod::Robust).unwrap();
                assert_eq!(g.consensus().unwrap(), old);
                assert!(spellings(&g).contains(&supported.sequence));
                replay(&g, &supported);
                let mut copy = Graph::from_reads(&reads, &mut a).unwrap();
                assert_eq!(g.add(&mut a, b"!"), copy.add(&mut a, b"!"));
                assert_eq!(g.edges(), copy.edges());
                assert!(g.paths().eq(copy.paths()));
            }
        }
    }
}

#[test]
fn bound_estimation_before_copy_or_construction() {
    use bitfront::{estimate_template, poa::TemplateReads};
    use ConsensusError::{NoReads, RobustLimit};
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut batch = TemplateReads::default();
    assert_eq!(estimate_template(std::iter::empty::<String>()), Err(NoReads));
    assert_eq!(batch.estimate(&mut a), Err(NoReads));
    let mut priced = TemplateReads::default();
    priced.push(b"").unwrap();
    priced.push(b"AA").unwrap();
    let mut high = Aligner::new(1, usize::MAX, 1).unwrap();
    assert_eq!(priced.estimate(&mut high),
        Err(ConsensusError::Construction(bitfront::graph::Error::ScoreOverflow)));
    assert_eq!(priced.estimate(&mut a).unwrap(), b"AA");
    let long = [0; 18_433];
    assert!(matches!(batch.push(&long), Err(RobustLimit { limit: 18_432, .. })));
    batch.push(b"A").unwrap();
    assert_eq!(batch.estimate(&mut a).unwrap(), b"A");
    let mut batch = TemplateReads::default();
    for _ in 0..8 {
        batch.push(&long[..16_384]).unwrap();
    }
    assert!(matches!(batch.push(b"x"), Err(RobustLimit { limit: 131_072, .. })));
    batch.push(b"").unwrap();

    struct Endless(usize);
    impl Iterator for Endless {
        type Item = &'static str;
        fn size_hint(&self) -> (usize, Option<usize>) { (usize::MAX, None) }
        fn next(&mut self) -> Option<Self::Item> {
            self.0 += 1;
            assert!(self.0 <= 513);
            Some("")
        }
    }
    assert!(matches!(estimate_template(Endless(0)), Err(RobustLimit { limit: 512, .. })));
    assert!(matches!(estimate_template([&long[..18_432]]),
        Err(RobustLimit { limit: 300_000_000, .. })));
    let g = graph(&[b"".as_slice(); 513]);
    assert!(matches!(g.estimate_template(), Err(RobustLimit { limit: 512, .. })));
    assert_eq!(estimate_template([""; 512]).unwrap(), b"");
}

#[test]
fn construction_prices_and_batch_order_are_independent_of_selection() {
    use bitfront::poa::TemplateReads;

    let reads: [&[u8]; 3] = [b"AAC", b"ABCC", b"CABC"];
    let first = graph(&reads);
    let draft = first.estimate_template().unwrap();
    assert_eq!(draft, b"ABC");
    assert!(!spellings(&first).contains(&draft));
    let mut batch = TemplateReads::default();
    for read in reads {
        batch.push(read).unwrap();
    }
    for (m, open, extend) in [(2, 2, 1), (2, 1, 2)] {
        let mut a = Aligner::new(m, open, extend).unwrap();
        for k in [1, 2, 4, 64, 65] {
            let gap = vec![b'X'; k];
            let expected = open + k * extend;
            assert_eq!(a.score(&gap, Graph::from_read(b"").unwrap().dag()).unwrap(), expected);
            assert_eq!(a.score(b"", Graph::from_read(&gap).unwrap().dag()).unwrap(), expected);
        }
        let input = Graph::from_reads(reads, &mut a).unwrap();
        let reordered = batch.build_diverse(&mut a).unwrap();
        for g in [&input, &reordered] {
            assert!(spellings(g).contains(&draft));
            let selected = g.consensus_with(ConsensusMethod::Robust).unwrap();
            assert_eq!(selected.sequence, draft);
            assert_eq!(g.consensus().unwrap().sequence, b"ABCC");
            replay(g, &selected);
        }
        assert!(first.paths().eq(graph(&reads).paths()));
    }
}

fn independent_distance(x: &[u8], y: &[u8]) -> usize {
    let mut row: Vec<_> = (0..=y.len()).collect();
    for &a in x {
        let old = row.clone();
        row[0] += 1;
        for (j, &b) in y.iter().enumerate() {
            row[j + 1] = (old[j] + usize::from(a != b)).min(1 + old[j + 1].min(row[j]));
        }
    }
    row[y.len()]
}

fn compare_batch(reads: &[&[u8]], a: &mut Aligner) {
    use std::cmp::Reverse;
    // Stable sort on ties. Construct one read at a time with no batch API.
    let mut order: Vec<_> = reads.iter().copied().enumerate().collect();
    order.sort_by_key(|&(_, x)| (x.len(), x));
    let seed = order.remove((reads.len() - 1) / 2);
    order.sort_by_key(|&(i, x)| (Reverse(independent_distance(seed.1, x)), x, i));
    let mut simple = Graph::from_read(seed.1).unwrap();
    for &(_, x) in &order {
        simple.add(a, x).unwrap();
    }
    let mut batch = bitfront::poa::TemplateReads::default();
    for read in reads {
        batch.push(read).unwrap();
    }
    let mut g = batch.build_diverse(a).unwrap();
    assert_eq!(g.columns(), simple.columns());
    assert_eq!(g.edges(), simple.edges());
    assert!(g.dag().nodes().eq(simple.dag().nodes()));
    let mut paths = vec![Vec::new(); reads.len()];
    for (j, (i, x)) in std::iter::once(seed).chain(order).enumerate() {
        let path = simple.paths().nth(j).unwrap();
        assert_eq!(g.paths().nth(i).unwrap(), path);
        assert!(path.iter().map(|&v| g.node(v).unwrap().byte).eq(x.iter().copied()));
        assert!(g.msa().nth(i).unwrap().eq(simple.msa().nth(j).unwrap()));
        paths[i] = path.to_vec();
    }
    assert_eq!(g.consensus().unwrap(), simple.consensus().unwrap());
    replay(&g, &g.consensus_with(ConsensusMethod::Robust).unwrap());
    let _ = g.estimate_template().unwrap();
    assert!(g.paths().eq(paths.iter().map(Vec::as_slice)));
    let extra = b"\0-\xff";
    assert_eq!(g.add(a, extra).unwrap(), simple.add(a, extra).unwrap());
    assert_eq!(g.edges(), simple.edges());
    assert_eq!(g.paths().last(), simple.paths().last());
    assert!(g.paths().take(reads.len()).eq(paths.iter().map(Vec::as_slice)));
}

#[test]
fn diverse_batch_preserves_caller_rows_and_incremental_additions() {
    let words: [&[u8]; 7] = [b"", b"X", b"\xff", b"XX", b"X\xff", b"\xffX", b"\xff\xff"];
    for (m, o, e) in [(2, 5, 1), (1, 0, 1), (2, 2, 1)] {
        let mut a = Aligner::new(m, o, e).unwrap();
        for depth in 1..=if cfg!(debug_assertions) { 3 } else { 4 } {
            for mut n in 0..words.len().pow(depth) {
                let reads: Vec<_> = (0..depth).map(|_| {
                    let r = words[n % words.len()];
                    n /= words.len();
                    r
                }).collect();
                compare_batch(&reads, &mut a);
            }
        }
        compare_batch(&[b"abc", b"X", b"", b"X", b"bc", b"\0-\xff", b"\xff"], &mut a);
    }
}

#[test]
fn diverse_batch_errors_do_not_consume_the_input() {
    use bitfront::poa::{ConsensusError::*, TemplateReads};
    let mut batch = TemplateReads::default();
    let mut a = Aligner::new(2, 2, 1).unwrap();
    assert_eq!(batch.build_diverse(&mut a).unwrap_err(), NoReads);
    batch.push(b"AA").unwrap();
    batch.push(b"").unwrap();
    let mut high = Aligner::new(1, usize::MAX, 1).unwrap();
    assert_eq!(batch.build_diverse(&mut high).unwrap_err(),
               Construction(bitfront::graph::Error::ScoreOverflow));
    let g = batch.build_diverse(&mut a).unwrap();
    assert_eq!(g.paths().next().unwrap().len(), 2);
    assert!(g.paths().last().unwrap().is_empty());
    assert_eq!(g.paths().len(), 2);
    for _ in 2..512 {
        batch.push(b"").unwrap();
    }
    assert!(matches!(batch.push(b"x"), Err(RobustLimit { limit: 512, .. })));
    let g = batch.build_diverse(&mut a).unwrap();
    assert_eq!(g.paths().len(), 512);
    assert!(g.edges().iter().any(|e| e.from == SOURCE && e.to == SINK && e.support == 511));
}

#[cfg(not(target_family = "wasm"))]
#[test]
fn template_workers_reuse_a_pool_without_changing_the_answer() {
    use bitfront::poa::{TemplateEstimator, TemplateReads, ConsensusMethod::Robust};

    // Uneven groups, a duplicate and different insertion sites. Enough
    // aligned cells to use several workers during fitting.
    let base: Vec<_> = (0usize..160).map(|i| [0, 45, 128, 255][(i * i / 7 + i) % 4]).collect();
    let mut reads = Vec::new();
    for j in 0..13 {
        let mut r = base.clone();
        r.remove(9 * j);
        r[3 * j] ^= 128;
        if j % 3 != 0 {
            r.insert(5 * j, 45);
        }
        reads.push(r);
    }
    reads[12] = reads[1].clone();
    let mut batch = TemplateReads::default();
    for read in &reads {
        batch.push(read).unwrap();
    }
    let mut worker = Aligner::new(2, 2, 1).unwrap();
    let original = bitfront::estimate_template(&reads).unwrap();
    let input = batch.estimate(&mut worker).unwrap();
    let mut ordered = batch.build_diverse(&mut worker).unwrap();
    let incoming = ordered.consensus().unwrap();
    let wanted = ordered.consensus_with(Robust).unwrap();
    let draft = ordered.estimate_template().unwrap();
    replay(&ordered, &wanted);
    for n in [1usize, 3, 8, usize::MAX] {
        let pool = TemplateEstimator::with_threads(n.try_into().unwrap()).unwrap();
        assert_eq!(pool.estimate_template(&reads).unwrap(), original);
        assert_eq!(pool.estimate_batch(&batch, &mut worker).unwrap(), input);
        assert_eq!(pool.estimate_graph(&ordered).unwrap(), draft);
        assert_eq!(pool.robust(&ordered).unwrap(), wanted);
        assert_eq!(pool.estimate_template([""; 513]), bitfront::estimate_template([""; 513]));
        assert_eq!(
            pool.estimate_batch(&TemplateReads::default(), &mut worker),
            Err(ConsensusError::NoReads)
        );
        assert_eq!(pool.estimate_template(["AA", "AB", "BC", "CC"]).unwrap(), b"AC");
        assert_eq!(ordered.consensus().unwrap(), incoming);
    }
    let pool = TemplateEstimator::with_threads(3.try_into().unwrap()).unwrap();
    std::thread::scope(|scope| {
        let a = scope.spawn(|| pool.robust(&ordered));
        let b = scope.spawn(|| pool.estimate_graph(&ordered));
        assert_eq!(a.join().unwrap().unwrap(), wanted);
        assert_eq!(b.join().unwrap().unwrap(), draft);
    });
    ordered.add(&mut worker, &base).unwrap();
    assert_eq!(pool.robust(&ordered), ordered.consensus_with(Robust));
    assert_eq!(pool.estimate_graph(&ordered), ordered.estimate_template());

    let many = Graph::from_reads([""; 513], &mut worker).unwrap();
    assert_eq!(pool.robust(&many), many.consensus_with(Robust));
    assert_eq!(pool.estimate_graph(&many), many.estimate_template());
}

#[test]
fn unanimous_reads_still_pay_the_final_row_budget() {
    use bitfront::poa::{ConsensusMethod::Robust, TemplateEstimator};
    let serial = TemplateEstimator::default();
    #[cfg(not(target_family = "wasm"))]
    let pool = TemplateEstimator::with_threads(2.try_into().unwrap()).unwrap();

    // Both graphs fit the incoming check. Only the first also fits
    // vertices * (longest + 5) with the final draft.
    for n in [17_318, 17_319] {
        let read = vec![0x80; n];
        let g = graph(&[&read, &read]);
        assert_eq!(g.dag().nodes().len(), n);
        let incoming = g.consensus().unwrap();
        let expected = if n == 17_318 {
            Ok(incoming)
        } else {
            Err(ConsensusError::RobustLimit {
                resource: "vertex × row pairs",
                limit: 300_000_000,
            })
        };
        assert_eq!(g.consensus_with(Robust), expected);
        #[cfg(not(target_family = "wasm"))]
        assert_eq!(pool.robust(&g), expected);
        let word = expected.map(|answer| answer.sequence);
        assert_eq!(serial.estimate_graph(&g), word);
        #[cfg(not(target_family = "wasm"))]
        assert_eq!(pool.estimate_graph(&g), word);
    }
}
