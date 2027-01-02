use super::*;
use crate::graph::{Aligner, Placement, SINK, SOURCE, strip::attempt, tests::oracle::Input};

#[test]
fn every_edge_spanning_word_and_its_multiplicity() {
    // Pad each tiny graph on both sides so an eight-byte word can
    // start or end inside any branch. Enumerate distinct ID sequences
    // independently of the scan. Unique labels identify the sequences.
    let mut graphs = 0;
    for n in 0..=4 {
        crate::graph::tests::exhaustive::ordered(n, |g| {
            let Some(paths) = g.paths() else { return };
            let labels = (0..n + 16).map(|i| (i * 137) as u8).collect::<Vec<_>>();
            let mut graph = Input::new(&labels, &[]);
            graph.edges.extend((0..8).map(|v| (v, v + 1)));
            graph.edges.extend(g.edges.iter().map(|&(u, v)| (u + 8, if v == SINK { n + 9 } else { v + 8 })));
            graph.edges.extend((n + 9..n + 16).map(|v| (v, v + 1)));
            graph.edges.push((n + 16, SINK));
            let mut dag = Dag::new(&graph.nodes, &graph.edges).unwrap();
            if graphs % 2 == 1 { dag.reverse_incoming(); }
            let mut rank = vec![0; dag.width()];
            for v in 1..dag.width() { rank[dag.id(v)] = v; }
            let mut sequences = Vec::<[usize; 8]>::new();
            let mut shortest = usize::MAX;
            for path in paths {
                let ids = (1..=8).chain(path.ids.iter().map(|v| v + 8)).chain(n + 9..=n + 16).collect::<Vec<_>>();
                shortest = shortest.min(ids.len());
                for window in ids.windows(8) { sequences.push(window.try_into().unwrap()); }
            }
            sequences.sort_unstable();
            sequences.dedup();
            sequences.push(sequences[0]);
            let mut query = Vec::new();
            let mut want = Vec::new();
            for ids in &sequences {
                query.push(255);
                query.extend(ids.iter().map(|&v| labels[v - 1]));
                want.push(query.len() + labels.len() - rank[ids[7]]);
            }
            let mut words = Words::new(dag.width()).unwrap();
            // Exercise even graphs that would hit the work cap.
            words.work = usize::MAX;
            assert_eq!(words.index(&query), sequences.len());
            assert_eq!(words.scan(&dag), Some(shortest));
            want.sort_unstable();
            words.hits.sort_unstable();
            assert_eq!(words.hits, want);
            graphs += 1;
        });
    }
    assert_eq!(graphs, 3481);
}

#[test]
fn collisions_repeats_and_truncation() {
    let mut seen = [None; BUCKETS];
    let (x, y) = (0..=BUCKETS as u64).find_map(|y| seen[bucket(y)].replace(y).map(|x| (x, y))).unwrap();
    let mut words = Words::new(100).unwrap();
    let mut query = Vec::new();
    for key in [x, y, x] {
        query.push(0);
        query.extend(key.to_be_bytes());
    }
    assert_eq!(words.index(&query), 3);
    assert_eq!(words.record(x, 100), Some(()));
    assert_eq!(words.hits, [127, 109]);
    assert_eq!(words.bounds(2, 18), Some((109, 127)));
    assert_eq!(words.bounds(2, 17), None);
    words.hits.resize(HITS - 1, 0);
    assert_eq!(words.record(x, 0), None);
    words.work = 0;
    assert_eq!(words.record(y, 0), None);
    let mut graph = Input::chain(&[0; SLOTS + 2]);
    graph.edges.push((1, SLOTS + 2));
    let dag = Dag::new(&graph.nodes, &graph.edges).unwrap();
    assert_eq!(Words::new(dag.width()).unwrap().scan(&dag), None);
}

// Check admission, the byte trial by itself and the full automatic
// result. The reference reads every rank and uses different seams.
fn compare(dag: &Dag, query: &[u8], admitted: bool) -> Placement {
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let prices = a.core.prices;
    let want = prices.place(Ends::Infix, query, dag, usize::MAX, &mut Vec::new(), 17).unwrap().unwrap();
    let cost = want.alignment.score;
    let req = Request { prices, ends: Ends::Infix, query, dag, cutoff: cost };
    let plan = trial(req, None);
    assert_eq!(plan.is_some(), admitted);
    let group = WordGroup::new(dag, 8).unwrap();
    let shared = trial(req, Some(&group));
    assert_eq!(shared.is_some(), admitted);
    if let Some(plan) = plan {
        let indexed = shared.unwrap();
        assert_eq!(indexed.limit, plan.limit);
        for i in 1..=query.len() {
            assert_eq!(indexed.mask.unwrap().span(i, i), plan.mask.unwrap().span(i, i));
        }
        let mut cache = Vec::new();
        for path in [None, Some(cost)] {
            let hit = attempt::<u8, 1, 3>(req, path, plan, &mut cache).unwrap();
            assert_eq!(hit.as_ref().map(|a| a.score), (cost <= plan.limit).then_some(cost));
            assert_eq!(hit.as_ref().and_then(|a| a.hit.as_ref()), path.filter(|_| cost <= plan.limit).map(|_| &want));
        }
    }
    for k in [cost.saturating_sub(1), cost, cost + 1] {
        assert_eq!(a.score_infix_at_most(query, dag, k), Ok((cost <= k).then_some(cost)));
        assert_eq!(a.align_infix_at_most(query, dag, k).unwrap().as_ref(), (cost <= k).then_some(&want));
    }
    want
}

fn letters() -> Vec<u8> { (0..198).map(|i| (i * 37 % 251) as u8).collect() }

#[test]
fn every_cut_of_a_cheap_script_survives_both_lookups() {
    // An explicit walk of 198 bytes, starting inside the chain. A
    // 16-rank jump and an early stop both need the oldest ring slot.
    let walk = letters();
    let mut text = vec![253; 1024];
    text[299..372].copy_from_slice(&walk[..73]);
    text[387..512].copy_from_slice(&walk[73..]);
    let mut input = Input::chain(&text);
    input.edges.extend([(372, 388), (1009, SINK)]);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    assert_eq!(dag.reach(), 16);
    let group = WordGroup::new(&dag, 8).unwrap();
    let prices = Aligner::new(2, 1, 1).unwrap().core.prices;
    let mut scripts = 0;
    for (insert, delete) in [(1, 0), (0, 1), (6, 0), (0, 6), (5, 6)] {
        for cut in 0..=walk.len() - delete {
            // Place an insertion, deletion or both at every cut,
            // including inside a word and just across a strip seam.
            let q = [&walk[..cut], &vec![255; insert], &walk[cut + delete..]].concat();
            let req = Request { dag: &dag, query: &q, prices, ends: Ends::Infix, cutoff: 0 };
            for shared in [None, Some(&group)] {
                let trial = trial(req, shared).unwrap();
                assert!(insert + delete + 2 <= trial.limit);
                let mask = trial.mask.unwrap();
                let keep = |i: usize, used: usize| {
                    let rank = 299 + used + if used > 73 { 15 } else { 0 };
                    assert!(i == 0 || mask.span(i, i).contains(&rank));
                };
                for i in 0..=cut { keep(i, i); }
                for j in 1..=insert { keep(cut + j, cut); }
                for j in 1..=delete { keep(cut + insert, cut + j); }
                for j in cut + delete + 1..=walk.len() { keep(j + insert - delete, j); }
            }
            scripts += 1;
        }
    }
    assert_eq!(scripts, 982);
}

#[test]
fn the_shared_scan_belongs_to_one_snapshot() {
    let graph = Input::chain(&[0; 800]);
    let a = Dag::new(&graph.nodes, &graph.edges).unwrap();
    let b = Dag::new(&graph.nodes, &graph.edges).unwrap();
    assert!(WordGroup::new(&a, 7).is_none());
    let group = WordGroup::new(&a, 8).unwrap();
    assert!(group.index(&b).is_none());
    let index = group.index(&a).unwrap();
    assert!(std::ptr::eq(index, group.index(&a).unwrap()));
    assert!(group.index(&b).is_none());
    let mut calls = Words::new(a.width()).unwrap();
    let blocks = calls.index(&[0; 192]);
    assert!(index.lookup(&mut calls, blocks).is_none());
    assert_eq!(calls.hits.len(), HITS);
}

#[test]
fn every_matching_word_can_cross_a_join() {
    let q = letters();
    let mut text = vec![252; 300];
    text[10..18].copy_from_slice(&q[1..9]);
    let mut skips = Vec::new();
    for b in q.chunks_exact(BLOCK) {
        text.extend_from_slice(&b[..4]);
        skips.push((text.len(), text.len() + 2));
        text.push(253);
        text.extend_from_slice(&b[4..]);
    }
    text.resize(1200, 252);
    let mut graph = Input::chain(&text);
    graph.edges.extend(skips);
    let mut dag = Dag::new(&graph.nodes, &graph.edges).unwrap();
    for _ in 0..2 {
        let hit = compare(&dag, &q, true);
        assert_eq!((hit.start, hit.end, hit.alignment.score), (300, 520, 0));
        dag.reverse_incoming();
    }
}

#[test]
fn continuing_gap_at_the_price_limit_and_restarting_above_it() {
    // An insertion crosses both a block boundary and a strip seam.
    // Every 255 costs a gap byte or a mismatch. The trial limit is 33.
    let text = letters();
    let mut graph = vec![252; 301];
    graph.extend_from_slice(&text);
    graph.resize(950, 253);
    let input = Input::chain(&graph);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    for n in [27, 28, 29] {
        let q = [&text[..45], &vec![255; n], &text[45..198 - n]].concat();
        let got = compare(&dag, &q, true);
        assert_eq!(got.alignment.score, n + 5);
    }
}

#[test]
fn exactly_enough_blocks_and_admission_edges() {
    let mut q = letters();
    let mut text = vec![254; 800];
    text[..q.len()].copy_from_slice(&q);
    let graph = Input::chain(&text);
    let dag = Dag::new(&graph.nodes, &graph.edges).unwrap();
    for block in q.chunks_exact_mut(BLOCK).take(16) { block[1] = 255; }
    // Six intact words suffice at 33. No other copy supplies support.
    assert_eq!(compare(&dag, &q, true).alignment.score, 32);
    let mut words = Words::new(dag.width()).unwrap();
    assert_eq!(words.index(&q), 22);
    assert_eq!(words.scan(&dag), Some(800));
    assert_eq!(words.hits.len(), 6);
    let request = |mismatch, open, extend| Request {
        prices: Aligner::new(mismatch, open, extend).unwrap().core.prices,
        ends: Ends::Infix, query: &q, dag: &dag, cutoff: 0,
    };
    for req in [request(1, 5, 1), request(2, 0, 1), request(2, 5, 17), request(usize::MAX, 5, 1)] {
        assert!(trial(req, None).is_none());
    }
    let req = request(2, 5, 1);
    assert_eq!(trial(req, None).unwrap().limit, 33);
    assert!(trial(Request { query: &q[..191], ..req }, None).is_none());
    q[16 * BLOCK + 1] = 255;
    assert_eq!(compare(&dag, &q, false).alignment.score, 34);

    // The last three blocks can have no hit even for a cheap query.
    // Declining a trial must still yield the complete placement.
    let mut tail = letters();
    for block in tail.chunks_exact_mut(BLOCK).rev().take(3) { block[1] = 255; }
    assert_eq!(compare(&dag, &tail, false).alignment.score, 6);
}

#[test]
fn preferred_free_cuts_inside_one_band_and_after_declining_it() {
    let q = letters();
    for second in [381, 1202] {
        let mut text = vec![252; 1400];
        text[..q.len()].copy_from_slice(&q);
        text[second..second + q.len()].copy_from_slice(&q);
        // Smaller stable IDs belong to the later perfect copy.
        let id = |v| if v == SOURCE || v == SINK { v } else { 5000 - v };
        let input = Input::chain(&text);
        let nodes = input.nodes.iter().map(|&(v, b)| (id(v), b)).collect::<Vec<_>>();
        let edges = input.edges.iter().map(|&(u, v)| (id(u), id(v))).collect::<Vec<_>>();
        let dag = Dag::new(&nodes, &edges).unwrap();
        let hit = compare(&dag, &q, second == 381);
        assert_eq!((hit.start, hit.end, hit.alignment.score), (id(second), id(second + q.len()), 0));
    }
    let graph = Input::chain(&[0; 800]);
    let dag = Dag::new(&graph.nodes, &graph.edges).unwrap();
    assert_eq!(compare(&dag, &[0; 192], false).alignment.score, 0);
    assert!(compare(&dag, &q, false).alignment.score > 0);
}
