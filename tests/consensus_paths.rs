//! Two literal columns give a small, independently enumerable language.
//! Under these penalties the two pairs cost at most four. Returning to
//! the diagonal after a gap costs at least twelve. Consequently the IDs
//! are assigned by first occurrence of each (column, byte), and the
//! middle edge of every supported walk was supplied by a whole read.
use bitfront::{
    graph::Aligner,
    poa::{Consensus, ConsensusMethod::Robust, Graph},
};
use std::{cmp::Reverse, collections::BTreeMap};

type Word = [u8; 2];

fn distance(a: Word, b: Word) -> usize {
    // A single edit between words of length two must be a substitution.
    usize::from(a[0] != b[0]) + usize::from(a[1] != b[1])
}

#[derive(Default)]
struct Coverage {
    streams: usize,
    outside: usize,
    support_changes: usize,
    tied: usize,
    unique: usize,
}

fn check(reads: &[Word], totals: &mut Coverage) {
    let mut slots = BTreeMap::new();
    let mut paths = BTreeMap::new();
    let mut counts = [BTreeMap::new(), BTreeMap::new()];
    let mut pairs = BTreeMap::new();
    for &word in reads {
        let mut ids = [0; 2];
        for i in 0..2 {
            let next = slots.len() + 1;
            ids[i] = *slots.entry((i, word[i])).or_insert(next);
            *counts[i].entry(word[i]).or_insert(0usize) += 1;
        }
        paths.insert(word, ids);
        *pairs.entry(word).or_insert(0usize) += 1;
    }
    let votes = |w: Word| [counts[0][&w[0]], pairs[&w], counts[1][&w[1]]];
    let sum = |w| votes(w).iter().sum::<usize>();
    let evidence = |w: Word| Consensus {
        sequence: w.to_vec(),
        walk: paths[&w].to_vec(),
        edge_support: votes(w).to_vec(),
        total_support: sum(w) as u128,
    };

    // Select one observed pair per final byte before comparing those
    // survivors at the sink. A frequent pair can beat a heavier prefix.
    let parent = |last| {
        paths.keys().copied().filter(|w| w[1] == last).max_by_key(|&w| {
            let [a, b, _] = votes(w);
            (b, a, Reverse(paths[&w][0]))
        }).unwrap()
    };
    let old = counts[1].keys().copied().map(parent).max_by_key(|&w| {
        let [a, b, c] = votes(w);
        (c, a + b, Reverse(paths[&w][1]))
    }).unwrap();
    // Positional disagreement equals global edit distance here, so a
    // column plurality passes the loss check. No equal-length fit or
    // context join is long enough. A held prior can differ from this word.
    let draft = [0, 1].map(|i| {
        *counts[i].keys().max_by_key(|&&b| (counts[i][&b], b == old[i], Reverse(b))).unwrap()
    });
    let price = |w| distance(draft, w);
    let reversed = |w: Word| [paths[&w][1], paths[&w][0]];
    let base = *paths.keys().min_by_key(|&&w| (price(w), reversed(w))).unwrap();
    let mut winner = base;
    totals.streams += 1;
    if !paths.contains_key(&draft) {
        totals.outside += 1;
        // A plurality byte occurs in some read. All nearest scripts
        // cost exactly one and consist of two pairs. With this depth,
        // even the eightfold low-error test fails. The three constant
        // edge penalties cancel, leaving raw support then reversed IDs.
        let loss = |w| reads.iter().map(|&x| distance(w, x)).sum::<usize>();
        assert_eq!(price(base), 1);
        assert!(8 * loss(base) > 2 * reads.len());
        let mut nearest: Vec<_> = paths.keys().copied().filter(|&w| price(w) == 1).collect();
        nearest.sort_by_key(|&w| (Reverse(sum(w)), reversed(w)));
        winner = nearest[0];
        totals.support_changes += usize::from(winner != base);
        if nearest.iter().skip(1).any(|&w| sum(w) == sum(winner)) {
            totals.tied += 1;
        } else {
            totals.unique += 1;
        }
        // The only remaining veto would require the incoming walk
        // to lose to the base on at least four fifths of the reads.
        let losses = reads.iter().filter(|&&r| distance(winner, r) > distance(base, r)).count();
        assert!(winner != old || loss(winner) <= loss(base) || 5 * losses < 4 * reads.len());
    }
    let g = Graph::from_reads(reads, &mut Aligner::new(2, 5, 1).unwrap()).unwrap();
    assert_eq!(g.consensus().unwrap(), evidence(old), "{reads:?}");
    assert_eq!(g.estimate_template().unwrap(), draft, "{reads:?}");
    assert_eq!(g.consensus_with(Robust).unwrap(), evidence(winner), "{reads:?}");
    assert_eq!(g.dag().nodes().len(), slots.len());
    assert_eq!(g.edges().len(), slots.len() + paths.len());
    assert!(g.paths().eq(reads.iter().map(|w| paths[w].as_slice())));
    for &word in paths.keys() {
        assert_eq!(g.consensus_from_walk(&paths[&word]).unwrap(), evidence(word));
    }
}

#[test]
fn plurality_projection_and_supported_ties_from_two_columns() {
    let words = *b"ACG";
    let pairs: Vec<Word> = words.into_iter().flat_map(|a| words.map(|b| [a, b])).collect();
    fn visit(pairs: &[Word], prefix: &mut Vec<Word>, n: usize, sorted: bool, totals: &mut Coverage) {
        if prefix.len() == n {
            check(prefix, totals);
            return;
        }
        for (i, &next) in pairs.iter().enumerate() {
            prefix.push(next);
            visit(if sorted { &pairs[i..] } else { pairs }, prefix, n, sorted, totals);
            prefix.pop();
        }
    }
    let mut t = Coverage::default();
    // All orders through four reads, one sorted order of each
    // multiset through seven. This includes repeated observations.
    for n in 1..=7 {
        visit(&pairs, &mut Vec::new(), n, n > 4, &mut t);
    }
    assert_eq!((t.streams, t.outside, t.support_changes, t.tied, t.unique), (18105, 360, 75, 324, 36));
}

fn graph(reads: &[&str]) -> Graph {
    Graph::from_reads(reads, &mut Aligner::new(2, 5, 1).unwrap()).unwrap()
}

#[test]
fn an_exact_supported_draft_can_be_replaced() {
    let reads = ["ACCCCC", "ACCCT", "ACCCCT", "ACCCT", "ACCCT"];
    let g = graph(&reads);
    let actual = g.consensus_with(Robust).unwrap();
    let truth = g.consensus_from_walk(g.paths().nth(2).unwrap()).unwrap();
    assert_eq!(truth.sequence, b"ACCCCT");
    assert_eq!(truth.sequence, g.estimate_template().unwrap());
    assert_eq!(truth.total_support, 27);
    // Against these observations the short word has total edit loss
    // 2 + 0 + 1 + 0 + 0. The supplied truth has 1 + 1 + 0 + 1 + 1.
    assert_eq!(actual, g.consensus().unwrap());
    assert_eq!(actual.sequence, b"ACCCT");
    assert_eq!(actual.edge_support, [5, 3, 5, 5, 4, 4]);
    assert_eq!(actual.total_support, 26);
}

#[test]
fn repeated_words_can_split_across_distinct_paths() {
    let g = graph(&["A", "AC", "AA", "AA", "AAC", "AA", "AA"]);
    let ids = g.paths().collect::<Vec<_>>();
    assert_eq!(ids[2], [1, 3]);
    assert_eq!(ids[3], ids[2]);
    assert_eq!(ids[5], [4, 1]);
    assert_eq!(ids[6], ids[5]);
    assert_eq!(g.consensus().unwrap().walk, [1]);
    assert_eq!(g.consensus_with(Robust).unwrap().walk, [1]);
    // A strict majority for exactly one walk does force Incoming.
    let g = graph(&["AA", "AA", "AAA"]);
    assert_eq!(g.consensus().unwrap().walk, [1, 2]);
}

#[test]
fn order_recombination_and_loss_are_distinct() {
    for (reads, want) in [(["A", "C"], b"A"), (["C", "A"], b"C")] {
        let g = graph(&reads);
        assert_eq!(g.consensus().unwrap().sequence, want);
        assert_eq!(g.consensus_with(Robust).unwrap().sequence, want);
    }
    let g = graph(&["", "A", "AA"]);
    // The supported A costs 1 + 0 + 1. AA costs 2 + 1 + 0.
    assert_eq!(g.consensus_from_walk(g.paths().nth(1).unwrap()).unwrap().sequence, b"A");
    assert_eq!(g.consensus().unwrap().sequence, b"AA");
    assert_eq!(g.consensus_with(Robust).unwrap().sequence, b"AA");
    let g = graph(&["AA", "CAC"]);
    assert_eq!(g.consensus().unwrap().sequence, b"CAA");
    let g = graph(&["AA", "CAC", ""]);
    let novel = g.consensus_with(Robust).unwrap();
    assert_eq!(novel.sequence, b"CAA");
    assert_eq!(novel, g.consensus_from_walk(&novel.walk).unwrap());
    assert!(g.paths().all(|p| p != novel.walk));
}
