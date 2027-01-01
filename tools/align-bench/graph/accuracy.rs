//! One synthetic template, two read orders, one graph per order.
//! Keep labels on the evaluation side of the call to select().
#![forbid(unsafe_code)]

#[allow(dead_code)]
mod cases;
#[allow(dead_code)]
mod oracle;

use bitfront::{
    graph::{Aligner, SINK, SOURCE},
    poa::{Consensus, ConsensusMethod, ConsensusWeights, Graph},
};
use cases::{Input, Rng};
use oracle::{Fees, Mode, Reference};
use std::collections::BTreeMap;

const MODELS: &[(&str, &str)] = &[
    ("clean", "exact"),
    ("mixed", "mix1000"),
    ("substitutions", "sub1200"),
    ("runs", "runs40"),
    ("tandem", "mix1000"),
    ("insert", "ins12"),
    ("delete", "del12"),
];

fn template(rng: &mut Rng, model: &str, n: usize) -> Vec<u8> {
    let mut word = Vec::with_capacity(n);
    while word.len() < n {
        let b = b"ACGT"[rng.below(4)];
        let count = if model == "runs" { 3 + rng.below(10) } else { 1 };
        word.extend(std::iter::repeat_n(b, count.min(n - word.len())));
    }
    if model == "tandem" {
        for i in n / 4 + 3..3 * n / 4 {
            word[i] = word[i - 3];
        }
    }
    word
}

fn select(g: &Graph) -> [(&'static str, Consensus); 6] {
    // A whole-read control. Keep the first minimizer, including duplicate reads.
    let reads: Vec<Vec<u8>> = g
        .paths()
        .map(|p| p.iter().map(|&v| g.node(v).unwrap().byte).collect())
        .collect();
    let mut sum = vec![0; reads.len()];
    for i in 0..reads.len() {
        for j in 0..i {
            let d = bitfront::distance(&reads[i], &reads[j]).unwrap();
            sum[i] += d;
            sum[j] += d;
        }
    }
    let best = (0..reads.len()).min_by_key(|&i| sum[i]).unwrap();
    let prices = ConsensusWeights {
        edge_weight: 2,
        node_weight: -1,
        min_edge_support: 0,
    };
    [
        ("incoming", g.consensus().unwrap()),
        ("robust", g.consensus_with(ConsensusMethod::Robust).unwrap()),
        (
            "heaviest_path",
            g.consensus_with(ConsensusMethod::HeaviestPath).unwrap(),
        ),
        ("weighted", g.consensus_with(ConsensusMethod::Weighted(prices)).unwrap()),
        ("squared", g.consensus_by(|e| Some((e.support as i128).pow(2))).unwrap()),
        ("medoid", g.consensus_from_walk(g.paths().nth(best).unwrap()).unwrap()),
    ]
}

#[derive(Clone, Copy, Default)]
struct Edits {
    added: usize,
    dropped: usize,
    replaced: usize,
}

impl Edits {
    fn total(self) -> usize {
        self.added + self.dropped + self.replaced
    }
}

// From template to answer. On ties prefer a pair, then deletion, then insertion.
fn edits(template: &[u8], answer: &[u8]) -> Edits {
    let mut row: Vec<_> = (0..=answer.len())
        .map(|added| Edits { added, ..Edits::default() })
        .collect();
    for &x in template {
        let mut diag = row[0];
        row[0].dropped += 1;
        for (j, &y) in answer.iter().enumerate() {
            let old = row[j + 1];
            let pair = Edits { replaced: diag.replaced + usize::from(x != y), ..diag };
            let drop = Edits { dropped: old.dropped + 1, ..old };
            let add = Edits { added: row[j].added + 1, ..row[j] };
            row[j + 1] = [pair, drop, add].into_iter().min_by_key(|e| e.total()).unwrap();
            diag = old;
        }
    }
    row[answer.len()]
}

fn evaluate(case: &str, reads: &[Vec<u8>], truth: &[u8]) {
    let g = Graph::from_reads(reads, &mut Aligner::new(2, 5, 1).unwrap()).unwrap();
    let answers = select(&g);
    let mut counts = BTreeMap::new();
    assert_eq!(reads.len(), g.paths().len());
    for (read, path) in reads.iter().zip(g.paths()) {
        let text = path.iter().map(|&v| g.node(v).unwrap().byte);
        assert!(text.eq(read.iter().copied()));
        let mut u = SOURCE;
        for &v in path.iter().chain([&SINK]) {
            *counts.entry((u, v)).or_insert(0usize) += 1;
            u = v;
        }
    }

    // Order the reconstructed topology independently, then price a complete
    // walk with unit costs. Its edits are unavoidable on this graph.
    let input = Input {
        nodes: g.dag().nodes().collect(),
        edges: counts.keys().copied().collect(),
    };
    let reference = Reference::new(&input);
    let fees = Fees {
        mismatch: 1,
        gaps: &[(0, 1)],
    };
    let hit = reference.solve(truth, Mode::Global, &fees);
    reference.replay(truth, Mode::Global, &fees, &hit).unwrap();
    let floor = hit.score as usize;
    assert_eq!(floor, Aligner::new(1, 0, 1).unwrap().score(truth, g.dag()).unwrap());
    let baseline = edits(truth, &answers[0].1.sequence).total();
    let unanimous = reads.iter().all(|r| r == truth);
    for (method, answer) in answers {
        let Consensus {
            walk,
            sequence,
            edge_support,
            total_support,
        } = &answer;
        assert!(
            walk.iter()
                .map(|&v| g.node(v).unwrap().byte)
                .eq(sequence.iter().copied())
        );
        let steps = [SOURCE].iter().chain(walk).zip(walk.iter().chain([&SINK]));
        assert!(steps.map(|(&u, &v)| counts[&(u, v)]).eq(edge_support.iter().copied()));
        assert_eq!(*total_support, edge_support.iter().map(|&x| x as u128).sum::<u128>());
        let changes = edits(truth, sequence);
        let error = changes.total();
        assert_eq!(truth.len() + changes.added, sequence.len() + changes.dropped);
        assert_eq!(error, bitfront::distance(truth, sequence).unwrap());
        assert!(error >= floor);
        if unanimous {
            assert_eq!(error, 0);
        }
        let excess = error - floor;
        let delta = error as isize - baseline as isize;
        let bias = sequence.len() as isize - truth.len() as isize;
        let Edits { added, dropped, replaced } = changes;
        println!("{case}\t{method}\t{floor}\t{error}\t{excess}\t{delta}\t{bias}\t{added}\t{dropped}\t{replaced}");
    }
}

fn main() {
    let mut args = std::env::args().skip(1);
    let seed = args.next().unwrap().parse::<u32>().unwrap();
    let replicates = args.next().unwrap().parse::<u16>().unwrap();
    for &(model, noise) in MODELS {
        for n in [64, 192] {
            for depth in [4, 12] {
                for rep in 0..replicates {
                    let case = format!("{model}\t{n}\t{depth}\t{rep}");
                    let mut rng = Rng::new(u64::from(seed), &case);
                    let mut truth = template(&mut rng, model, n);
                    let mut reads: Vec<_> = (0..depth)
                        .map(|_| cases::query(truth.clone(), noise, rng.below(1 << 31) as u64))
                        .collect();
                    if model == "mixed" {
                        // Relabel after mutation to exercise arbitrary byte values.
                        for word in reads.iter_mut().chain([&mut truth]) {
                            for b in word {
                                *b = match *b {
                                    b'A' => 0,
                                    b'C' => b'-',
                                    b'G' => 128,
                                    b'T' => 255,
                                    _ => unreachable!(),
                                };
                            }
                        }
                    }
                    evaluate(&format!("{case}\toriginal"), &reads, &truth);
                    for i in (1..depth).rev() {
                        reads.swap(i, rng.below(i + 1));
                    }
                    evaluate(&format!("{case}\tshuffle"), &reads, &truth);
                }
            }
        }
    }
}
