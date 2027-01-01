//! Two orders of each synthetic read set. Build each construction once per order.
//! Keep labels on the evaluation side of the call to select().
#![forbid(unsafe_code)]

#[allow(dead_code)]
mod cases;
#[allow(dead_code)]
mod oracle;

use bitfront::{
    graph::{Aligner, SINK, SOURCE},
    poa::{Consensus, ConsensusMethod, ConsensusWeights, Graph, TemplateReads},
};
use cases::{Input, Rng};
use oracle::{Fees, Mode, Reference};
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufWriter, Write},
};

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

// The first row also supplies the unmodified cases.tsv and summary.tsv.
const SETTINGS: [(&str, [usize; 3]); 7] = [
    ("input", [2, 5, 1]),
    ("input", [3, 2, 1]),
    ("input", [1, 0, 1]),
    ("input", [2, 2, 1]),
    ("input", [2, 1, 2]),
    ("diverse", [2, 5, 1]),
    ("diverse", [2, 2, 1]),
];

fn build(builder: &str, reads: &[Vec<u8>], worker: &mut Aligner) -> Graph {
    match builder {
        "input" => Graph::from_reads(reads, worker).unwrap(),
        "diverse" => {
            let mut batch = TemplateReads::default();
            for read in reads {
                batch.push(read).unwrap();
            }
            batch.build_diverse(worker).unwrap()
        }
        _ => unreachable!(),
    }
}

type Support = BTreeMap<(usize, usize), usize>;

// Rebuild the edges and check the association of paths and MSA rows with
// the original observations, including copies that use the same nodes.
fn inspect(g: &Graph, reads: &[Vec<u8>]) -> (Support, Reference) {
    let mut counts = Support::new();
    let mut visits = BTreeMap::new();
    assert_eq!(reads.len(), g.paths().len());
    assert_eq!(reads.len(), g.msa().len());
    for ((read, path), row) in reads.iter().zip(g.paths()).zip(g.msa()) {
        assert_eq!(row.len(), g.columns().len());
        let mut spelled = Vec::new();
        let mut ids = path.iter();
        let mut u = SOURCE;
        for (&column, cell) in g.columns().iter().zip(row) {
            if let Some(byte) = cell {
                let &v = ids.next().unwrap();
                let node = g.node(v).unwrap();
                assert_eq!((node.byte, node.column), (byte, column));
                *visits.entry(v).or_insert(0) += 1;
                *counts.entry((u, v)).or_default() += 1;
                spelled.push(byte);
                u = v;
            }
        }
        assert!(ids.next().is_none());
        assert_eq!(&spelled, read);
        *counts.entry((u, SINK)).or_default() += 1;
    }
    assert_eq!(visits.len(), g.dag().nodes().len());
    for (id, byte) in g.dag().nodes() {
        let node = g.node(id).unwrap();
        assert_eq!((node.byte, node.support), (byte, visits[&id]));
    }
    let edges: Support = g
        .edges()
        .iter()
        .map(|e| ((e.from, e.to), e.support))
        .collect();
    assert_eq!(g.edges().len(), counts.len());
    assert_eq!(edges, counts);
    let mut dag_edges: Vec<_> = g.dag().edges().collect();
    dag_edges.sort_unstable();
    assert!(dag_edges.iter().eq(counts.keys()));
    let input = Input {
        nodes: g.dag().nodes().collect(),
        edges: dag_edges,
    };
    (counts, Reference::new(&input))
}

fn replay(g: &Graph, counts: &Support, answer: &Consensus) {
    let Consensus {
        walk,
        sequence,
        edge_support,
        total_support,
    } = answer;
    let text = walk.iter().map(|&v| g.node(v).unwrap().byte);
    assert!(text.eq(sequence.iter().copied()));
    let steps = [SOURCE].iter().chain(walk).zip(walk.iter().chain([&SINK]));
    assert!(
        steps
            .map(|(&u, &v)| counts[&(u, v)])
            .eq(edge_support.iter().copied())
    );
    assert_eq!(
        *total_support,
        edge_support.iter().map(|&x| x as u128).sum::<u128>()
    );
}

// The same independent minimum prices a labelled template and an
// unrestricted estimate. A zero distance means the graph can spell it.
fn minimum(g: &Graph, reference: &Reference, word: &[u8]) -> usize {
    let fees = Fees {
        mismatch: 1,
        gaps: &[(0, 1)],
    };
    let hit = reference.solve(word, Mode::Global, &fees);
    reference.replay(word, Mode::Global, &fees, &hit).unwrap();
    let floor = hit.score as usize;
    assert_eq!(
        floor,
        Aligner::new(1, 0, 1).unwrap().score(word, g.dag()).unwrap()
    );
    floor
}

fn tiny() {
    let words: [&[u8]; 7] = [b"", b"A", b"B", b"AA", b"AB", b"BA", b"BB"];
    for (builder, [m, o, e]) in SETTINGS {
        let mut worker = Aligner::new(m, o, e).unwrap();
        for i in 0..words.len().pow(3) {
            let reads: Vec<_> = [i, i / 7, i / 49].map(|n| words[n % 7].to_vec()).into();
            let g = build(builder, &reads, &mut worker);
            let (counts, reference) = inspect(&g, &reads);
            let mut stack = vec![(SOURCE, Vec::new())];
            let mut paths = Vec::new();
            while let Some((u, word)) = stack.pop() {
                for &(from, v) in counts.keys() {
                    if from != u {
                        continue;
                    }
                    let mut next = word.clone();
                    if v == SINK {
                        paths.push(next);
                    } else {
                        next.push(g.node(v).unwrap().byte);
                        stack.push((v, next));
                    }
                }
            }
            let draft = g.estimate_template().unwrap();
            for target in words.into_iter().chain([draft.as_slice()]) {
                let best = paths
                    .iter()
                    .map(|x| edits(target, x).total())
                    .min()
                    .unwrap();
                assert_eq!(minimum(&g, &reference, target), best);
            }
        }
    }
}

fn evaluate(case: &str, reads: &[Vec<u8>], truth: &[u8], mut detail: Option<&mut BufWriter<File>>) {
    let mut control = BTreeMap::new();
    for (builder, [m, o, e]) in SETTINGS {
        let prices = [m, o, e];
        let g = build(builder, reads, &mut Aligner::new(m, o, e).unwrap());
        let answers = select(&g);
        let draft = detail.as_ref().map(|_| g.estimate_template().unwrap());
        let (counts, reference) = inspect(&g, reads);
        for (_, answer) in &answers {
            replay(&g, &counts, answer);
        }
        let floor = minimum(&g, &reference, truth);
        let incoming = edits(truth, &answers[0].1.sequence).total();
        let unanimous = reads.iter().all(|r| r == truth);
        let supported = answers
            .iter()
            .map(|(name, c)| (*name, c.sequence.as_slice(), 0));
        let estimate = draft
            .as_deref()
            .map(|x| ("estimate", x, minimum(&g, &reference, x)));
        for (method, sequence, nearest) in supported.chain(estimate) {
            let changes = edits(truth, sequence);
            let error = changes.total();
            assert_eq!(
                truth.len() + changes.added,
                sequence.len() + changes.dropped
            );
            assert_eq!(error, bitfront::distance(truth, sequence).unwrap());
            assert!(error + nearest >= floor);
            if unanimous {
                assert_eq!(error, 0);
            }
            let bias = sequence.len() as isize - truth.len() as isize;
            let Edits {
                added,
                dropped,
                replaced,
            } = changes;
            if (builder, prices) == SETTINGS[0] && method != "estimate" {
                let excess = error - floor;
                let delta = error as isize - incoming as isize;
                println!(
                    "{case}\t{method}\t{floor}\t{error}\t{excess}\t{delta}\t{bias}\t{added}\t{dropped}\t{replaced}"
                );
            }
            if let Some(out) = detail.as_mut() {
                let (f, a) = *control.entry(method).or_insert((floor, error));
                let graph_change = floor as isize - f as isize;
                let change = error as isize - a as isize;
                let gap = error as isize - floor as isize;
                let residual = change - graph_change;
                let (v, edges, cols) = (g.dag().nodes().len(), g.edges().len(), g.columns().len());
                write!(
                    out,
                    "{case}\t{builder}\t{m},{o},{e}\t{method}\t{v}\t{edges}\t{cols}\t{floor}\t{error}\t{gap}\t{nearest}\
                     \t{graph_change}\t{residual}\t{change}\t{bias}\t{added}\t{dropped}\t{replaced}\t"
                ).unwrap();
                for b in sequence {
                    write!(out, "{b:02x}").unwrap();
                }
                writeln!(out).unwrap();
            }
        }
        if detail.is_none() {
            break;
        }
    }
}

fn main() {
    let mut args = std::env::args().skip(1);
    let seed = args.next().unwrap().parse::<u32>().unwrap();
    let replicates = args.next().unwrap().parse::<u16>().unwrap();
    let mut detail = args.next().map(|path| {
        let mut out = BufWriter::new(File::create_new(path).unwrap());
        tiny();
        writeln!(
            out,
            "model\tbytes\tdepth\treplicate\torder\tbuilder\tprices\tmethod\tnodes\tedges\tcolumns\tfloor\tedits\
             \tgap\tnearest\tfloor_delta\tgap_delta\tdelta\tlength_bias\tinsertions\tdeletions\
             \tsubstitutions\tanswer_hex"
        ).unwrap();
        out
    });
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
                    evaluate(
                        &format!("{case}\toriginal"),
                        &reads,
                        &truth,
                        detail.as_mut(),
                    );
                    for i in (1..depth).rev() {
                        reads.swap(i, rng.below(i + 1));
                    }
                    evaluate(&format!("{case}\tshuffle"), &reads, &truth, detail.as_mut());
                }
            }
        }
    }
    if let Some(mut out) = detail {
        out.flush().unwrap();
    }
}
