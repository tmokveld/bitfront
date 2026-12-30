//! Run with `cargo run --example graph_modes --no-default-features`.
use bitfront::{
    CigarFormat::Extended, affine::Gap,
    graph::{Aligner, DagBuilder, FreeEnds, LocalAligner, Placement, TwoPieceAligner},
    poa::Graph,
};

fn show(label: &str, p: &Placement) {
    println!("{label:8} {:2}  query {:?}  cuts {:?}  walk {:?}  {}",
        p.alignment.score, p.alignment.query, p.cuts(), p.alignment.walk, p.cigar(Extended));
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let short = Gap { open: 0, extend: 3 };
    let long = Gap { open: 4, extend: 1 };
    let mut cost = TwoPieceAligner::new(15, short, long)?;
    let q = b"ABxxxxxCD";

    let mut b = DagBuilder::new();
    b.sequence(b"ABCDZZ");
    let dag = b.build()?;
    let prefix = cost.align_prefix(q, &dag)?;
    // Pay min(3 * 5, 4 + 5) for the five insertions. Leave ZZ free.
    assert_eq!(prefix.alignment.score, 9);
    assert_eq!(prefix.cigar(Extended).to_string(), "2=5I2=");
    show("prefix", &prefix);

    let graph = Graph::from_read(b"ZZABCDZZ")?;
    let infix = cost.align_infix_at_most(q, graph.dag(), 9)?.unwrap();
    assert_eq!(infix.alignment.score, 9);
    assert_eq!((prefix.start, infix.start), (0, 2));
    assert_eq!(infix.alignment.walk, [3, 4, 5, 6]);
    show("infix", &infix);

    // Local scores increase with similarity. Six matches earn twelve
    // points and deleting the exclamation mark spends two.
    let snapshot = Graph::from_read(b"zABC!DEFww")?.snapshot()?;
    let mut local = LocalAligner::new(2, 1, 0, 2)?;
    let found = local.align_at_least(b"xxABCDEFy", &snapshot, 10)?.unwrap();
    assert_eq!(found.alignment.query, 2..8);
    assert_eq!(found.cigar(Extended).to_string(), "3=1D3=");
    assert_eq!(local.score_at_least(b"xxABCDEFy", &snapshot, 11)?, None);
    show("local", &found);

    // Align a query suffix with a graph prefix. Only the first two
    // query bytes and the last two graph bytes may be skipped.
    let target = Graph::from_read(b"ACGTAA")?;
    let free = FreeEnds { query_prefix: 2, graph_suffix: 2, ..FreeEnds::default() };
    let mut one = Aligner::new(2, 3, 1)?;
    let overlap = one.align_overlap_at_most(b"TTACGT", target.dag(), free, 0)?.unwrap();
    assert_eq!(overlap.alignment.query, 2..6);
    assert_eq!(overlap.cigar(Extended).to_string(), "4=");
    show("overlap", &overlap);
    Ok(())
}
