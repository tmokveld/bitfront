//! Run with `cargo run --no-default-features --example graph_strands`.
use bitfront::{
    graph::{
        DagBuilder, Strand, StrandPolicy,
        batch::{Aligner, Mode, Request, Scoring},
        io::Target,
    },
    poa::Graph,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // One prepared DAG. Only the original query may change orientation.
    let mut builder = DagBuilder::new();
    builder.sequence(b"GGAC");
    let dag = builder.build()?;
    let mut worker = Aligner::new(Scoring {
        mode: Mode::Infix,
        bound: Some(0),
        ..Scoring::default()
    })?;
    let mut both = worker.strands(StrandPolicy::Both);
    let q = b"GTCC";
    let score = both.score(q, &dag)?.unwrap();
    assert_eq!((score.strand, score.score), (Strand::Reverse, 0));

    // Imported graph. Keep the mapping for checked, named GAF output.
    let target = Target::read_gfa(&include_bytes!("../tests/fixtures/graph/branch.gfa")[..])?;
    let hit = both.align(q, target.dag())?.unwrap();
    assert_eq!(hit.query, 0..4);
    assert_eq!(&*hit.oriented_slice(q)?, b"GGAC");
    assert_eq!(target.replay_stranded(q, &hit)?.matches, 4);
    let mut gaf = Vec::new();
    target.write_stranded_gaf(&mut gaf, "minus", q, Some(&hit))?;
    assert_eq!(
        gaf,
        b"minus\t4\t0\t4\t-\t>left>c\t4\t0\t4\t4\t4\t255\tcg:Z:4=\tNM:i:0\n"
    );
    print!("{}", std::str::from_utf8(&gaf)?);

    // Fixed POA snapshot. These queries never add reads to the graph.
    let graph = Graph::from_read(b"GGAC")?;
    let frozen = graph.snapshot()?;
    let requests = [Request::new("GGAC", Some(0)), Request::new("GTCC", None)];
    let scores = both.score_batch(&requests, &frozen);
    assert_eq!(scores[0]?.unwrap().strand, Strand::Forward);
    assert_eq!(scores[1]?, Some(score));
    for (result, expected) in both.alignments_against(requests, &frozen).zip(scores) {
        assert_eq!(result?.unwrap().strand, expected?.unwrap().strand);
    }
    Ok(())
}
