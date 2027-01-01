//! Run with `cargo run --no-default-features --example graph_evidence`.
use bitfront::graph::{
    StrandOutcome::{Miss, Score},
    StrandPolicy::Both,
    batch::{Aligner, Mode, Request, Scoring},
    io::Target,
    support::{Filter, Support},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let t = Target::read_gfa(&include_bytes!("../tests/fixtures/graph/branch.gfa")[..])?;
    let mut a = Aligner::new(Scoring {
        mode: Mode::Infix,
        ..Default::default()
    })?;
    let mut view = a.strands(Both).evidence();
    let score = view.score("GTCC", t.dag())?;
    assert_eq!(score.evidence().margin(), Some(4));
    let bounded = view.score(Request::new("GTCC", Some(0)), t.dag())?;
    assert_eq!(bounded.evidence().forward(), Miss);
    assert_eq!(bounded.evidence().reverse(), Score(0));
    assert_eq!(bounded.evidence().tied(), Some(false));
    assert_eq!(bounded.evidence().margin(), None);

    let queries = ["GGAC", "GTCC", "ACT", "AAAA"];
    for (q, result) in queries
        .into_iter()
        .zip(view.alignments_against(queries, t.dag()))
    {
        let (winner, evidence) = result?.into_parts();
        if let Some(hit) = winner {
            t.replay_stranded(q.as_bytes(), &hit)?;
            println!("{q} {:?} {} {:?}", hit.strand, hit.score(), evidence);
        }
    }
    // Count only strict strand wins. The stream keeps no query history.
    let mut counts = Support::new(t.dag(), Both, Filter::ExcludeStrandTies)?;
    counts.align_stream(&mut a, queries.map(|q| Request::new(q, Some(0))))?;
    let totals = counts.totals();
    assert_eq!((totals.accepted, totals.excluded, totals.misses), (2, 1, 1));
    assert_eq!((totals.visits, totals.traversals), (8, 6));
    Ok(())
}
