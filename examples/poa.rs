//! Run with `cargo run --example poa --no-default-features`.
use bitfront::{graph::{Aligner, Error, SINK, SOURCE}, poa::Graph};

fn main() -> Result<(), Error> {
    let reads: &[&[u8]] = &[b"AC", b"AGC", b"AC"];
    let mut graph = Graph::from_read(reads[0])?;
    let mut aligner = Aligner::new(2, 5, 1)?;
    let first = graph.snapshot()?;
    for &read in &reads[1..] {
        let hit = graph.add(&mut aligner, read)?;
        println!("cost {} on the previous walk {:?}", hit.score, hit.walk);
    }

    assert_eq!(aligner.score(b"AGC", &first)?, 6);
    assert_eq!(aligner.score(b"AGC", graph.dag())?, 0);
    for ((path, row), &read) in graph.paths().zip(graph.msa()).zip(reads) {
        let spelling = path.iter().map(|&id| graph.node(id).unwrap().byte);
        assert!(spelling.eq(read.iter().copied()));
        // Only these example reads are ASCII and contain no literal dash.
        let text: String = row.map(|cell| char::from(cell.unwrap_or(b'-'))).collect();
        println!("{text}  {path:?}");
    }
    let name = |id| match id {
        SOURCE => "start".to_string(),
        SINK => "end".to_string(),
        _ => id.to_string(),
    };
    for edge in graph.edges() {
        println!("{} -> {} used {} times", name(edge.from), name(edge.to), edge.support);
    }
    Ok(())
}
