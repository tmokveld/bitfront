//! Run with `cargo run --example consensus --no-default-features`.
use bitfront::{
    graph::{Aligner, SOURCE},
    poa::{ConsensusMethod, ConsensusWeights, Graph, TemplateReads},
};
use std::collections::BTreeMap;

fn choose_walk(graph: &Graph) -> &[usize] {
    // max_by_key takes the last tie. Reverse so the earliest read wins.
    graph.paths().rev().max_by_key(|p| p.len()).unwrap()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut a = Aligner::new(2, 5, 1)?;
    let g = Graph::from_reads(["AC", "AGC", "AC"], &mut a)?;
    let custom = g.consensus_from_walk(choose_walk(&g))?;
    assert_eq!(custom.sequence, b"AGC");
    assert_eq!(custom.edge_support, [3, 1, 1, 3]);
    assert_eq!(custom.total_support, 8);
    assert_eq!(g.consensus()?.sequence, b"AC");

    // All reads in this example cover two sites separated by a common XX.
    // Prefer the pair seen together most often, then the first read.
    let g = Graph::from_reads(["AXXC", "AXXC", "AXXE", "AXXE", "BXXD", "BXXD", "BXXD"], &mut a)?;
    let sites = |p: &[usize]| (p[0], p[3]);
    let mut count = BTreeMap::new();
    for p in g.paths() {
        *count.entry(sites(p)).or_insert(0) += 1;
    }
    let linked = g.paths().rev().max_by_key(|p| count[&sites(p)]).unwrap();
    assert_eq!(g.consensus_from_walk(linked)?.sequence, b"BXXD");
    assert_eq!(g.consensus()?.sequence, b"AXXD"); // no read followed this walk

    let g = Graph::from_reads(["A", "A", "A", "BCD", "BCD"], &mut a)?;
    let heavy = g.consensus_with(ConsensusMethod::HeaviestPath)?;
    assert_eq!(heavy.sequence, b"BCD");
    let settings = ConsensusWeights { min_edge_support: 3, ..Default::default() };
    let filtered = g.consensus_with(ConsensusMethod::Weighted(settings))?;
    let squared = g.consensus_by(|e| Some((e.support as i128).pow(2)))?;
    assert_eq!(squared, filtered);
    assert_eq!(squared.sequence, b"A");
    assert_eq!(squared.edge_support, [3, 3]);
    assert_eq!(squared.total_support, 6);

    // An external bonus for one start changes the scores, never the counts.
    let start = g.paths().last().unwrap()[0];
    let bonus = BTreeMap::from([((SOURCE, start), 3_i128)]);
    let chosen = g.consensus_by(|e| {
        Some((e.support as i128).pow(2) + bonus.get(&(e.from, e.to)).copied().unwrap_or(0))
    })?;
    assert_eq!(chosen, heavy);
    assert_eq!(chosen.total_support, 8);
    println!("squared counts select {:?}, with bonus {:?}", squared.walk, chosen.walk);
    // Estimate one common word and replay its supporting walk.
    let g = Graph::from_reads(["AAA", "AA", "AAAA"], &mut a)?;
    let estimate = g.consensus_with(ConsensusMethod::Robust)?;
    assert_eq!(estimate.sequence, b"AAA");
    assert_eq!(estimate.edge_support, [1, 2, 3, 3]);
    assert_eq!(estimate.total_support, 9);
    assert_eq!(g.consensus_from_walk(&estimate.walk)?, estimate);
    // A draft can use two bytes that the graph never connects.
    let reads = ["AA", "AB", "BC", "CC"];
    let word = bitfront::estimate_template(reads)?;
    assert_eq!(word, b"AC");
    let g = Graph::from_reads(reads, &mut a)?;
    let mut unit = Aligner::new(1, 0, 1)?;
    assert_eq!(unit.score(&word, g.dag())?, 1);
    let supported = g.consensus_with(ConsensusMethod::Robust)?;
    assert_eq!(g.consensus_from_walk(&supported.walk)?, supported);
    assert_eq!(supported.sequence, b"AA");
    // Two conflicting singleton observations cannot identify a unique truth.
    assert_eq!(bitfront::estimate_template(["A", "B"])?, b"A");
    assert_eq!(bitfront::estimate_template(["B", "A"])?, b"B");

    // Choose the graph order before selecting a walk. Row zero stays AAC.
    let mut batch = TemplateReads::default();
    for read in ["AAC", "ABCC", "CABC"] {
        batch.push(read.as_bytes())?;
    }
    let mut a = Aligner::new(2, 2, 1)?;
    let mut g = batch.build_diverse(&mut a)?;
    let c = g.consensus_with(ConsensusMethod::Robust)?;
    assert_eq!(c.sequence, b"ABC");
    assert_eq!(g.consensus_from_walk(&c.walk)?, c);
    assert_eq!(g.estimate_template()?, b"ABC");
    let first: Vec<_> = g.msa().next().unwrap().flatten().collect();
    assert_eq!(first, b"AAC");
    g.add(&mut a, b"ABC")?;
    assert_eq!(g.paths().len(), 4);
    Ok(())
}
