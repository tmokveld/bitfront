//! Stream one long deletion at a time to GAF.
//! RAYON_NUM_THREADS=1 cargo run --release --no-default-features --example graph_batch
use bitfront::graph::{
    batch::{Aligner, Request, placement_window},
    io::Target,
};
use std::{
    io::{self, BufWriter, Write},
    num::NonZeroUsize,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let gfa = format!("S\ts\t{}\n", "ACGT".repeat(2048));
    let target = Target::read_gfa(gfa.as_bytes())?;
    let query = b"ACGT".repeat(8);
    let mut worker = Aligner::new(Default::default())?;
    worker.set_batch_limits(
        NonZeroUsize::new(128).unwrap(),
        NonZeroUsize::new(1 << 20).unwrap(),
    );
    eprintln!(
        "At most {} pending placements per group",
        placement_window(target.dag()).min(128)
    );

    // Each global hit consumes all 8,192 graph bytes. Every eighth
    // query requests an exact match and misses. GAF omits these slots.
    let reads = (0..128).map(|i| Request::new(query.as_slice(), (i % 8 == 0).then_some(0)));
    let mut out = BufWriter::new(io::stdout().lock());
    let mut written = 0;
    for (i, result) in worker.alignments_against(reads, target.dag()).enumerate() {
        let hit = result?;
        if target.write_gaf(&mut out, &format!("q{i}"), &query, hit.as_ref())? {
            written += 1;
        }
    }
    out.flush()?;
    assert_eq!(written, 112);
    Ok(())
}
