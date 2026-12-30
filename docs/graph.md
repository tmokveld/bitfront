# Aligning reads to a graph in Rust

Use [`bitfront::graph`](../src/graph/mod.rs) when several reference sequences share stretches of bytes. Use [`bitfront::poa`](../src/poa/mod.rs) to grow the graph by adding reads. Both modules work without the default features. They compare all 256 byte values literally. Supply the intended orientation.

## Prepare two alternatives

Use `DagBuilder` to join sequences. This graph spells `ACTT` and `AGTT`. The paths share the first byte and the last two.

```rust
use bitfront::{CigarFormat, graph::{Aligner, Cut, DagBuilder}};

fn main() -> Result<(), bitfront::graph::Error> {
    let mut b = DagBuilder::new();
    let head = b.sequence(b"A");
    let c = b.sequence(b"C");
    let g = b.sequence(b"G");
    let tail = b.sequence(b"TT");
    b.connect(head, c);
    b.connect(head, g);
    b.connect(c, tail);
    b.connect(g, tail);
    let dag = b.build()?;

    let mut a = Aligner::new(2, 5, 1)?;
    assert_eq!(tail.ids(), 4..6);
    assert_eq!(a.align(b"AGTT", &dag)?.walk, [1, 3, 4, 5]);
    let hit = a.align_infix(b"GT", &dag)?;
    assert_eq!(hit.cuts(), (Cut::After(1), Cut::After(4)));
    assert_eq!(hit.alignment.walk, [3, 4]);
    assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "2=");
    Ok(())
}
```

Each call to `sequence` copies a nonempty slice and assigns consecutive IDs in call order, starting at 1. A connection leads from the last byte of one sequence to the first of another. Paths start at sequences with no incoming connections and finish at those with no outgoing connections. Unconnected sequences are alternatives. Use `allow_empty()` for an extra empty path. With no sequences the graph spells only the empty string. The builder reports errors at `build()`, including repeated connections, cycles, empty sequences and handles from a different builder.

## Supply explicit IDs and endpoints

Use `Dag::new` for custom IDs or to enter or leave a branch in the middle. Here the two paths spell `ACT` and `AGT`.

```rust
use bitfront::graph::{Aligner, Dag, SINK, SOURCE};

fn main() -> Result<(), bitfront::graph::Error> {
    let dag = Dag::new(
        &[(30, b'T'), (40, b'C'), (10, b'A'), (20, b'G')],
        &[(SOURCE, 10), (10, 40), (10, 20), (40, 30), (20, 30), (30, SINK)],
    )?;
    let mut a = Aligner::new(2, 5, 1)?;
    assert_eq!(a.score_at_most(b"AGC", &dag, 1)?, None);
    let hit = a.align_at_most(b"AGC", &dag, 2)?.unwrap();
    assert_eq!((hit.score, hit.walk), (2, vec![10, 20, 30]));

    let prefix = a.align_prefix(b"AG", &dag)?;
    assert_eq!((prefix.start, prefix.end), (SOURCE, 20));
    let inside = a.align_infix(b"G", &dag)?;
    assert_eq!((inside.start, inside.end), (10, 20));
    assert_eq!(inside.alignment.walk, [20]);
    Ok(())
}
```

`Dag::new` checks the directed acyclic graph and owns a copy. IDs can be sparse. Reserve `SOURCE` and `SINK`. Every byte must lie on a complete path. A direct `(SOURCE, SINK)` edge allows a complete empty spelling. Duplicate edges, duplicate IDs, cycles and dangling endpoints yield `Error::InvalidGraph`. The order of the inputs does not affect the answer. Use `Dag::new_detailed` on the same inputs for a specific `BuildError` such as `UnknownId(77)` or `Cycle(30)`. The latter names a vertex on a cycle.

## Read the result

Every mode consumes the whole query. The graph can follow any legal path, including a combination of branches that no single read took.

| Scope | Cost alone | Recover the walk | Free graph bytes |
| --- | --- | --- | --- |
| Global | `score` | `align` | None |
| Prefix | `score_prefix` | `align_prefix` | After the end |
| Infix | `score_infix` | `align_infix` | Before the start and after the end |

For a limit, append `_at_most` and pass the inclusive cutoff last. A qualifying answer has the same cost and tie choices as the unbounded call. `Ok(None)` means the optimum exceeds the cutoff. An unbounded price above `usize::MAX` gives `Error::ScoreOverflow`. The exact maximum is representable.

A global `Alignment` contains the score, query range, walk and edit runs. Prefix and infix return a `Placement` with that alignment and two **cut IDs**. The start names the vertex immediately before the charged walk, or `SOURCE`. The end names the last consumed vertex. An empty walk has equal cuts. `placement.cuts()` gives these boundaries as `Cut::Source` or `Cut::After(id)`. A walk can end at a numerically smaller ID than its start. Use `walk.len()` to count the graph bytes consumed.

Both result types provide `.cigar(CigarFormat::Extended)` for `=`, `X`, `I` and `D`, or `CigarFormat::Standard` to combine matches and mismatches into `M`. The CIGAR covers the charged walk. Keep the IDs to replay it on a graph.

| Operation | Consumes query | Consumes a walk ID |
| --- | --- | --- |
| `Match` or `Mismatch` | Yes | Yes |
| `Insert` | Yes | No |
| `Delete` | No | Yes |

For equal costs, the smallest end ID wins. Walking backwards, prefer a pair, then a deletion, then an insertion. Within a gap, extend before opening. Break remaining graph ties by the smallest predecessor ID. This includes the starting cut of an infix.

For example, let `AYX` have IDs `601`, `SINK - 1` and `1` in that order. Align `AX` with mismatch six and gap `5 + n`. Ending after any byte can cost six, so both placements [end at ID 1](../src/graph/tests/placement.rs). A prefix matches `A`, deletes `Y` and matches `X`. An infix starts after `601` and pairs `A` with `Y`. At the middle byte that pair wins the tie against a deletion.

## Choose a gap penalty

`Aligner::new(2, 5, 1)` charges two per mismatch and `5 + n` per nonempty gap of length `n`. Opening can be free. A mismatch and each extension must cost at least one. For global alignment, `TwoPieceAligner` charges the cheaper of two formulas for each whole run. In this example an isolated extra byte costs three and a run of eight costs twelve.

```rust
use bitfront::{affine::Gap, graph::TwoPieceAligner, poa::Graph};

fn main() -> Result<(), bitfront::graph::Error> {
    let g = Graph::from_read(b"AC")?;
    let mut a = TwoPieceAligner::new(
        6, Gap { open: 0, extend: 3 }, Gap { open: 4, extend: 1 },
    )?;
    assert_eq!(a.score(b"AXC", g.dag())?, 3);
    assert_eq!(a.score(b"AXXXXXXXXC", g.dag())?, 12);
    Ok(())
}
```

## Grow the graph

For an ordered batch, `Graph::from_reads` takes any iterator of reads. Provide at least one read. A read may be empty. The first read seeds the graph. Each subsequent read is added in order using the same worker.

```rust
use bitfront::{graph::Aligner, poa::Graph};

fn main() -> Result<(), bitfront::graph::Error> {
    let mut a = Aligner::new(2, 5, 1)?;
    let reads = [b"AC".as_slice(), b"AGC", b"AC"];
    let g = Graph::from_reads(reads, &mut a)?;
    assert_eq!(g.consensus()?.sequence, b"AC");
    assert_eq!(g.paths().len(), 3);
    Ok(())
}
```

For incremental use, start with one read, then call `Graph::add` with the single-line worker. It aligns globally to the current graph and records the new path once. The returned walk refers to the graph **before** the addition. The new read path includes its inserted bytes and skips deleted bytes. `Graph::add_with_path` gives you both in one call. Its `read_path` borrows the graph until you finish using it. A failed addition leaves the graph unchanged.

```rust
use bitfront::{graph::Aligner, poa::Graph};

fn main() -> Result<(), bitfront::graph::Error> {
    let mut g = Graph::from_read(b"ACT")?;
    let before = g.snapshot()?;
    let mut a = Aligner::new(2, 5, 1)?;
    let added = g.add_with_path(&mut a, b"AT")?;
    assert_eq!(added.alignment.walk, [1, 2, 3]);
    assert_eq!(added.read_path, [1, 3]);
    assert_eq!(a.score(b"AT", &before)?, 6);
    assert_eq!(a.score(b"AT", g.dag())?, 0);
    let rows: Vec<Vec<_>> = g.msa().map(Iterator::collect).collect();
    assert_eq!(rows[1], [Some(b'A'), None, Some(b'T')]);
    Ok(())
}
```

Each read is aligned exactly to the graph it encounters. Read order can affect the multiple alignment. An MSA gap is `None`, so a literal dash remains `Some(b'-')`. The [consensus](../src/poa/consensus.rs) chooses incoming edges by traversal count and uses accumulated support and stable IDs to break ties. It can combine pieces of different reads. Its counts carry no confidence calibration. Run `cargo run --example poa` for [paths, snapshots and support](../examples/poa.rs).

## Reuse a worker

A worker can handle a different DAG or cutoff on every call, including after an error. It selects an algorithm automatically. Use a score call to avoid recording traceback history.

A wavefront follows cheap edits and exact matches along chains. Packed dynamic programming processes many query positions together. When an infix has many possible starts, the worker can also check short words near the query end to decide whether to proceed with the wavefront. A trial that declines or exhausts its resources gives way to dynamic programming with the original cutoff. The worker may first [try a narrower table](proofs/graph-alignment.md#which-cells-can-a-narrow-trial-skip), because many alignments that need too many edits for a wavefront still have a small price. Wide scalar prices cover the remaining cases. The [worked example on a fork](proofs/graph-alignment.md#an-exact-restart-on-a-fork) shows how a retry preserves the walk at an inclusive cutoff. For infix alignment, [a length bound](proofs/graph-alignment.md#which-infix-starts-can-be-skipped) can rule out some starting cuts before the search.

In every mode the wavefront also checks the [remaining length after a jump](proofs/graph-alignment.md#can-a-free-match-lead-to-an-unaffordable-jump) between chains. When a caller limit fits the trial budget or two gap prices are active, the worker checks inside chains too. An open insertion can continue without paying twice for its opening. A new gap may still be cheaper on a different line. [The examples](proofs/graph-alignment.md#how-much-can-an-open-insertion-save) show why both choices matter. The same lengths help [size the diagonal tables](proofs/graph-alignment.md#how-wide-should-a-diagonal-table-be). Even a zero cutoff can need several diagonals when paths have different lengths.

For `m` query bytes, `V` byte vertices and `E` edges, preparation with `Dag::new` or `DagBuilder` costs O((V + E) log(V + E)) time and O(V + E) space once. Alignment takes O((m + 1)(V + E)) time in the worst case. Dynamic programming uses O(V + 1) working space for scores and O((V + 1)(1 + √m)) for traceback, plus the owned answer. A wavefront trial has bounded temporary tables and prepares chains in O(V + E) time and space on eligible graphs.

Each worker retains at most 2 MiB of requested cell storage between calls. Temporary tables and the returned alignment can need more. A packed score works on 64 rows at once but keeps only the vertices that later edges can still read. On a graph with more than a few hundred vertices this usually takes less memory than two wide rows. It can take more on a small graph or if an edge skips far ahead in topological order. If the allocator refuses the packed workspace, the worker can still score with two wide rows. See [how much space a score needs](proofs/graph-alignment.md#how-much-space-does-a-score-need) for a worked example.
