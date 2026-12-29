# Aligning reads to a graph in Rust

Use [`bitfront::graph`](../src/graph/mod.rs) when several reference sequences share stretches of bytes. Use [`bitfront::poa`](../src/poa/mod.rs) to grow the graph by adding reads. Both modules work without the default features. They compare all 256 byte values literally. Supply the intended orientation.

## Prepare two alternatives

The paths below spell `ACT` and `AGT`. The two alternatives share the same first and last bytes. Assign each byte its own ID and supply the edges to both unlabelled endpoints.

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

`Dag::new` checks the directed acyclic graph and owns a copy. IDs can be sparse. Reserve `SOURCE` and `SINK`. Every byte must lie on a complete path. A direct `(SOURCE, SINK)` edge allows a complete empty spelling. Duplicate edges, duplicate IDs, cycles and dangling endpoints yield `Error::InvalidGraph`. The order of the inputs does not affect the answer.

## Read the result

Every mode consumes the whole query. The graph can follow any legal path, including a combination of branches that no single read took.

| Scope | Cost alone | Recover the walk | Free graph bytes |
| --- | --- | --- | --- |
| Global | `score` | `align` | None |
| Prefix | `score_prefix` | `align_prefix` | After the end |
| Infix | `score_infix` | `align_infix` | Before the start and after the end |

For a limit, append `_at_most` and pass the inclusive cutoff last. A qualifying answer has the same cost and tie choices as the unbounded call. `Ok(None)` means the optimum exceeds the cutoff. An unbounded price above `usize::MAX` gives `Error::ScoreOverflow`. The exact maximum is representable.

A global `Alignment` contains the score, query range, walk and edit runs. Prefix and infix return a `Placement` with that alignment and two **cut IDs**. The start names the vertex immediately before the charged walk, or `SOURCE`. The end names the last consumed vertex. An empty walk has equal cuts. Use the walk to replay the edits. Subtracting the IDs tells you nothing about length.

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

Start with one read, then call `Graph::add` with the single-line worker. It aligns globally to the current graph and records the new path once. The returned walk refers to the graph **before** the addition. The new read path includes its inserted bytes and skips deleted bytes. A failed addition leaves the graph unchanged.

```rust
use bitfront::{graph::Aligner, poa::Graph};

fn main() -> Result<(), bitfront::graph::Error> {
    let mut g = Graph::from_read(b"ACT")?;
    let before = g.snapshot()?;
    let mut a = Aligner::new(2, 5, 1)?;
    let hit = g.add(&mut a, b"AT")?;
    assert_eq!(hit.walk, [1, 2, 3]);
    assert_eq!(g.paths().last().unwrap(), [1, 3]);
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

A wavefront follows cheap edits and exact matches along chains. Packed dynamic programming processes many query positions together. A trial that exhausts its resources gives way to another calculation with the original cutoff. Wide scalar prices cover the remaining cases. The [worked example on a fork](proofs/graph-alignment.md#an-exact-restart-on-a-fork) shows how a retry preserves the walk at an inclusive cutoff. For infix alignment, [a length bound](proofs/graph-alignment.md#which-infix-starts-can-be-skipped) can rule out some starting cuts before the search.

In every mode the wavefront also checks the [remaining length after a jump](proofs/graph-alignment.md#can-a-free-match-lead-to-an-unaffordable-jump) between chains. The same lengths help [size the diagonal tables](proofs/graph-alignment.md#how-wide-should-a-diagonal-table-be). Even a zero cutoff can need several diagonals when paths have different lengths.

For `m` query bytes, `V` byte vertices and `E` edges, preparation with `Dag::new` costs O((V + E) log(V + E)) time once. Alignment takes O((m + 1)(V + E)) time in the worst case. Dynamic programming uses O(V + 1) working space for scores and O((V + 1)(1 + √m)) for traceback, plus the owned answer. A wavefront trial has bounded temporary tables and prepares chains in O(V + E) time and space on eligible graphs. Each worker retains at most 2 MiB of requested cell storage between calls. Temporary tables and the returned alignment can need more.
