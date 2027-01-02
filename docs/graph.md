# Aligning reads to a graph in Rust

Use [`bitfront::graph`](../src/graph/mod.rs) when several reference sequences share stretches of bytes. Use [`bitfront::poa`](../src/poa/mod.rs) to grow the graph by adding reads. Both modules work without the default features and compare all 256 byte values literally. Independent queries on a fixed graph can also [select a DNA strand](#select-a-dna-query-strand). Supply reads in the intended orientation when building a graph.

See [graph formats](graph-formats.md) for GFA import and export, portable snapshots and GAF output.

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

## Choose what to align

A complete path from `SOURCE` to `SINK` spells one byte string. The path may combine branches that no single read used. Choose the objective according to which bytes you need to account for.

| Goal | Score alone | Recover the walk | Charged query | Charged graph interval | Winner |
| --- | --- | --- | --- | --- | --- |
| Global | `score` | `align` | All | Complete path | Lowest cost |
| Prefix | `score_prefix` | `align_prefix` | All | From the source to any cut | Lowest cost |
| Infix | `score_infix` | `align_infix` | All | Any interval | Lowest cost |
| Overlap | `score_overlap` | `align_overlap` | Bounded flanks | Bounded flanks on the same path | Lowest cost |
| Local | `score` | `align` | Any interval | Any interval | Highest similarity |

Use `Aligner` or `TwoPieceAligner` for costs. Append `_at_most` and pass the inclusive maximum last. An unbounded cost above `usize::MAX` gives `Error::ScoreOverflow`. A bounded call then gives `Ok(None)`. An exact `usize::MAX` fits.

Use `LocalAligner` for similarity. Append `_at_least` and pass the inclusive minimum last. A true maximum above `usize::MAX` gives `Error::ScoreOverflow` even with a minimum. In either direction a qualifying path is identical to the unbounded result. A miss is `Ok(None)`. Required allocation failures give `Error::InputTooLong`. Overlap wraps alignment errors in `OverlapError::Alignment`.

## Read the result

A global `Alignment` contains the score, half-open query range, walk and edit runs. All other modes return a `Placement` with that alignment and two **cut IDs**. The start names the vertex immediately before the charged walk, or `SOURCE`. The end names the last consumed vertex. An empty walk has equal cuts. `placement.cuts()` gives these boundaries as `Cut::Source` or `Cut::After(id)`. A walk can end at a numerically smaller ID than its start. Use `walk.len()` to count the graph bytes consumed.

Both result types provide `.cigar(CigarFormat::Extended)` for `=`, `X`, `I` and `D`, or `CigarFormat::Standard` to combine matches and mismatches into `M`. Replay the CIGAR against `&query[alignment.query.clone()]` and the bytes of `alignment.walk`. Keep the IDs for replay. Free flanks contribute no IDs or operations.

| Operation | Consumes query | Consumes a walk ID |
| --- | --- | --- |
| `Match` or `Mismatch` | Yes | Yes |
| `Insert` | Yes | No |
| `Delete` | No | Yes |

For equal costs the smallest end ID wins, followed by the earliest query end in overlap. For positive local ties the earliest query end wins, followed by the smallest end ID. Then walk backwards. Stop at a legal zero start in the completed state. Otherwise prefer a pair, then a deletion, then an insertion. Within a gap prefer extension to opening. Choose the smallest remaining predecessor ID, including the cut before the first byte. Keep all gap lines that realize the chosen step. These rules do not depend on the order of the edges or prices.

For example, let `AYX` have IDs `601`, `SINK - 1` and `1` in that order. Align `AX` with mismatch six and gap `5 + n`. Ending after any byte can cost six, so both placements [end at ID 1](../src/graph/tests/placement.rs). A prefix matches `A`, deletes `Y` and matches `X`. An infix starts after `601` and pairs `A` with `Y`. At the middle byte that pair wins the tie against a deletion.

## Choose a gap penalty

`Aligner::new(2, 5, 1)` charges two per mismatch and `5 + n` per nonempty gap of length `n`. Opening can be free. A mismatch and each extension must cost at least one. Two gap lines charge the cheaper formula for each **whole** run, even through a join. An insertion followed by a deletion pays for two runs. Swapping the lines preserves the answer. Using identical lines reproduces single-affine alignment.

Here the gap prices are `3n` and `4 + n`. Five inserted bytes cost nine. Both placements consume `ABCD`. Only the second skips a graph prefix.

```rust
use bitfront::{CigarFormat::Extended, affine::Gap, graph::TwoPieceAligner, poa::Graph};

fn main() -> Result<(), bitfront::graph::Error> {
    let mut a = TwoPieceAligner::new(
        15, Gap { open: 0, extend: 3 }, Gap { open: 4, extend: 1 },
    )?;
    let q = b"ABxxxxxCD";
    let p = Graph::from_read(b"ABCDZZ")?;
    let t = Graph::from_read(b"ZZABCDZZ")?;
    let prefix = a.align_prefix(q, p.dag())?;
    let infix = a.align_infix_at_most(q, t.dag(), 9)?.unwrap();
    assert_eq!((prefix.start, infix.start), (0, 2));
    for hit in [prefix, infix] {
        assert_eq!(hit.alignment.score, 9);
        assert_eq!(hit.cigar(Extended).to_string(), "2=5I2=");
    }
    assert_eq!(a.score_infix_at_most(q, t.dag(), 8)?, None);
    Ok(())
}
```

## Find a local match

Use local alignment when a good match inside both inputs is useful on its own. For example, the query `AAAAWXYZBBBB` can choose between two paths spelling `AA--------BB` and `WXYZ`. With a match reward of two, a mismatch penalty of one and a gap cost of two per byte, local alignment takes the four exact middle bytes on the second path. Whole-query infix with those penalties takes the first path and charges eight mismatches.

```rust
use bitfront::{CigarFormat::Extended, graph::LocalAligner, poa::Graph};

fn main() -> Result<(), bitfront::graph::Error> {
    let dag = Graph::from_read(b"zABC!DEFww")?.snapshot()?;
    let mut a = LocalAligner::new(2, 1, 0, 2)?;
    let q = b"xxABCDEFy";
    let hit = a.align_at_least(q, &dag, 10)?.unwrap();
    assert_eq!((hit.alignment.score, hit.alignment.query.clone()), (10, 2..8));
    assert_eq!((hit.start, hit.end), (1, 8));
    assert_eq!(hit.cigar(Extended).to_string(), "3=1D3=");
    assert_eq!(a.score_at_least(q, &dag, 11)?, None);
    Ok(())
}
```

Six matches earn twelve points. The deletion of `!` costs two. Use `LocalAligner::two_piece(reward, mismatch, first, second)` with two `affine::Gap` values for long and short gaps. The reward must be positive. When there is no positive match, zero qualifies at minimum zero and yields query `0..0`, two source cuts, an empty walk and no runs. On a chain the best score agrees with [pairwise local alignment](alignment.md#choosing-affine-local-scores). Tied substrings can differ.

## Bound an overlap

Use `FreeEnds` to set four maximum numbers of skipped bytes. The charged query and graph intervals must begin at the start of at least one input and finish at the end of at least one input. The two anchors may be on different inputs. For example, the query suffix `ACGT` below meets the graph prefix `ACGT`. An internal match between two unrelated flanks would fail the start condition.

```rust
use bitfront::{CigarFormat::Extended, graph::{Aligner, FreeEnds}, poa::Graph};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut a = Aligner::new(2, 3, 1)?;
    let t = Graph::from_read(b"ACGTAA")?;
    let left = FreeEnds { query_prefix: 2, graph_suffix: 2, ..FreeEnds::default() };
    let hit = a.align_overlap_at_most(b"TTACGT", t.dag(), left, 0)?.unwrap();
    assert_eq!(hit.alignment.query, 2..6);
    assert_eq!(hit.alignment.walk, [1, 2, 3, 4]);
    assert_eq!(hit.cigar(Extended).to_string(), "4=");

    let t = Graph::from_read(b"TTACGT")?;
    let right = FreeEnds { query_suffix: 2, graph_prefix: 2, ..FreeEnds::default() };
    let hit = a.align_overlap(b"ACGTAA", t.dag(), right)?;
    assert_eq!((hit.start, hit.end, hit.alignment.query), (2, 6, 0..4));

    let t = Graph::from_read(b"TTAGCAGGG")?;
    let bounds = FreeEnds { graph_suffix: 3, ..left };
    let hit = a.align_overlap(b"GATTACA", t.dag(), bounds)?;
    assert_eq!(hit.alignment.score, 4);
    assert_eq!(hit.cigar(Extended).to_string(), "3=1D2=");
    Ok(())
}
```

Each query allowance must individually fit the query, or the call returns `OverlapError::InvalidFreeEnds`. A graph allowance may exceed the longest spelling. Both skipped flanks must fit on a single complete path. A short alternative can qualify even when a longer arm cannot. The [boundary argument](proofs/graph-alignment.md#which-overlaps-are-legal) explains why shortest distances suffice.

Empty overlaps are legal. For example, freeing all of the query prefix and all of the graph suffix lets the query end meet the source for zero cost. To require a charged query byte, keep the sum of the two query allowances strictly below the query length. To also require a charged graph byte, use the analogous bound for the shortest complete spelling. A graph with a direct source-to-sink edge includes an empty spelling.

With both query allowances zero, set the two graph allowances to `(0, 0)` for global, `(0, usize::MAX)` for prefix or `(usize::MAX, usize::MAX)` for infix. Scores, walks, cuts and runs agree, taking a global start at `SOURCE` and the global end after the last consumed vertex or at `SOURCE` if empty. Run all four [examples](../examples/graph_modes.rs) with `cargo run --no-default-features --example graph_modes`.

## Select a DNA query strand

Give the original read to `graph::batch::Aligner::strands`. The graph
always runs forward. On the graph below the input `GTCC` misses at zero
cost, but its reverse complement `GGAC` matches the first four vertices.

```rust
use bitfront::graph::{
    Strand, StrandPolicy,
    batch::{Aligner, Mode, Scoring},
    io::Target,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let target = Target::read_gfa(&b"S\tleft\tGGA\nS\tc\tC\nL\tleft\t+\tc\t+\t0M\n"[..])?;
    let mut a = Aligner::new(Scoring {
        mode: Mode::Infix, bound: Some(0), ..Scoring::default()
    })?;
    let mut both = a.strands(StrandPolicy::Both);
    let q = b"GTCC";
    let hit = both.align(q, target.dag())?.unwrap();
    assert_eq!((hit.strand, hit.score(), hit.query.clone()), (Strand::Reverse, 0, 0..4));
    assert_eq!(&*hit.oriented_slice(q)?, b"GGAC");
    assert_eq!(target.replay_stranded(q, &hit)?.matches, 4);
    let mut row = Vec::new();
    target.write_stranded_gaf(&mut row, "minus", q, Some(&hit))?;
    assert_eq!(row, b"minus\t4\t0\t4\t-\t>left>c\t4\t0\t4\t4\t4\t255\tcg:Z:4=\tNM:i:0\n");
    Ok(())
}
```

| `StrandPolicy` | Queries considered |
| --- | --- |
| `Forward` (default) | The supplied bytes, including NUL, with no alphabet restriction. |
| `Reverse` | Only the DNA reverse complement. The strand is reverse even for a palindrome. |
| `Both` | Both orientations. Take the lower cost or higher local similarity. Forward wins every tie, even between different walks. |

Reverse and both require the entire query to be DNA IUPAC letters.
The complement pairs are A–T, C–G, R–Y, K–M, B–V and D–H. S, W and N
map to themselves. Lowercase stays lowercase. A literal `N` matches
only `N` and `r` differs from `R`. Empty reads are valid. An invalid byte,
including U, gives `StrandError::InvalidDna` with its original zero-based
offset. The graph may still contain any bytes.

- `score` returns a `StrandScore` with `score` and `strand`, without tracing
  a path. `align` returns a `StrandPlacement`. Each call returns `Ok(None)`
  on a threshold miss. A winner gives no calibrated confidence.
- `hit.query` indexes the original input. `hit.oriented` is the ordinary
  `Placement`, whose query interval indexes the sequence used by the solver.
  For length `m`, reverse `a..b` maps to `m-b..m-a`. For example, local
  `TTTGTCCA` on `GGAC` can report `3..7` in the read and `1..5` on its
  reverse complement. `oriented_slice` takes the full original read and
  returns the charged bytes in edit order. It borrows a forward slice.
- Keep cuts, vertex IDs, runs and CIGAR in forward graph order. For a
  reverse hit, replay against the reverse complement of the reported
  slice. `I` consumes query, `D` consumes graph. Free flanks stay outside
  the edits. `Target::replay_stranded` checks a placement against both
  inputs. See [GAF placements](graph-formats.md#gaf-placements).
- Express overlap allowances in original read coordinates. The worker
  exchanges the query prefix and suffix limits for reverse. Graph limits
  and all prefix and infix boundaries stay fixed. A palindromic `ACGT`
  against `ACG` with allowances `(1,0,0,0)` reaches zero cost only in
  reverse and reports `1..4`.

Use `score_batch` and `align_batch` for slices, or `scores_against` and
`alignments_against` for ordered streams. Each stream consumes the borrowed
view. Call `a.strands(policy)` again to reuse the worker. Each `Request`
overrides the shared threshold for **both** orientations, with `None`
selecting an unbounded solve. The same scoring,
bounds, thread pool and input limits apply as for [forward batches](#align-independent-reads-in-order).

`Aligner::new` checks the shared scoring options. For `Reverse` and
`Both` the worker reserves space for one reverse complement, validates
the whole query, then solves in the requested orientations. A query
allowance that exceeds this read fails at the solver. `Both` solves
forward first and propagates the first error, even if the forward cost
was zero. Only an [identical request](proofs/graph-alignment.md#which-query-strand-wins)
shares one solve. A cost beyond `usize::MAX` is an error without a bound
and a miss at an explicit maximum. Local overflow is always an error.

A failed reverse buffer reservation or an unrecoverable checked solver
allocation reports `InputTooLong`. The usual Rust allocation behavior
still applies to caller containers, batch vectors and runtime internals.
A worker retains up to 64 KiB of reverse-complement storage in addition
to its ordinary scratch. Larger reads use a temporary buffer. Two
distinct traceback requests can have two live paths during selection.
Only the winner enters the result buffer.

Run `cargo run --locked --no-default-features --example graph_strands`
for [prepared, imported and frozen targets](../examples/graph_strands.rs).

### Did the winning strand tie?

Use `worker.strands(policy).evidence()` with the same six scalar, slice
and stream methods. The [example](../examples/graph_evidence.rs) compares
both orientations of `GTCC`. Calling `score` is sufficient to distinguish
a strict win from a tie. It builds no placement. Calling `align` returns
only the usual winning placement, with the same cuts, runs and coordinates.

A successful call returns a `Selection` even when neither strand qualifies.
Read `winner()` and `evidence()`, or take both with `into_parts()`. Each
of `forward()` and `reverse()` reports a `StrandOutcome`.

| Outcomes | `tied()` | `margin()` |
| --- | --- | --- |
| Two exact `Score` values | Whether equal | Losing cost minus winning cost, or winning similarity minus losing similarity |
| One `Score`, one `Miss` | `Some(false)` | `None` |
| Two `Miss` values, or one `NotRequested` | `None` | `None` |

The worker records the original comparison, without relaxing a threshold
or running another solve. A reused palindrome hit supplies two equal
scores. A strict win at a cutoff gives no exact margin when the other
orientation misses. These scores describe the requested objective and
do not estimate a probability.

### Is there an equally good way through the graph?

Call `worker.strands(policy).alternatives()` for a placement and the
best qualifying **different walk** on any requested orientation.
Use `.evidence().alternatives()` to keep the primary strand comparison
as well. Both views provide `align`, `align_batch` and `alignments_against`.
The primary uses the usual automatic solver and tie order. A second
exact search excludes its entire walk, even on the other orientation.

For example, align `ACT` globally to the [parallel C vertices](../tests/fixtures/graph/parallel.gfa)
with both strands. The forward score wins by 2, yet the walk margin
is zero. One forward placement visits IDs `[1, 2, 4]` and another visits
`[1, 3, 4]`. Compare that with global `A` against a single `AA` chain.
Both choices of deleted A visit `[1, 2]`. A unique walk cannot certify
a unique base-to-vertex alignment.

Walk identity uses only the ordered, charged byte IDs, including
deletions. A cut, free flank, insertion, query interval, gap family
or strand change alone leaves that list unchanged. Every empty walk
is equal. Local competitors must stay positive after their restart.
A zero-only local optimum has no positive competitor.

Read `winner()` and `alternative()` and replay each hit with
`target.replay_stranded(original, hit)`. The result's `strands()` is
present only when requested. Read `walks().outcome()` even on a miss.

| Outcome | Meaning | `walks().tied()` | `walks().margin()` |
| --- | --- | --- | --- |
| `NoHit` | No primary qualified | None | None |
| `Miss` | No other walk qualified under the same bound | False | None |
| `Absent` | No other legal walk on an unbounded request | False | None |
| `Hit(score)` | Exact score and orientation with a witness | Whether equal | Cost increase or similarity loss |

An equal score would satisfy the same cutoff. A bounded miss rules out
a tie without proving absence. An unbounded cost overflow is an error.
No margin here is a mapping probability.

For a query of length `m`, `V` byte vertices plus source, and `E` edges,
the [second search](proofs/graph-alignment.md#how-can-one-entire-walk-be-excluded)
takes O((m + 1)(V + E)) time per orientation and O(V(1 + √m)) temporary
cells. This applies even to exponentially many equal spellings. A single
global chain needs only a count check after the primary. Free ends on
that same chain can still require the full second search.

The second search stores two copies of each cell. Each copy holds
three prices for one gap line or five for two lines. It uses four
bytes per price when [every offer fits](proofs/graph-alignment.md#when-do-all-the-prices-fit-in-32-bits),
otherwise sixteen. These temporary rows are released on return.

For global near matches, a [narrow trial](proofs/graph-alignment.md#narrow-global-trials)
can save work and space. It keeps every possible tie through its price
limit. If no alternative qualifies and the requested search extends
past that limit, it releases the trial storage and repeats the search
at full width. Use `evidence().score` when the question concerns only
orientation.

## Align independent reads in order

Use `graph::batch::Aligner` with any prepared target, including `graph.dag()`
and `&graph.snapshot()?`. Here each query has its own inclusive maximum.
An explicit `None` removes the shared bound for that query.

```rust
use bitfront::{graph::batch::{Aligner, Mode, Request, Scoring}, poa::Graph};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let g = Graph::from_read(b"TTACGT")?;
    let mut a = Aligner::new(Scoring {
        mode: Mode::Infix, bound: Some(0), ..Scoring::default()
    })?;
    let scores = a.scores_against(["AC", "ZZ"], g.dag()).collect::<Result<Vec<_>, _>>()?;
    assert_eq!(scores, [Some(0), None]);
    let reads = [Request::new("AG", Some(1)), Request::new("AG", None)];
    for (index, result) in a.alignments_against(reads, g.dag()).enumerate() {
        println!("{index} {:?}", result?.map(|p| p.alignment.walk));
    }
    Ok(())
}
```

The default is global with mismatch 2 and gap price `5 + n`. Set `gap`
and optionally `second_gap` with `affine::Gap`. The other choices are
`Mode::Prefix`, `Mode::Infix`, `Mode::Overlap(free)` and
`Mode::Local { reward }`. A bound is a minimum for local and a maximum
otherwise. The same [overflow rules](#choose-what-to-align) apply.
An ordinary batch path hit is a `Placement`. A global hit starts
at the source. Each slot can independently be `Ok(None)` or an error,
including a query too short for the overlap allowances.

Use `scores_against` when you only need costs, similarities or threshold
decisions. It skips traceback. Choose `alignments_against` for cuts, walks
and edits. Both accept owned or borrowed byte strings. The calling thread
pulls one input batch at a time. It stops after 1,024 records or reaching
1 MiB of query bytes. The record that reaches or crosses the byte target
stays in the batch. Empty queries count as records. Use `set_batch_limits`
to change both limits.

Use `RAYON_NUM_THREADS` or consume the iterator inside
`rayon::ThreadPool::install`. A single worker runs serially. Small batches
can run on one worker even in a larger pool. The decision takes query
lengths and graph edges into account so a pair of expensive reads can
still run in parallel. Scratch is reused by thread index up to the
largest pool used by the aligner, with the [same retention limit](#reuse-a-worker)
for each worker.

An ordinary infix group can also share a temporary table of graph
words. The first eligible query builds it. The table requests at most
1 MiB for the whole group and is released before any result is
returned. Later groups can use a different target. See
[why sharing preserves every hit](proofs/graph-alignment.md#sharing-graph-words).

### Predict pending walk storage

A 32-byte query can delete 8,160 bytes on an 8,192-byte path. Its global
walk still holds **8,192 IDs**. The path iterator therefore works in
groups within an input batch. It finishes one group, yields its results
in input order, then starts the next only when asked. Dropping it releases
the remaining inputs and pending placements. Returned placements are yours.

`graph::batch::placement_window(dag)` gives the maximum group size in
the pool that computes the group. For `V` byte vertices and `P` workers,
budget 2 MiB of full-length walk IDs per worker, with at least one path
per worker before applying the overall cap.

```text
ids_per_worker = floor(2 MiB / size_of::<usize>())
paths_per_worker = max(1, floor(ids_per_worker / max(1, V)))
group = min(remaining inputs, 1024, P × paths_per_worker)
```

This estimates a **count**. It reserves no walks. A single larger walk
still makes progress. On a 64-bit machine with 8,192 vertices the group
holds at most 32 paths on one worker or 128 on four. For the actual
payload, count each walk's allocated capacity times `size_of::<usize>()`
plus its edit capacity times `size_of::<bitfront::Run>()`. Multiply the
largest such sum by the group size for an upper bound, including paths
in progress for one orientation. With `StrandPolicy::Both`, budget for
up to one extra path per active worker during selection. At most one
placement per query survives that comparison. Allow space for slot
headers, graph and indexes, input buffers, worker scratch, output and
any results you keep.

A different-walk stream uses `batch::alternative_window(dag)`. Halve
the ID budget above before dividing by the vertex count, retain the
minimum of one per worker and cap the group at 512. On the same 8,192
vertices a single worker now takes at most 16 queries. For a group of
`W` slots, allow at most `2W + min(P, W)` live payloads. Each slot holds
at most a primary and an alternative. An active worker may also have a
losing orientation until selection finishes. Only the current group
can hold results, even if the consumer stops reading.

`score_batch` and `align_batch` return every slot of a supplied slice
at once, regardless of iterator limits. For long streams, consume and
release one placement at a time as in the [GAF example](../examples/graph_batch.rs).
See [why the order and bound hold](proofs/graph-alignment.md#ordered-queries-on-a-fixed-graph).

## Count support on a fixed graph

Use `graph::support::Support` with the same immutable DAG for every input.
Borrow a prepared DAG, an imported `target.dag()`, or a fixed POA snapshot.
These counters are independent of progressive support. No submitted read
adds a vertex or changes a future alignment.

```rust
use bitfront::graph::{
    StrandPolicy::Both, batch::{Aligner, Mode, Scoring}, io::Target,
    support::{Filter, Support},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let t = Target::read_gfa(&b"S\tref\tGGAC\n"[..])?;
    let mut a = Aligner::new(Scoring {
        mode: Mode::Infix, bound: Some(0), ..Default::default()
    })?;
    let mut counts = Support::new(t.dag(), Both, Filter::Canonical)?;
    counts.align_stream(&mut a, ["GGAC", "GTCC", "AAAA"])?;
    assert_eq!(counts.totals().accepted, 2);
    assert!(counts.vertices().all(|v| v.matches == 2));
    assert!(counts.edges().all(|e| e.traversals == 2));
    Ok(())
}
```

`Canonical` counts the deterministic winner, so equal placements may bias
the distribution toward forward or a smaller ID. `ExcludeStrandTies`
requires `Both` and excludes equal scores, even on one walk. It uses only
the [strand comparison](#did-the-winning-strand-tie). A hit beating a
threshold miss passes.

`ExcludeWalkTies` requests a [different walk](#is-there-an-equally-good-way-through-the-graph)
on the chosen orientation or orientations. It does not require strand
evidence. `ExcludeTies` requires `Both`, tests both reasons and excludes
a paired hit **once** if either reason applies. For example, `ACT`
on the branch fixture ties on both strand and walk. Under `ExcludeTies`
both diagnostic counters increase by one and `excluded` increases by
one. A palindrome on a single chain can tie only on strand in global mode.

Use `align` for a single query and `align_batch` for a slice. They use the same accounting as `align_stream`. Read counts
are disjoint. First classify misses, then hits with no paired column
(`unpaired`), then paired exclusions, then accepted hits. Tie diagnostics
include unpaired hits when the filter tests for a tie. An unavailable
diagnostic is `None`.

Read `vertices()` and `edges()` in increasing ID and ordered-pair order.
They include zero counts and omit the source and sink. An accepted walk
visits every charged ID once. Matches and mismatches observe bases.
Deletions visit without observing a base. The directed edges are consecutive
IDs on that walk, including through a deletion and across an insertion.
The preceding cut, free flanks and inserted query bytes add no visits.

Already have placements? Use `observe_forward` for legacy forward results.
For strand-aware results, pass the full original query, the optional
winner and any required strand evidence to `observe`. Use `observe_walks`
with a `WalkResult` for a walk filter. For `ExcludeTies`, pass a report
from `.evidence().alternatives()`. Missing comparisons are errors even
on a miss. Supply each result once.
Use the same query, graph, scoring and threshold for a result and its
evidence. [Checked replay](graph-formats.md#gaf-placements) validates
structure and labels for both witnesses, including excluded hits.
Support also requires coalesced runs. If you supply both comparisons
separately with `observe_parts`, the competitor's strand must have
qualified with an exact score between the winner and competitor,
including either endpoint. Replay cannot establish
optimality or prove that the caller paired the right inputs. Integrated
operations consume the required results directly, with no replay or
repeat of the primary alignment.

Counters and their sorted index take O(V + E) space. Input batches and
[placement groups](#predict-pending-walk-storage) use the ordinary limits
unless a walk filter calls for the smaller two-witness groups.
Counters are checked 64-bit values. A rejected observation changes nothing.
An input error leaves the valid prefix counted and reports a zero-based
index in this call. Use `clear` to reset the table or `merge` to combine
disjoint observations with matching policies on the same DAG instance.

## Grow the graph

For an ordered batch, `Graph::from_reads` takes any iterator of reads. Provide at least one read. A read may be empty. The first read seeds the graph. Each subsequent read is added globally with the same single-affine worker. Querying a borrowed `graph.dag()` or an owned `graph.snapshot()?` with any objective leaves the reads, topology and counts unchanged.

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

## Choose a batch order

If the first read is arbitrary, you can choose the backbone and the
order of additions from the full batch. This can change which byte
strings the graph can spell. Make this choice when you build the
graph. Choosing a consensus later leaves its structure unchanged.

```rust
use bitfront::{graph::Aligner, poa::{ConsensusMethod, TemplateReads}};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut reads = TemplateReads::default();
    for read in ["AAC", "ABCC", "CABC"] {
        reads.push(read.as_bytes())?;
    }
    let mut a = Aligner::new(2, 2, 1)?;
    let mut g = reads.build_diverse(&mut a)?;
    let c = g.consensus_with(ConsensusMethod::Robust)?;
    assert_eq!(c.sequence, b"ABC");
    assert_eq!(g.consensus_from_walk(&c.walk)?, c);
    assert_eq!(g.paths().next().unwrap().len(), 3);
    g.add(&mut a, b"ABC")?;
    assert_eq!(g.paths().len(), 4);
    Ok(())
}
```

`build_diverse` sorts by length, bytes and input index, taking the
lower median as the seed. It adds the other reads in decreasing order
of unit edit distance from the seed. Equal distances use ascending
bytes and then input index. This fixes the construction order of the
byte strings for a given multiset. A distant outlier added early can
create misleading branches. Call `Graph::from_reads` to control the
order yourself.

The aligner sets the prices for each addition. You can change them
independently of the order. With `(2, 2, 1)` a gap of length k costs
`2 + k`, so opening a gap is cheaper than with `(2, 5, 1)`. Short gaps
can separate shifted copies. Too many gaps can split a shared stretch.
If you expect isolated changes, `(2, 1, 2)` charges `1 + 2k` and can
distort long gaps.

The batch holds 1 to 512 reads, at most 18,432 bytes each and 131,072
bytes in total. It takes a copy of each read. Ordering costs two sorts
and one unit distance per read. The graph stores each path once.
Node IDs reflect construction order. Paths and MSA rows retain **input
order**, including empty and duplicate reads. A selector or estimate
that consults those paths in order can still depend on the input order.
Further calls to `add` append normally.

## Estimate a template

Use `bitfront::estimate_template` when the goal is to recover one byte
string and a supported path would be too restrictive. The returned
`Vec<u8>` has no walk, support or confidence score. For a path you
can replay, [select a consensus](#choose-a-consensus).

```rust
use bitfront::{estimate_template, graph::Aligner, poa::{ConsensusMethod, Graph}};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let reads = ["AA", "AB", "BC", "CC"];
    let word = estimate_template(reads)?;
    assert_eq!(word, b"AC");

    let g = Graph::from_reads(reads, &mut Aligner::new(2, 5, 1)?)?;
    assert_eq!(g.estimate_template()?, word);
    assert_eq!(Aligner::new(1, 0, 1)?.score(&word, g.dag())?, 1);
    let c = g.consensus_with(ConsensusMethod::Robust)?;
    assert_eq!(g.consensus_from_walk(&c.walk)?, c);
    Ok(())
}
```

The graph cannot spell `AC` here. Its closest complete path is one
edit away. Neither call adds the estimate to the evidence. For the
two reads `A` and `B`, the estimate is `A` in that order and `B` in
reverse order. Neither observation can resolve the ambiguity alone.

Supply at least one read, in a common orientation. Every byte is
literal, including a dash and zero. Empty reads and duplicates count.
The function collects observations up to the [limits](#work-and-limits)
and builds a temporary progressive graph. The first read seeds the
graph. Later reads align with mismatch 2 and gap cost 5 + length.
For other construction prices or a fallible input stream, start with
`bitfront::poa::TemplateReads::default()`, `push` each byte slice and
call `estimate(&mut aligner)`. For an existing graph,
`Graph::estimate_template` uses its paths in recorded order.

The result is the draft from steps 1 and 2 of [Robust](#robust-consensus).
It still uses columns, the incoming walk, a supported baseline and
sometimes intermediate projections. It skips the final projection and
choice of walk. Unanimous reads retain their shared spelling. If the
model forms no new word, the current spelling stands. Outside the
detailed model's domain the supported baseline stands. If a revision
stops with a draft and a different retained walk, the estimate gives
the draft. Shared errors, repeats and multiple underlying strings can
make it unreliable.

An empty stream returns `ConsensusError::NoReads`. Graph errors other
than storage failure return `ConsensusError::Construction`. The same
hard limits and storage errors apply to the draft and robust selection.
Collecting the reads takes O(N + B) extra space and building the
temporary graph charges every addition. Reusing an existing graph
avoids rebuilding it.

### Fit with several workers

The default calls use one thread. For longer inputs with many reads,
`poa::TemplateEstimator` can share the fitting work across observations.
Create the pool once for a series of calls. Construction, projection and
final selection stay ordered. The estimator retains no graph or previous
answer. It preserves the order of floating-point sums and the supported
walk's ties.

```rust
use bitfront::{graph::Aligner, poa::{Graph, TemplateEstimator}};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let estimator = TemplateEstimator::with_threads(4.try_into()?)?;
    let reads = ["AA", "AB", "BC", "CC"];
    let bytes = estimator.estimate_template(reads)?;
    let graph = Graph::from_reads(reads, &mut Aligner::new(2, 5, 1)?)?;
    assert_eq!(bytes, estimator.estimate_graph(&graph)?);
    let supported = estimator.robust(&graph)?;
    assert_eq!(graph.consensus_from_walk(&supported.walk)?, supported);
    Ok(())
}
```

Use `estimator.estimate_batch(&batch, &mut aligner)` with a
`TemplateReads` collection and custom prices. For a diverse build,
call `estimate_graph` or `robust` on the graph you built. Each pass uses
at most eight workers and can use fewer for small inputs or large tables.
Each worker may need its own temporary rows, edit scores and counts.
Starting a pool can cost more than the work for a small batch. If other
tasks already occupy the cores, waiting for workers can slow even a large
fit. Start with serial calls when processing several batches concurrently.
Use serial calls on platforms without thread support. A failure to create
a requested pool returns an I/O error.

## Choose a consensus

A progressive graph retains more than the frozen alignment target.
`paths()` gives one stable node ID per input byte in read order. Use
`node(id)` for the byte, its column and how many reads visit it.
`columns()` lists the column IDs in alignment order. Node and column IDs
stay valid through additions, even when their ranks move. `edges()` gives
one `Edge { from, to, support }` per observed transition, in unspecified
order. This includes both ends of each read. Empty reads count toward
the direct edge. Duplicates count again. A snapshot keeps the labelled
DAG and loses the votes, alignment columns and history.

Choose once the graph is built. All rules leave it unchanged. The owned
`Consensus` contains the literal `sequence`, byte-node `walk`, original
`edge_support` from source through sink and their checked `u128` sum,
`total_support`. A walk of length K has K + 1 counts. A supported walk
can recombine reads. Its existence says nothing about whether it recovers
an unknown original.

| Rust choice | Rule |
| --- | --- |
| `consensus()` or `consensus_with(ConsensusMethod::Incoming)` | Start at zero. At each destination, including the sink, prefer the largest incoming count, then the greater accumulated count at the predecessor, then the smaller stable predecessor ID. Accumulate only along the winner. |
| `ConsensusMethod::HeaviestPath` | Maximize summed counts over the entire walk, including both endpoint edges. |
| `ConsensusMethod::Weighted(settings)` | Keep edges with at least `min_edge_support` traversals, even at the endpoints. Maximize the sum of `edge_weight * edge.support + node_weight * destination.support`. The sink contributes no node term. |
| `ConsensusMethod::Robust` | [Estimate a single word](#robust-consensus) from the read paths and choose a supported walk. [Size limits](#work-and-limits) apply. |

`ConsensusWeights::default()` sets the edge weight to 1, node weight
to 0 and minimum to 0, matching `HeaviestPath`. Weights are signed
`i64`, the minimum is a `usize`. With mismatch 2 and a length k gap
costing 5 + k, add `A, A, A, BCD, BCD` in that order. Incoming picks
`A` on the final edge (3 versus 2). Heaviest picks `BCD` (4 × 2 beats
2 × 3). Positive scores can also reward a long insertion on a minority
of reads. Raising the minimum to 3 leaves `A`. At 4 no walk qualifies.

```rust
use bitfront::{graph::Aligner, poa::{ConsensusMethod, ConsensusWeights, Graph}};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut a = Aligner::new(2, 5, 1)?;
    let g = Graph::from_reads(["A", "A", "A", "BCD", "BCD"], &mut a)?;
    let w = ConsensusWeights { min_edge_support: 3, ..Default::default() };
    let filtered = g.consensus_with(ConsensusMethod::Weighted(w))?;
    let squared = g.consensus_by(|e| Some((e.support as i128).pow(2)))?;
    assert_eq!(filtered, squared);  // A wins 18 to 16
    assert_eq!(squared.total_support, 6);
    let longest = g.paths().rev().max_by_key(|p| p.len()).unwrap();
    assert_eq!(g.consensus_from_walk(longest)?.sequence, b"BCD");
    Ok(())
}
```

### Robust consensus

Try `Robust` when the reads are noisy copies of one unknown byte string.
It uses the recorded paths to estimate the original and returns a
supported walk. In this example the reads contain two, three and four
copies of `A`. The heuristic selects `AAA`, but the reads alone cannot
establish the original run length.

```rust
use bitfront::{graph::Aligner, poa::{ConsensusMethod, Graph}};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut a = Aligner::new(2, 5, 1)?;
    let g = Graph::from_reads(["AAA", "AA", "AAAA"], &mut a)?;
    let c = g.consensus_with(ConsensusMethod::Robust)?;
    assert_eq!(c.sequence, b"AAA");
    assert_eq!(c.edge_support, [1, 2, 3, 3]);
    assert_eq!(c.total_support, 9);
    assert_eq!(c, g.consensus_from_walk(&c.walk)?);
    Ok(())
}
```

The [selector](../src/poa/consensus/robust.rs) reads the observations
back from the graph, including duplicates and empty reads. It keeps
their order and gives each one a vote. No training file, quality
scores, reference word or expected length is needed.

1. Start with the walk chosen by the incoming-edge rule. Use the balance
   between length differences and edits to choose a second supported
   answer. The possibilities include a signed edge vote, equal-position
   plurality, matching contexts in both directions and iterative edits
   to a draft.
2. For smaller inputs, use repeated differences between reads to decide
   whether to refine that draft. Compare explanations such as an extra
   interval, dispersed changes and a different number of repeat copies.
   Where applicable, fit rates from the reads and compare alternatives
   by summing the probabilities of alignments in a band. The fit may
   decline a change.
3. [Project a draft](proofs/consensus.md#what-does-a-projection-guarantee)
   onto the existing DAG with global unit edit prices. Use support to
   distinguish some equally close walks. The final choice also checks
   disagreement with the reads and the two earlier answers. It may
   retain an earlier walk or combine parts at shared nodes. Report
   the original graph counts in every case.

There is no single additive objective or minimum total distance
guarantee. For `AA, AAB, BAA` in that order at the default prices,
`Robust` combines edges into `AAA` even though `AA` costs fewer edits
to the three reads. Correlated errors, ambiguous shifts, low coverage
and mixtures can all mislead the estimator. Reordering reads can
change the graph and the result. To reproduce a selection, record
the version, input order and construction prices. The heuristic can
evolve, and close likelihoods can be sensitive to floating-point math.

#### Work and limits

For N reads, B input bytes, V byte nodes and E edges, reading the
observations costs O(N + B). A draft of length D can take
O((D + 1)(B + N)) time for a pass of pairwise comparisons and
O((D + 1)(V + E)) for a projection. There can be many passes.
The basic fit uses up to ten iterations. A band of width W stores
O((D + 1)W) forward values per active read when scoring edits.
Likelihood alone needs two rows plus O(D) scales and offsets.
The secondary projection
stores a band of at most (D + 1)V four-byte traceback entries plus
O(D + V + E) workspace.
Repeat fits, local edits and disagreements between alternatives
can add substantially to these costs. There is no enumeration of all
walks or full read-by-read distance matrix. Repeated calls redo the
work. Keep the owned result to reuse it.

* At most 512 reads, 131,072 total bytes, 18,432 bytes in a read,
  incoming path, baseline answer or final draft, and 32 million cells
  in N times the column count.
* V times (length + 1) is limited to 300 million for reads, incoming
  and projected words. The final draft reserves four more rows.
  Intermediate length checks include 18,432 for the initial aligned
  draft and 32,768 for edit batches.
* The more detailed models apply only up to 128 reads, eight distinct
  byte values, L ≤ 16,384 and V × L ≤ 160 million, where L is the
  greater of the longest read and the incoming length. Outside this
  range the method uses its second supported answer. The signed
  projection tie rule applies only at a positive edit price when
  (D + 1)(V + 1) is at most 24 million, before narrowing the band.

Exceeding a hard limit returns `ConsensusError::RobustLimit` with the
resource and limit. An allocation or count failure returns
`ConsensusError::InputTooLong`. Neither condition returns a substitute
answer. The graph remains usable, including with `consensus()`.

### Supply a score or a walk

`consensus_by` asks for `Option<i128>` on each `Edge`. Use `None` to
exclude it. Use `g.node(e.to)` to inspect the destination or look up an
external value by `(e.from, e.to)`. `try_consensus_by` accepts
`Result<Option<i128>, E>` and reports the caller error and failing edge.
Destinations follow `g.dag().nodes()` then the sink, with predecessors
in decreasing stable ID order. Each edge is scored once, even at
unreachable predecessors, until an error. Make scores deterministic
for repeatable results. Caller arithmetic is the caller's responsibility.

All additive rules use checked signed 128-bit totals. Zero and negative
scores participate normally. Equal totals favor the smaller predecessor
ID, recursively from sink to source, even for identical spellings. An
empty walk wins an additive tie because the source has ID zero.
`ConsensusError::ScoreOverflow` stops selection on an overflowing weight
calculation or prefix offer from a reachable predecessor, even a losing
offer. `NoPath` means no eligible complete walk. These methods take
O(V + E) work and scratch for V byte nodes and E edges, plus any caller
work. `InputTooLong` reports a size, allocation or raw-count failure.
`consensus()` retains its original graph error type.

For history-dependent rules, give `consensus_from_walk` the exact byte IDs
in forward order, excluding `SOURCE` and `SINK`. An empty slice requires a
direct edge. Unknown IDs, endpoints, repeats, excessive length and missing
edges are errors. Positions start at zero and the final step has position
K. Validation checks the actual pairs in O((K + 1) log(E + 1)) time and
allocates O(K + 1) space for the result. A bare ID is meaningful only in
this graph. Validation cannot detect a different origin or an earlier
version when the same numbers still form a walk. Current counts apply.
No selector substitutes another path on failure.

Run `cargo run --no-default-features --example consensus` for a
[longest read, linked choices and custom scores](../examples/consensus.rs).
See [why a single edge score cannot express every linked choice](proofs/consensus.md)
and the [Python examples](python.md#customize-consensus).

## Reuse a worker

A worker can handle a different DAG or cutoff on every call, including after an error. It selects an algorithm automatically. Use a score call to avoid recording traceback history.

For global, prefix and infix costs, a wavefront follows cheap edits and exact matches along chains. Packed dynamic programming processes many query positions together. When an infix has many possible starts, the worker can also check short words near the query end to decide whether to proceed with the wavefront. A trial that declines or exhausts its resources gives way to dynamic programming with the original cutoff. The worker may first [try a narrower table](proofs/graph-alignment.md#which-cells-can-a-narrow-trial-skip), because many alignments that need too many edits for a wavefront still have a small price. Wide scalar prices cover the remaining cases. The [worked example on a fork](proofs/graph-alignment.md#an-exact-restart-on-a-fork) shows how a retry preserves the walk at an inclusive cutoff. For infix alignment, [a length bound](proofs/graph-alignment.md#which-infix-starts-can-be-skipped) can rule out some starting cuts before the search.

For long global queries with one gap price line, the worker can
[narrow each strip](proofs/graph-alignment.md#how-far-can-the-next-strip-move)
using prices on the preceding row. A jump across many vertices can
take just one step. The bound accounts for such jumps and for gaps
that have already paid their opening.

For a whole query inside a much larger graph, the worker can
[look for matching words](proofs/graph-alignment.md#how-can-words-cover-every-free-start)
along all paths, including words that cross joins. It tries a smaller
table only when it can keep every placement within the trial price,
including tied copies. With [two distant regions](proofs/graph-alignment.md#how-can-two-distant-placements-compete)
the worker compares prices and end IDs before recovering a single
path. Repetitive inputs, a partial search or a failed trial can send
the query straight to the full table.

For a prefix, infix or two-piece global retry after a wavefront, the worker can [go straight to the full table](proofs/graph-alignment.md#one-narrow-trial-after-a-wavefront). It looks for stretches of the query whose eight-byte words are missing from a sample of the graph. This estimate can be wrong in either direction. It only affects how much work the worker does. A score or a cutoff miss still requires an exact calculation.

Each wavefront also checks the [remaining length after a jump](proofs/graph-alignment.md#can-a-free-match-lead-to-an-unaffordable-jump) between chains. When a caller limit fits the trial budget or two gap prices are active, the worker checks inside chains too. An open insertion can continue without paying twice for its opening. A new gap may still be cheaper on a different line. [The examples](proofs/graph-alignment.md#how-much-can-an-open-insertion-save) show why both choices matter. The same lengths help [size the diagonal tables](proofs/graph-alignment.md#how-wide-should-a-diagonal-table-be). Even a zero cutoff can need several diagonals when paths have different lengths.

Overlap and local alignment use full-width dynamic programming. Packed strips handle suitable requests. They can divide scores by a common factor, then restore the original units before checking a threshold. The worker returns to wide rows when fees or results exceed the packed range. A clipped query can start after an expensive row, and a local match can finish before the last row. These modes therefore skip the wavefront, whole-query masks and whole-query stopping tests.

For `m` query bytes, `V` byte vertices and `E` edges, preparation with `Dag::new` or `DagBuilder` costs O((V + E) log(V + E)) time and O(V + E) space once. Alignment takes O((m + 1)(V + E)) time in the worst case. Dynamic programming uses O(V + 1) working space for scores and O((V + 1)(1 + √m)) for traceback, plus the owned answer. A wavefront trial has bounded temporary tables and prepares chains in O(V + E) time and space on eligible graphs.

Each worker retains at most 2 MiB of requested cell storage between calls. Temporary tables and the returned alignment can need more. A packed score works on 64 rows at once but keeps only the vertices that later edges can still read. On a graph with more than a few hundred vertices this usually takes less memory than two wide rows. It can take more on a small graph or if an edge skips far ahead in topological order. If the allocator refuses the packed workspace, the worker can still score with two wide rows. See [how much space a score needs](proofs/graph-alignment.md#how-much-space-does-a-score-need) for a worked example.
