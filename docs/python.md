# Python alignment and search

Install with `python -m pip install bitfront` or `uv add bitfront` on standard CPython 3.11 or newer. To build from a checkout, run `python -m pip install ./bitfront-py` from the repository root with Rust 1.91.1 or newer.

The x86-64 wheels hold two builds and use the AVX2 one when the processor supports it. Set `BITFRONT_BASELINE=1` before starting Python to use the other. Scores are the same. Pairwise tie choices can differ. Graph tie choices are stable. A build from source targets the oldest processors unless you set `RUSTFLAGS="-C target-cpu=native"`.

Use `bytes` for arbitrary data, including NULs, or ASCII `str`. You can mix the two. Encode other text yourself: coordinates count **bytes**, not Unicode characters. Pairwise alignment compares bytes literally, including case. Ranges are zero-based and exclude the end.

## Stream independent pairs

```python
import bitfront as bf

pairs = zip(["ACGT", "TT", b"\xff\0"], ["ACG", b"CC", b"\xff\0"], strict=True)
scores = bf.distance_iter(pairs, max_distance=1)
assert list(scores) == [1, None, 0]
```

Each item is a `(query, target)` pair. With `reference=`, supply **queries only**: the reference is always the target and is shared across the whole iterator.

```python
import bitfront as bf

reference = b"TTACGATACGG"
reads = (read for read in ["ACGTAC", b"CCCC", "ACGATAC"])
for index, hit in enumerate(bf.align_iter(reads, reference=reference, mode="infix", max_distance=1)):
    if hit is not None:
        print(index, hit.target, hit.cigar)
# 0 (2, 9) 3=1D3=
# 2 (2, 9) 7=
```

Every pairwise iterator yields exactly one score (`int`) or path (`Alignment`) per valid input, in order. A cutoff miss yields `None` in its own slot. All bounds are inclusive. Score iterators skip traceback.

| Score iterator | Path iterator | Scoring keywords |
| --- | --- | --- |
| `bf.distance_iter` | `bf.align_iter` | `mode="global", max_distance=None` |
| `bf.local_score_iter` | `bf.local_align_iter` | `min_score=0` |
| `AffineAligner.score_iter` | `AffineAligner.align_iter` | `mode=None, max_score=None, free_ends=None` |
| `LocalAligner.score_iter` | `LocalAligner.align_iter` | `min_score=0` |

Each of these accepts `pairs` first, then keyword-only scoring options and `reference=None, batch_size=1024, batch_bytes=1048576`. The input can be a list, a generator or any other iterable. A bare `bytes` or `str` is not a collection of records. To stream one query over many targets, use `bf.distance_iter((query, t) for t in targets)`. For a complete list instead, `distance_many(query, targets, ...)` and `align_many(query, targets, ...)` consume all targets up front.

## Choosing a score

For a single pair, use `distance(query, target, ...)` for the minimum edit count, `locate(...)` for the score and ranges without a path, or `align(...)` for a path. Each edit costs one. `max_distance` limits edits. The [four modes](../README.md#choosing-an-alignment-mode) consume the whole query and align it to the full target (`global`), its beginning (`prefix`), its end (`suffix`) or any substring (`infix`).

For affine penalties, `AffineAligner(mismatch, gap_open, gap_extend, *, second_gap=None)` minimizes cost. A gap of length `n` costs `gap_open + n * gap_extend`, including extension on the first byte. With `second_gap=(open, extend)` each whole gap uses the cheaper formula. Use `max_score` to cap cost. Omit `mode` for global alignment or pass `free_ends=(query_prefix, query_suffix, target_prefix, target_suffix)` **instead of** `mode` for overlap alignment. Each allowance must fit the corresponding input in every pair.

```python
import bitfront as bf

aligner = bf.AffineAligner(4, 1, 3, second_gap=(4, 1))
pairs = [("ACGTAC", "ACG!!!TAC"), ("ACGTAC", "ACGTAC")]
assert list(aligner.score_iter(pairs, max_score=7)) == [7, 0]
overlap = aligner.align("TTACGT", "ACGTAA", free_ends=(2, 0, 0, 2))
assert (overlap.query, overlap.target, overlap.cigar) == ((2, 6), (0, 4), "4=")
```

Local alignment maximizes similarity between substrings of **both** inputs. `local_score`, `local_locate` and `local_align` give +2 per match, −1 per mismatch and −2 per gap byte. `LocalAligner(reward=2, mismatch=1, gap_open=0, gap_extend=2, *, second_gap=None)` lets you change these scores and use one or two affine gap costs. Reward, mismatch cost and extension costs must be positive; openings can be zero. Both aligner classes also offer `score`, `locate` and `align` on one pair.

```python
import bitfront as bf

local = bf.LocalAligner(2, 4, 1, 3, second_gap=(4, 1))
assert list(local.score_iter(["ABCDWXYZ", "QQ"], reference="ABCD!!!WXYZ", min_score=9)) == [9, None]
assert bf.local_score("AA", "TT") == 0  # empty optimum
assert bf.local_score("AA", "TT", min_score=1) is None
```

## Read the path and its statistics

`Location` and `Alignment` have `score`, `query` and `target`. `Alignment` also has an extended `cigar`, an unweighted `edits` count and a read-only `stats` property. `stats` computes and caches an immutable `AlignmentStats` only on first access. The result owns its path; it does not need the original sequences or the iterator. Tied optima can have different spans, CIGARs and statistics. Counts describe the path actually returned.

```python
import bitfront as bf

hit = bf.local_align("xxABCDEFy", b"zABC!DEFww")
assert (hit.score, hit.cigar, hit.edits) == (10, "3=1D3=", 1)
s = hit.stats
assert (s.matches, s.aligned_columns, s.gap_opens) == (6, 7, 1)
assert s.identity == 6 / 7
assert (s.query_coverage, s.target_coverage) == (6 / 9, 7 / 10)
```

| Fields | Definition |
| --- | --- |
| `matches`, `mismatches` | Columns marked `=` and `X`. |
| `insertions`, `deletions` | Query-only bytes (`I`) and target-only bytes (`D`). |
| `edits`, `aligned_columns` | Mismatches plus inserted and deleted bytes; all these plus matches, respectively. |
| `insertion_runs`, `deletion_runs`, `gap_opens` | Contiguous runs of each gap kind and their sum. Switching direction starts a new gap. |
| `identity` | Matches divided by aligned columns, including gap columns. |
| `query_coverage`, `target_coverage` | Length of the corresponding aligned range divided by the **full** input length, including any free ends. |

Ratios are fractions, or `None` for a zero denominator. An empty local optimum between two nonempty strings has zero coverage on each side and undefined identity.

## Align reads to a graph

Use a `DagBuilder` to connect sequences. This graph spells `ACTT` and `AGTT`. The builder assigns an ID to each byte in call order, starting at 1. Every root and leaf connects to its respective endpoint automatically.

```python
import bitfront as bf

b = bf.DagBuilder()
head = b.sequence("A")
c = b.sequence("C")
g = b.sequence(b"G")
tail = b.sequence("TT")
for middle in (c, g):
    b.connect(head, middle)
    b.connect(middle, tail)
dag = b.build()

a = bf.GraphAligner(2, 5, 1)
assert tail.ids == [4, 5]
assert a.score("AGTC", dag, max_score=1) is None
bounded = a.align("AGTC", dag, max_score=2)
assert bounded is not None and bounded.cigar == "3=1X"
hit = a.align("GT", dag, mode="infix")
assert (hit.start_cut, hit.end_cut, hit.walk) == (1, 4, [3, 4])
assert (hit.query, hit.cigar) == ((0, 2), "2=")
```

- `sequence` takes nonempty bytes or ASCII text. Call `allow_empty()` to include a direct empty path. With no sequences, the empty path is the only one. `build()` consumes the builder and reports invalid connections or sequences as `ValueError`.
- To specify IDs and edges directly, use `Dag(nodes, edges)`. Both inputs can be iterators. Nodes are pairs of ID and integer byte value. Edges are pairs of IDs, including the edges from `Dag.SOURCE` and to `Dag.SINK`. `dag.nodes()` and `dag.edges()` return copies in this format.
- Use a prepared `Dag`, a `PoaGraph` or its `snapshot()`. Alignment leaves the target unchanged.
- `GraphAlignment.query` is the charged half-open byte range in the original query. `walk` lists the graph IDs consumed, including deletions. `start_cut` names the vertex before the first consumed byte or `Dag.SOURCE`. `end_cut` names the last consumed vertex. An empty walk has equal cuts. IDs can decrease along a path. Use `len(hit.walk)` for the graph length.
- `runs` gives coalesced `(operation, length)` pairs. The extended `cigar` uses `=` and `X` for equal and unequal pairs, `I` for a query byte and `D` for a graph byte. It excludes skipped flanks. See [ties and cuts](graph.md#read-the-result).

### Choose an objective

| You want | Worker and arguments | Which bytes are charged? |
| --- | --- | --- |
| Complete alignment | `GraphAligner`, default or `mode="global"` | Whole query and whole path |
| A prefix | `GraphAligner`, `mode="prefix"` | Whole query and a path from the source |
| An infix | `GraphAligner`, `mode="infix"` | Whole query and a path interval |
| Overlapping ends | `GraphAligner`, `free_ends=(qp, qs, gp, gs)` | Anchored ranges within explicit limits |
| An internal match | `GraphLocalAligner` | Any query range and any interval on the same path |

`GraphAligner(mismatch, gap_open, gap_extend, *, second_gap=None)` minimizes cost. A gap of positive length `n` costs `gap_open + n * gap_extend`. With `second_gap=(open, extend)`, take the cheaper price for the entire run. `score` skips traceback. Both methods return `None` above the inclusive `max_score`. Omitting the limit requests the optimum and raises `OverflowError` if the cost exceeds the machine maximum.

```python
from bitfront import GraphAligner, PoaGraph

cost = GraphAligner(15, 0, 3, second_gap=(4, 1))
q = b"ABxxxxxCD"
for mode, text, cut in [("prefix", "ABCDZZ", 0), ("infix", "ZZABCDZZ", 2)]:
    g = PoaGraph(text)
    hit = cost.align(q, g, mode=mode, max_score=9)
    assert hit is not None
    assert (hit.score, hit.start_cut, hit.cigar) == (9, cut, "2=5I2=")
    assert hit.runs == [("=", 2), ("I", 5), ("=", 2)]
    assert cost.score(q, g.snapshot(), mode=mode, max_score=8) is None
```

### Clip an overlap

Pass `free_ends` without a mode. The tuple bounds the skipped query prefix, query suffix, graph prefix and graph suffix in bytes. Each query allowance must fit the query or the call raises `ValueError`. Supplying a mode together with allowances also raises `ValueError`. Graph allowances can exceed the longest spelling.

At least one input must start at its beginning and at least one must reach its end. Freeing the whole query prefix and the whole graph suffix can admit a zero-cost empty alignment. To require query coverage, keep the two query allowances summing to less than its length. To require graph coverage, do the same for the shortest spelling. See [how to bound an overlap](graph.md#bound-an-overlap).

```python
from bitfront import GraphAligner, PoaGraph

a = GraphAligner(2, 3, 1)
g = PoaGraph("ACGTAA")
left = a.align("TTACGT", g, free_ends=(2, 0, 0, 2), max_score=0)
assert left is not None and (left.query, left.cigar) == ((2, 6), "4=")
right = a.align("ACGTAA", PoaGraph("TTACGT"), free_ends=(0, 2, 2, 0))
assert (right.query, right.start_cut, right.end_cut) == ((0, 4), 2, 6)
hit = a.align("GATTACA", PoaGraph("TTAGCAGGG"), free_ends=(2, 0, 0, 3))
assert (hit.score, hit.cigar) == (4, "3=1D2=")
```

### Find the highest similarity

`GraphLocalAligner(reward=2, mismatch=1, gap_open=0, gap_extend=2, *, second_gap=None)` earns a positive reward per match and subtracts mismatch and whole-gap penalties. Mismatch and extension costs must be positive. Opening can be zero. Both `score` and `align` take an inclusive `min_score`. A higher minimum can reject a hit. Similarity overflow raises `OverflowError` even with a minimum.

```python
from bitfront import Dag, GraphLocalAligner, PoaGraph

a = GraphLocalAligner()
dag = PoaGraph("zABC!DEFww").snapshot()
hit = a.align("xxABCDEFy", dag, min_score=10)
assert hit is not None and (hit.score, hit.query) == (10, (2, 8))
assert (hit.start_cut, hit.walk, hit.end_cut) == (1, list(range(2, 9)), 8)
assert hit.cigar == "3=1D3="
assert a.score("xxABCDEFy", dag, min_score=11) is None
empty = a.align("?", dag)
assert (empty.score, empty.query, empty.walk, empty.runs) == (0, (0, 0), [], [])
assert empty.start_cut == empty.end_cut == Dag.SOURCE
```

### Select a DNA query strand

Both graph workers accept `strand=` on `score`, `align` and all their
`_iter` and `_many` variants. Omit it or pass `None` to keep forward
comparison and integer scores. An explicit `"forward"`, `"reverse"` or
`"both"` returns `GraphScore` for a score hit. A miss stays `None`. Path
calls always return `GraphAlignment` on a hit.

```python
import bitfront as bf

dag = bf.Dag.from_gfa("S\tref\tGGAC\n")
a = bf.GraphAligner(2, 5, 1)
reads = [b"GTCC", "GGAC", "AAAA"]
scores = a.score_iter(reads, dag, strand="both", bounds=[0, None, 0])
assert [(s.strand, s.score) if s else None for s in scores] == [("-", 0), ("+", 0), None]

local = bf.GraphLocalAligner()
q = "TTTGTCCA"
hit = local.align(q, dag, strand="both", min_score=8)
assert hit is not None and (hit.strand, hit.score) == ("-", 8)
assert (hit.query, hit.oriented_query) == ((3, 7), (1, 5))
assert (hit.oriented_slice(q), hit.cigar) == (b"GGAC", "4=")
assert dag.gaf("read", q, hit) == "read\t8\t3\t7\t-\t>ref\t4\t0\t4\t4\t4\t255\tcg:Z:4=\tNM:i:0\n"
```

`"forward"` accepts arbitrary bytes. `"reverse"` uses the reverse
complement. `"both"` takes the lower cost or higher local similarity,
preferring `"+"` on ties. Reverse and both require DNA IUPAC letters in
the whole input. They preserve ASCII case and compare literally, so `N`
matches only `N`. A byte such as U raises `ValueError` with its original
byte offset. A stream adds the zero-based item index after yielding the
valid prefix. Invalid policies fail before the input is opened.
An unrepresentable unbounded cost, local score overflow or failed
checked buffer reservation on either orientation raises `OverflowError`.
As in ordinary calls, a cost above an explicit maximum gives a miss.

Supply `free_ends` in original read order. Only query allowances swap
on the reverse solve. For `"-"`, `oriented_query` indexes the full reverse
complement. `oriented_slice(q)` gives the charged bytes in edit order.
The walk, cuts, runs and CIGAR follow the forward graph on either strand.
Pass the full original read to [GAF export](#exchange-graphs-and-write-gaf).
The [runnable example](../examples/graph_strands.py) checks the emitted
bytes and illustrates the typed score results.

## Stream queries against one graph

`GraphAligner` and `GraphLocalAligner` both provide `score_iter` and
`align_iter`. Each returns one item per read, with `None` for a miss.
`score_many` and `align_many` collect the same stream into a list.
Only the iterators let you use earlier results if a later query fails.

```python
import bitfront as bf

a = bf.GraphAligner(2, 5, 1)
g = bf.PoaGraph.from_reads(["AC", "AGC", "AC"], a)
target = g.snapshot()
reads = (q for q in ["AC", "AGC", "TT"])
assert list(a.score_iter(reads, target, max_score=0)) == [0, 0, None]
hits = a.align_many(["AC", "AGC"], target)
assert [hit.cigar for hit in hits] == ["2=", "3="]
assert a.score_many(["TT", "TT"], target, bounds=[0, None]) == [None, 4]
local = bf.GraphLocalAligner()
assert list(local.score_iter(["AC", "AC"], g, bounds=[4, 5])) == [4, None]
```

Use the scalar `mode` or `free_ends` keywords and one shared `max_score`
or local `min_score`. Alternatively pass `bounds=` with one inclusive
threshold or `None` (unbounded) per read. Short and long bound streams
raise `ValueError` at the first unmatched index. Only one surplus bound
is read to diagnose a long stream.

A `Dag` is shared. For a `PoaGraph` the call takes one independent
snapshot before opening the iterators. Even if the generator adds reads
between yields, every query sees the starting graph. Reuse a snapshot
across calls to avoid that copy. Each stream has its own native workers.
The caller pulls up to `batch_size=1024` reads, stopping once it has
at least `batch_bytes=1048576` query bytes. It includes the whole read
that crosses the target. Empty reads still count. Set `batch_size=1`
to minimize generator read-ahead. Set `RAYON_NUM_THREADS` before starting
Python to limit native workers. One worker runs serially. The native
operation can also run small batches serially.

Choose `score_iter` to skip traceback. With `align_iter` a short read
can have a long walk, including every deleted graph byte. The iterator
pulls an input batch, then computes paths in [bounded groups](graph.md#predict-pending-walk-storage).
For 8,192 vertices on a 64-bit host this allows up to 32 pending paths
on one worker or 128 on four. With `strand="both"`, a worker can hold
a second path while selecting the winner. A single path can exceed the
2 MiB estimate per worker. Dropping the iterator cancels uncomputed
groups. Use each result immediately to keep memory low. Both `align_many` and
`list(align_iter(...))` retain every returned walk and edit script.

```python
for i, hit in enumerate(a.align_iter((b"AC", b"AGC"), target, batch_size=32)):
    if hit is not None:
        print(i, hit.score, hit.cigar)
```

See [pull limits and errors](#pull-limits-workers-and-errors) for the
GIL boundary, error indices and cancellation.

## Compare strands and walks on a fixed target

Create a `GraphEvidence` view when you need extra information. It holds a
`Dag` by reference and takes a single snapshot of a `PoaGraph` at creation.
Use `view.target` to access the exact immutable graph. The view fixes the
scoring, strand and optional shared threshold. Creating it runs no
alignment and creates no counters.

```python
import bitfront as bf

dag = bf.Dag.from_gfa(
    "S\ta\tA\nS\tc\tC\nS\td\tC\nS\tt\tT\n"
    "L\ta\t+\tc\t+\t0M\nL\ta\t+\td\t+\t0M\n"
    "L\tc\t+\tt\t+\t0M\nL\td\t+\tt\t+\t0M\n"
)
a = bf.GraphAligner(2, 5, 1)
view = a.evidence(dag, strand="both")
s = view.score("ACT")
assert s.winner and s.winner.strand == "+"
assert not s.strands.tied and s.strands.margin == 2
r = view.alternatives("ACT")
assert r.winner and r.alternative and r.tied
assert r.winner.walk == [1, 2, 4] and r.alternative.walk == [1, 3, 4]
assert dag.replay("ACT", r.alternative).matches == 3
```

Use `GraphAligner.evidence(target, *, mode=None, max_score=None,
free_ends=None, strand="forward")` or `GraphLocalAligner.evidence(target, *,
min_score=None, strand="forward")`. Choose one of three operations.

| Operation | Result | Work |
| --- | --- | --- |
| `view.score(query)` | `GraphScoreEvidence` | Scores only |
| `view.align(query)` | `GraphAlignmentEvidence` | Ordinary placement with strand comparison |
| `view.alternatives(query, strand_evidence=False)` | `GraphWalkResult` | Placement and an extra exact search over different walks |

All three return a report even on a miss. Check `winner` for a
`GraphScore`, `GraphAlignment` or `None`. `score` and `align` always retain
`strands`. On a walk report, request `strand_evidence=True` to keep it.
This captures the existing comparison without recomputing either score.

A `GraphStrandEvidence` has a `policy`, `forward_status`, `reverse_status`
(each `"hit"`, `"miss"` or `"not_requested"`), `forward_score` and
`reverse_score` (integers on hits, otherwise `None`). With both strands
and a winner, `tied` is a boolean. A hit beating a cutoff miss wins
outright. Without both strands or without a winner, `tied` is `None`.

A walk report has its own `policy`, `status`, `tied`, `margin` and
`alternative`. `"hit"` supplies the best qualifying `GraphAlignment`
whose [charged ID list differs](graph.md#is-there-an-equally-good-way-through-the-graph),
possibly on the same strand. `"miss"` means no competitor met the
inclusive threshold. `"absent"` rules out another legal walk in an
unbounded search. In both cases `tied` is false. `"no_hit"` means no
primary qualified, so `tied` is `None`. A unique walk can have several
optimal edit scripts. `dag.replay(original_query, hit)` checks either
witness and returns `AlignmentStats`, even without a paired column.

Both margins measure extra cost or lost local similarity. Without two
exact scores the margin is `None`. Neither comparison gives a probability.
The [runnable example](../examples/graph_evidence.py) also shows a double
miss and a reverse winner.

Append `_iter` or `_many` to any operation for an ordered iterator or list.
Pass `queries` and optionally `bounds`, `batch_size` and `batch_bytes` as
in [ordinary streams](#stream-queries-against-one-graph). Use `bounds`
only without a shared threshold. For example,
`view.score_iter(["ACT", "T"], bounds=[None, 0])` gives one unbounded
and one exact-match request. A view reuses a scalar worker. Each stream
reuses its own workers and releases the GIL for alignment. The two-witness
window for `alternatives_iter` allows half as many IDs per path, with
space for at least one query. A list still retains every returned path.

### Count support without changing the target

```python
table = view.support(filter="exclude_walk_ties")
table.align_many(["ACT", "AGT"])
assert table.totals.excluded == 2
table.clear()
table.observe("ACT", r)
assert table.totals.excluded == 1
```

`support()` creates a reusable table. `align(query)` and
`align_many(queries, *, bounds=None, batch_size=1024, batch_bytes=1048576)`
compute just the required evidence, count each winner directly and
discard its paths. The latter consumes a bounded stream. Use
`observe(original_query, result)` for an existing placement or report,
or `observe_many(pairs)` for an iterable of such tuples. These calls check
the paths before counting and never realign. An invalid observation
leaves all counters unchanged. On a stream error the valid prefix remains.
Supply each original read once, with results from the same target and
policy. Checked replay verifies structure and labels, without proving
optimality or the provenance of a result.

| Filter | Required for `observe` |
| --- | --- |
| `"canonical"` (default) | Ordinary `GraphAlignment` or `None`, or any placement report |
| `"exclude_strand_ties"` | `strand="both"` and a placement report with strand evidence |
| `"exclude_walk_ties"` | A walk report on the configured strands |
| `"exclude_ties"` | `strand="both"` and a walk report with strand evidence |

Filters require their evidence even on misses. Canonical tie-breaking
can bias counts. See [support accounting](graph.md#count-support-on-a-fixed-graph)
for the disjoint categories `misses`, `unpaired`, `excluded` and
`accepted` in `table.totals`. They sum to `reads`. The snapshot also
reports `visits`, `traversals`, `strand_ties` and `walk_ties`. Tie
diagnostics can overlap and are `None` for untested reasons.

`vertices()` returns sorted `(id, matches, mismatches, deletions)` tuples.
`edges()` returns sorted `(from_id, to_id, traversals)` tuples. Both
include zeros and omit artificial endpoints. `merge(other)` adds a
disjoint table with the same `Dag` object, strand and filter.
`clear()` resets counts and keeps the storage.

## Build a multiple alignment

`PoaGraph.from_reads(reads, aligner)` consumes a nonempty iterable once. The default `order="input"` adds reads as they arrive. Empty reads are valid. To grow a graph incrementally, seed it with `PoaGraph(read)`. Each addition aligns one whole read globally with a single gap penalty. Pass a `PoaGraph` directly to `score` or `align`, or keep an independent frozen target with `snapshot()`.

```python
import bitfront as bf

a = bf.GraphAligner(2, 5, 1)
g = bf.PoaGraph.from_reads(["AC", b"AGC", "AC"], a)
consensus = g.consensus()
assert consensus.sequence == b"AC"
assert consensus.edge_support == [3, 2, 3]
assert list(g.msa()) == [[65, None, 67], [65, 71, 67], [65, None, 67]]

g = bf.PoaGraph("AA")
old = g.snapshot()
added = g.add(a, "A")
assert added.alignment.walk == [1, 2]  # includes the deleted A
assert added.read_path == [2]          # one ID per read byte
assert a.score("A", old) == 6
assert a.score("A", g) == 0
```

`add` returns a `PoaAddition` containing the alignment to the **previous graph** and a copy of the newly recorded read path. `paths()` copies all recorded paths. `node(id)` returns the integer `byte`, stable `column` ID and read `support`, or `None` for an endpoint or an unknown ID in range. `edges()` gives triples of predecessor ID, successor ID and count. `columns()` lists the column IDs in alignment order. `msa()` streams one row at a time in read order. A gap is `None` and a dash is the byte 45. Finish iterating before adding another read. A change during iteration raises `RuntimeError` on the next pending row.

Each alignment is exact. The multiple alignment depends on read order. `consensus()` uses [edge support](graph.md#grow-the-graph) and can combine parts of different reads. Its `sequence` is always `bytes`. The result owns its `walk`, `edge_support` and `total_support`, including counts for the endpoint transitions. These counts have no confidence calibration.

Graph IDs, penalties, match rewards, free-end allowances, `max_score` and `min_score` must be integers from 0 through `Dag.SINK`, the platform's largest unsigned pointer-sized integer. Byte values in `Dag(nodes, edges)` range from 0 through 255. An integer outside these ranges raises `OverflowError` before graph validation. Within range, the two endpoint IDs are reserved. An invalid topology, a zero match reward, a zero mismatch or extension penalty, or an unsupported mode raises `ValueError`. Gap openings may be zero.

An unbounded cost or any local similarity above `Dag.SINK` raises `OverflowError`. With `max_score`, a true cost above that limit gives `None` even if it would overflow. A storage failure can still raise an error. If an addition fails, the graph keeps its previous reads. An exception from an input iterator stops `from_reads` without returning a partial graph.

The graph stores all read paths. Calling `paths()` copies those paths again. Streaming `msa()` materializes one row at a time. A pending iterator keeps its graph alive until the last row, an error or the iterator's release.

Graph computations release the GIL. Scalar calls on the same `GraphAligner` or `GraphLocalAligner` serialize access to each scratch space. Calls with an explicit `strand` reuse a separate worker for the current objective. Calls on the same `PoaGraph` serialize access to the current graph. For parallel queries, share an immutable `Dag` and give each thread a worker. Add reads in a single defined order for reproducible progressive results.

For a complete batch, use `order="diverse"` to seed the graph at the
lower median length and add reads farthest from that seed first.
[Construction order](graph.md#choose-a-batch-order) changes node IDs
and can introduce misleading branches if there are outliers. Paths
and MSA rows keep their original input indices. This option collects
the reads within the same input limits as `estimate_template` and
raises `OverflowError` if they are exceeded. Subsequent additions
append as usual.

```python
import bitfront as bf

reads = ["AAC", "ABCC", "CABC"]
a = bf.GraphAligner(2, 2, 1)
g = bf.PoaGraph.from_reads(reads, a, order="diverse")
assert g.consensus(method="robust").sequence == b"ABC"
assert [len(p) for p in g.paths()] == [3, 4, 4]
assert g.estimate_template() == bf.estimate_template(reads, aligner=a, order="diverse")
```

## Estimate a template

```python
import bitfront as bf

reads = ["AA", "AB", "BC", "CC"]
word = bf.estimate_template(iter(reads))
assert word == b"AC"
g = bf.PoaGraph.from_reads(reads, bf.GraphAligner(2, 5, 1))
assert g.estimate_template() == word
assert bf.GraphAligner(1, 0, 1).score(word, g) == 1
```

This returns `bytes`. Here the graph cannot spell the estimate. The
[draft](graph.md#estimate-a-template) can retain a baseline or a
stopped revision and may be wrong, especially with shared errors or
conflicting copies. Use `g.consensus(method="robust")` when you need a
supported walk. Neither operation changes the graph.

Supply an iterable of `bytes` or ASCII `str`. Each empty read or duplicate
counts. Order matters. Choose `order="input"` (the default) or
`order="diverse"` for construction. The function copies reads once, then
releases the GIL to build a temporary graph and estimate the sequence.
Use `bf.estimate_template(reads, aligner=bf.GraphAligner(3, 2, 1))` to
change the default construction penalties `(2, 5, 1)`. Only a single
gap penalty is supported. A shared aligner serializes computation and
is unlocked while Python advances the iterator.

An empty iterable raises `ValueError`. Collection stops with `OverflowError`
above 512 reads, 18,432 bytes per read or 131,072 total input bytes.
[Graph and draft limits](graph.md#work-and-limits) also raise
`OverflowError`. Iterator exceptions propagate.

The default is serial. For larger calls, `bf.estimate_template(reads, threads=4)`,
`g.estimate_template(threads=4)` and `g.consensus(method="robust", threads=4)`
can share fitting work across observations. Pass a positive integer.
Each such call can start a private pool of up to eight workers, which
uses extra scratch space. A pool creation failure raises `OSError`.
Starting workers for each call can slow small batches. If other jobs
already use the available cores, leave `threads` unset even for larger
batches. Graph construction stays sequential. Calls on one graph still take turns.
Other consensus methods do not accept a worker count.

## Customize consensus

Select after adding reads. `g.consensus()` and
`g.consensus(method="incoming")` prefer the most traversed edge at each
destination, then accumulated prefix support and the smaller predecessor
ID. `method="heaviest_path"` maximizes summed counts, which can favor
long insertions. `method="weighted"` defaults to the same result. Only
this last method accepts `edge_weight=1`, `node_weight=0` and
`min_edge_support=0`. `None` leaves a setting unspecified. Each surviving
edge contributes its weighted count plus the weighted support at its
destination byte. Both endpoint edges count and must meet the minimum.
The sink has no byte. See the [rules and ties](graph.md#choose-a-consensus).

Use `method="robust"` to estimate a single word from noisy copies and select a supported walk.
Each call reads the stored paths and recomputes the estimate. Keep
the result if you need it again. The method takes no weights or
threshold. Exceeding a [size limit](graph.md#work-and-limits) or
failing to allocate storage raises `OverflowError`. The graph remains
usable.

```python
import bitfront as bf

g = bf.PoaGraph.from_reads(["AAA", "AA", "AAAA"], bf.GraphAligner(2, 5, 1))
estimate = g.consensus(method="robust")
assert estimate.sequence == b"AAA"
assert estimate.edge_support == [1, 2, 3, 3]
assert estimate.total_support == 9
assert g.consensus_from_walk(estimate.walk).sequence == estimate.sequence
```

Use the following calls to select a specific read or provide edge scores.

```python
import bitfront as bf

a = bf.GraphAligner(2, 5, 1)
g = bf.PoaGraph.from_reads(["AC", "AGC", "AC"], a)

def choose_walk(graph):
    return max(graph.paths(), key=len)  # first read wins ties

custom = g.consensus_from_walk(choose_walk(g))
assert custom.sequence == b"AGC"
assert custom.edge_support == [3, 1, 1, 3]
assert custom.total_support == 8
assert g.consensus().sequence == b"AC"

g = bf.PoaGraph.from_reads(["A", "A", "A", "BCD", "BCD"], a)
assert g.consensus(method="heaviest_path").sequence == b"BCD"
assert g.consensus(method="weighted", min_edge_support=3).sequence == b"A"
view = g.consensus_evidence()
by_callback = g.consensus_by(lambda src, dst, count: count * count, evidence=view)
scores = {(src, dst): n * n for src, dst, n in view.edges}
by_table = g.consensus_from_scores(scores, evidence=view)
assert by_callback.sequence == by_table.sequence == b"A"
assert by_callback.edge_support == by_table.edge_support == [3, 3]
assert by_callback.total_support == by_table.total_support == 6
```

The squared counts give 18 for `A` versus 16 for `BCD`. Changing
the score leaves the reported traversal counts intact. For external
bonuses and [choices based on two sites in the same read](../examples/consensus.py),
run `python examples/consensus.py` from the checkout.

* `consensus_from_walk(ids)` requires stable byte IDs without either
  endpoint. All steps, including starting and stopping, must exist.
  An empty walk needs the direct edge. Errors include the zero-based
  position, counting the final step at the walk length. An iterable
  is consumed up to the number of byte nodes plus one excess item.
* `consensus_by(scorer)` calls `scorer(src, dst, count)` once per edge
  in increasing `(src, dst)` order until an error. The count is the raw
  vote. A scorer may consult `g.node(dst)` or other evidence. Return
  an integer, including zero or a negative value, or `None` to exclude
  the edge. No callback runs during recovery.
* `consensus_from_scores(scores)` takes a mapping or iterable of
  `((src, dst), value)` tuples. Include every edge exactly once, even
  when excluded. Use `Dag.SOURCE` and `Dag.SINK` for endpoint keys.
  Order is immaterial. The input is bounded at one excess entry. Duplicate
  keys already collapsed by a dictionary cannot be detected. Use the
  iterable form to check duplicates.

The additive solver maximizes the total score with ties resolved by the
smaller stable predecessor ID from sink to source. Built-ins run in Rust
in O(V + E) time. Both custom score routes prepare O(E) entries and
use keyed lookups, taking O(V + E log(E + 1)) time plus user code.
Walk validation takes O((K + 1) log(E + 1)) time for K IDs. Only the
owned result and any evidence you keep survive extraction.

Weights are signed 64-bit integers. IDs and the minimum are unsigned
pointer-sized integers. Scores and sums must fit signed 128-bit integers,
including losing offers. Use integral values supporting `__index__`,
excluding booleans. Range, arithmetic and native storage limits raise
`OverflowError`. Invalid walks, missing or extra keys, incompatible
settings and no eligible complete walk raise `ValueError`. Invalid types
can raise `TypeError`. Exceptions raised during iteration, conversion or
scoring propagate to the caller.

IDs are graph-local. Bare IDs and tables apply to current counts. To guard
work across calls, capture `view = g.consensus_evidence()` **before**
reading other evidence. The view keeps that graph alive and exposes
`read_count` and a copy of its edge triples via `view.edges`. Pass
`evidence=view` to any of the three custom calls. A different graph raises
`ValueError`. A successful addition since capture raises `RuntimeError`,
even if only the counts changed.

Each custom call also guards its own version. Scorer arguments come from
a single copy of the edges. Iteration, numeric conversion and callbacks
run without the graph lock and may call the graph again. Live lookups can
see concurrent additions. An addition persists and prevents returning a
mixed result. If user code raises, its exception takes precedence. Keep
the graph fixed and use deterministic scores for reproducibility.

## Exchange graphs and write GAF

```python
import io
import bitfront as bf

target = bf.Dag.from_gfa("S\tleft\tGGA\nS\tright\tCTAA\nL\tleft\t+\tright\t+\t0M\n")
assert target.coordinate(target.id_at("left", 2)) == ("left", 2)
file = io.BytesIO()
target.write_snapshot(file)
file.seek(0)
dag = bf.Dag.read(file)
a = bf.GraphAligner(2, 5, 1)
hit = a.align("ACT", dag, mode="infix", max_score=0)
line = dag.gaf("q", "ACT", hit)
assert line.split("\t")[5:9] == [">left>right", "7", "2", "5"]
assert dag.gaf("q", "ZZZ", None) is None
```

`Dag.read(file)` accepts a binary reader such as `open(path, "rb")` or
`gzip.open(path, "rb")`. It reads through EOF. Set `format="gfa"` or
`format="snapshot"` to override detection. Use `write_gfa(file)`,
`write_snapshot(file)` and `write_gaf(file, name, query, hit)` with
binary writers. The caller flushes and closes the file. Pass the full
original query even for a [reverse hit](#select-a-dna-query-strand).
The writer checks the reverse complement and emits `-` in field five.
`write_gaf` returns `False` for a miss or an alignment without paired
residues. `gaf` returns one line with LF or `None`.
Use the [format guide](graph-formats.md) for supported graph records,
GAF omissions, name escaping and path coordinates.

In memory, `from_gfa` accepts ASCII text or bytes and `to_gfa` returns
text. `from_snapshot` and `to_snapshot` use bytes. An imported target
exposes `segments()` as `(name, first_id, exclusive_end_id)` triples
and `paths()` as `(path_name, segment_names)` pairs. `coordinate(id)`
and `id_at(name, offset)` return `None` for unknown coordinates or a
target without segment metadata.

Use `g.snapshot().write_snapshot(file)` for a lossless frozen POA target.
It cannot resume additions. Keep `g.paths()` and `g.msa()` separately.
`g.to_gfa()` and `g.write_gfa(file)` include one named path per read when
the graph fits the profile. Both `Dag` and `PoaGraph` write incrementally.
A mutable graph copies its DAG and remembers the read count at the start.
It buffers at most one encoded read path at a time in addition to the
file buffer. A callback can add reads without changing the export in progress.

Catch `GraphFormatError` (a `ValueError`) for malformed data or unsupported
exports. Look for `line` and `field` on GFA errors (one-based), `section`
and `record` on snapshot errors (zero-based), and `None` for unavailable
locations. Exceptions raised by a file's `read` or `write` propagate.

## Search independent records

`Searcher` compiles a panel once. `search_iter(records, *, batch_size=1024, batch_bytes=1048576)` yields a flat stream of `Hit` objects. Unlike pairwise streams, a record can yield zero or many results. `text_index` counts **all** records from zero, including misses, without resetting between batches. Record boundaries never join sequences.

```python
import bitfront as bf

panel = bf.Searcher(["AAC"], max_distance=0)
hits = panel.search_iter(iter(["ttgttcc", "", b"AAC"]), batch_size=1)
assert [(h.text_index, h.strand, h.start, h.end) for h in hits] == [
    (0, "-", 2, 5), (2, "+", 0, 3),
]
```

Hits follow record order, then `pattern_index`, forward (`"+"`) before reverse (`"-"`), then increasing end. `start` and `end` are forward text coordinates. `pattern` is the range in the original pattern. `score` is the edit count; `cigar` follows the forward text. `search(text)` and `search_many(texts)` return lists. Use `contains(text)` for a yes/no answer.

`max_distance` must be smaller than every pattern length. By default, `alphabet="iupac"` matches intersecting DNA codes on both strands, ignoring case, with `max_n_frac=0.2` limiting the fraction of target `N`s in a match. Use `alphabet="dna"` for A/C/G/T patterns or `alphabet="literal"` for case-sensitive forward matching. Override with `reverse_complement=` or `ignore_case=True` for literal case folding. The [reporting modes](search.md#choosing-which-hits-to-report) are `minima` (default), `best`, `all` and `alignments`.

## Pull limits, workers and errors

The following details apply to graph, pairwise and search streams.

- Creating an iterator validates options and obtains the input iterator. It pulls records only when you ask for a result. Each batch stops at `batch_size` records or once it reaches `batch_bytes` input bytes, whichever comes first. Both controls must be positive. Pair bytes include both sequences, except a shared reference. A record is never split and can exceed the byte target. Empty records still count toward `batch_size`.
- The Python caller pulls and validates each batch. Native alignment and search release the GIL and use the Rayon worker pool. Set `RAYON_NUM_THREADS=1` before starting Python for a single worker, or choose another positive worker count. There is no background reader or queue of future batches. Use `batch_size=1` to minimize read-ahead. One `next()` on a search iterator may scan many batches of misses before it can return a hit.
- The byte target is not a memory limit. Budget separately for the input iterable, the shared reference or compiled panel, worker scratch space, tracebacks, and the current batch of results. Large pairs can dominate scratch memory. Dense searches can produce many hits per record; `mode="alignments"` can produce exponentially many paths even with `batch_size=1`. Wrapping an iterator in `list()` retains all returned objects.
- Very large scoring weights can make `LocalAligner` use wide arithmetic. In that case a path can require one decision byte per cell of the query-by-target matrix. Each worker can keep up to 16 MiB of those decisions for reuse; larger matrices are temporary. Use `score_iter` if you only need similarities.
- Bad items raise an error with a zero-based input index. Exceptions from the input iterator or a pair's own iterator propagate after results from preceding valid records. If a pair's `__iter__` raises `StopIteration` instead of returning an iterator, the stream raises an indexed `TypeError` with the original exception as its cause.
- If a native search batch fails, `search_iter` isolates the failure by searching its records individually. It yields all hits from preceding records and none from the failed record, then raises `OverflowError` with the global record index. An error ends the stream; it is not a cutoff miss. If you stop early, drop the iterator to release the input and unconsumed results. Already pulled records are not put back.
