# Python alignment and search

Install with `python -m pip install bitfront` or `uv add bitfront` on standard CPython 3.11 or newer. To build from a checkout, run `python -m pip install ./bitfront-py` from the repository root with Rust 1.91.1 or newer.

The x86-64 wheels hold two builds and use the AVX2 one when the processor supports it. Set `BITFRONT_BASELINE=1` before starting Python to use the other. Scores are the same, but the choice among tied alignments can differ. A build from source targets the oldest processors unless you set `RUSTFLAGS="-C target-cpu=native"`.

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

- Creating an iterator validates options and obtains the input iterator. It pulls records only when you ask for a result. Each batch stops at `batch_size` records or once it reaches `batch_bytes` input bytes, whichever comes first. Both controls must be positive. Pair bytes include both sequences, except a shared reference. A record is never split and can exceed the byte target. Empty records still count toward `batch_size`.
- The Python caller pulls and validates each batch. Native alignment and search release the GIL and use the Rayon worker pool. Set `RAYON_NUM_THREADS=1` before starting Python for a single worker, or choose another positive worker count. There is no background reader or queue of future batches. Use `batch_size=1` to minimize read-ahead. One `next()` on a search iterator may scan many batches of misses before it can return a hit.
- The byte target is not a memory limit. Budget separately for the input iterable, the shared reference or compiled panel, worker scratch space, tracebacks, and the current batch of results. Large pairs can dominate scratch memory. Dense searches can produce many hits per record; `mode="alignments"` can produce exponentially many paths even with `batch_size=1`. Wrapping an iterator in `list()` retains all returned objects.
- Very large scoring weights can make `LocalAligner` use wide arithmetic. In that case a path can require one decision byte per cell of the query-by-target matrix. Each worker can keep up to 16 MiB of those decisions for reuse; larger matrices are temporary. Use `score_iter` if you only need similarities.
- Bad items raise an error with a zero-based input index. Exceptions from the input iterator or a pair's own iterator propagate after results from preceding valid records. If a pair's `__iter__` raises `StopIteration` instead of returning an iterator, the stream raises an indexed `TypeError` with the original exception as its cause.
- If a native search batch fails, `search_iter` isolates the failure by searching its records individually. It yields all hits from preceding records and none from the failed record, then raises `OverflowError` with the global record index. An error ends the stream; it is not a cutoff miss. If you stop early, drop the iterator to release the input and unconsumed results. Already pulled records are not put back.
