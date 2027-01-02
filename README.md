# Bitfront

<p align="center">
  <img src="https://raw.githubusercontent.com/tmokveld/bitfront/main/assets/bitfront.png" width="128" alt="Bitfront logo">
</p>

[![crates.io](https://img.shields.io/crates/v/bitfront.svg)](https://crates.io/crates/bitfront)
[![PyPI](https://img.shields.io/pypi/v/bitfront.svg)](https://pypi.org/project/bitfront/)
[![docs.rs](https://docs.rs/bitfront/badge.svg)](https://docs.rs/bitfront)
[![CI](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml/badge.svg?branch=main)](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/tmokveld/bitfront/blob/main/LICENSE)

Bitfront provides exact pairwise and sequence-to-graph alignment in Rust, Python, C and C++. Its command-line tool aligns pairs or reads against a graph, builds consensus and searches FASTA, FASTQ and plain text for approximate matches. You choose the scoring model and the result you need. Bitfront [selects an algorithm for each pair](#how-it-works) and can switch algorithms mid-alignment without changing the optimal score.

[CLI](#command-line-alignment-and-search) · [Python](#python) · [Rust](#rust-api) · [Graphs and consensus](#align-reads-to-a-graph) · [C and C++](#c-and-c) · [Worked examples](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md) · [Proofs](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/README.md) · [Correctness inventory](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/coverage.md) · [Benchmarks on GitHub Actions](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml)

## Common use cases

- **Fast pairwise alignment:** Compare sequences end to end (global), find the most similar regions (local) or align overlapping ends. Compute just the score or recover the full alignment as a CIGAR string.
- **Approximate sequence search:** Screen both strands for primers, adapters or sequence motifs. Search for many patterns at once, allowing substitutions, insertions and deletions.
- **Align reads to a graph** to [compare strands and walks](#compare-strands-and-walks) or count support for vertices and edges. Add reads in order to build a multiple alignment and extract a consensus.
- **Estimate a template** from noisy copies when the result can fall outside the graph.
- **High-throughput read processing:** Align batches of reads to a shared reference or filter FASTQ records by sequence while preserving quality scores.
- **Fuzzy text search:** Find words or phrases within a given edit distance, even when the spelling varies.

## Quick start

### Command-line alignment and search

Download a [prebuilt binary](https://github.com/tmokveld/bitfront/releases/latest) for Linux (x86-64 or ARM64), macOS (Apple silicon) or Windows (x86-64). There is a [faster file for x86-64 processors with AVX2](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#installation). With Rust 1.91.1 or newer, you can also install from [crates.io](https://crates.io/crates/bitfront):

```sh
cargo install bitfront
```

The read `ACGTAC` is missing one `A` from `ACGATAC`. Pass the read first. Use `distance` to count edits or `align` to see where they occur.

```sh
bitfront distance ACGTAC ACGATAC  # 1
bitfront align --mode infix ACGTAC TTACGATACGG
```

Infix alignment skips the flanking `TT` and `GG`. The extended CIGAR `3=1D3=` means three matches, one base present only in the target, then three more matches.

To find the best hit within one edit in a FASTA record:

```sh
printf '>ref\nTTACGATACGG\n' | bitfront search -p ACGTAC -k 1 --best
```

#### From reads to consensus and new placements

With this checkout built (`cargo build --release --locked`), run the following
from the repository root. The commands use a fresh directory for the data.

```sh
bf=target/release/bitfront
work=$(mktemp -d)
printf '@r\nAC\n+\n!!\n@ins\nAGC\n+\n###\n@r\nAC\n+\nII\n' > "$work/reads.fq"
printf '>a\nAC\n>b\nAGC\n>c\nTT\n' > "$work/queries.fa"
"$bf" consensus "$work/reads.fq" --msa-out "$work/alignment.fa" \
  --paths-out "$work/paths.jsonl" --graph-out "$work/reads.bfg" > "$work/consensus.fa"
cat "$work/consensus.fa" "$work/alignment.fa"
"$bf" graph align "$work/reads.bfg" "$work/queries.fa" -k 0 -j 4 --output-format jsonl
printf '>minus\nGTCC\n' |
  "$bf" graph align tests/fixtures/graph/branch.gfa - --mode infix --strand both -k 0 --output-format gaf
```

The consensus is `AC` and the rows are `A-C`, `AGC` and `A-C`.
The first two new reads match exactly. `TT` misses the zero cost limit.
[Consensus](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#building-a-consensus)
adds each read once, in input order by default. A saved graph supports parallel
queries. To use original segment coordinates, pass a forward GFA1 file to
`graph align --mode infix --output-format gaf`. The last command picks
the reverse complement `GGAC` and reports `-` on `>left>c`. See
[graph formats](https://github.com/tmokveld/bitfront/blob/main/docs/graph-formats.md).

To recover **one byte string** from noisy copies, run
`printf 'AA\nAB\nBC\nCC\n' | bitfront estimate --output-format json`.
The estimate `AC` can leave the graph. Use `consensus` when you need a
supported path and its traversal counts. To build from a bounded batch
in a [deterministic order](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#choose-a-batch-order),
try `bitfront consensus reads.fq --order diverse --affine 2,2,1 --method robust`.
This starts near the median length and introduces distant reads early.
Outliers can distort the graph.
[Estimation limits](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#work-and-limits)
apply even if you only need the bytes.

#### Compare strands and walks

With Bitfront 0.8.0 or later, use `--strand both` to align the read and
its reverse complement to the same graph. Add `--strand-evidence` to
`graph score` or `graph align` to report both outcomes.

**Searching for a different walk is opt-in.** Add `--alternative` to
`graph align` to find the best alignment that visits a different
sequence of vertex IDs.

This graph has two branches that both spell `ACT`. Run from the repository
root after `cargo build --release --locked`.

```sh
printf '>read\nACT\n' | target/release/bitfront graph align tests/fixtures/graph/parallel.gfa - \
  --strand both --strand-evidence --alternative --output-format jsonl
```

Forward wins by 2 (`strand_margin`), but both forward walks score 0
(`walk_margin` is 0). The walks visit `[1, 2, 4]` and `[1, 3, 4]`.

[`graph support`](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#count-reads-on-the-fixed-graph)
counts vertices and edges on the winning walk without changing the graph.
With `--strand both`, the default `canonical` filter and
`exclude-strand-ties` both count this read. Only `--filter exclude-walk-ties`
and `--filter exclude-ties` request the extra walk search. Both exclude
this read.

### Python

Install with `python -m pip install bitfront` or `uv add bitfront`. [PyPI](https://pypi.org/project/bitfront/) has wheels for standard CPython 3.11 and newer on Linux (x86-64 and ARM64), macOS (Intel and Apple silicon) and Windows (x86-64). The x86-64 wheels use AVX2 when the processor has it.

Pass `bytes` or ASCII `str`. Ranges are zero-based and exclude the end, so you can use them directly in slices.

```python
import bitfront

read = "ACGTAC"
reference = "TTACGATACGG"
assert bitfront.distance(read, "ACGATAC") == 1
assert bitfront.distance(read, "ACGATAC", max_distance=0) is None

hit = bitfront.align(read, reference, mode="infix")
assert hit.target == (2, 9)
assert reference[slice(*hit.target)] == "ACGATAC"
assert hit.cigar == "3=1D3="
```

Use `locate` for a score and ranges without a path. For a stream of reads, [`align_iter` and `distance_iter`](https://github.com/tmokveld/bitfront/blob/main/docs/python.md#stream-independent-pairs) preserve input order and return `None` for each cutoff miss.

For [graph alignment](https://github.com/tmokveld/bitfront/blob/main/docs/python.md#align-reads-to-a-graph), pass `GraphAligner` a `Dag` built with `DagBuilder` or a `PoaGraph` grown from reads. The next example needs Bitfront 0.8.0 or later. To build this checkout, run `python -m pip install ./bitfront-py` from the repository root.

```python
import bitfront

a = bitfront.GraphAligner(2, 5, 1)
g = bitfront.PoaGraph.from_reads(["AC", "AGC", "AC"], a)
assert bitfront.estimate_template(["AA", "AB", "BC", "CC"]) == b"AC"
assert g.consensus().sequence == b"AC"
assert g.consensus_from_walk(max(g.paths(), key=len)).sequence == b"AGC"
assert a.align("AGC", g).walk == [1, 3, 2]
dag = bitfront.Dag.from_snapshot(g.snapshot().to_snapshot())
assert list(a.score_iter(["AC", "AGC", "TT"], dag, max_score=0)) == [0, 0, None]
hit = a.align("GCT", dag, strand="both")
assert (hit.strand, hit.score, hit.oriented_slice("GCT")) == ("-", 0, b"AGC")

# Request a different walk on the same fixed graph.
view = a.evidence(dag, strand="both")
result = view.alternatives("GCT")
assert result.winner is not None and result.alternative is not None
assert result.winner.walk == [1, 3, 2]
assert result.alternative.walk == [1, 2]
assert result.margin == 6
```

`g.consensus()` uses the `incoming` rule by default. You can choose a different [objective](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#choose-a-consensus), score each edge or supply your own supported walk. For noisy copies of one string, [`method="robust"`](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#robust-consensus) estimates the original from the recorded read paths and selects a supported walk. See the [Python](https://github.com/tmokveld/bitfront/blob/main/examples/consensus.py) and [Rust](https://github.com/tmokveld/bitfront/blob/main/examples/consensus.rs) examples.

### Rust API

With Rust 1.91.1 or newer, run `cargo add bitfront`. To omit the CLI dependencies, use `cargo add bitfront --no-default-features`. Both builds expose the full [library API](https://docs.rs/bitfront).

```rust
fn main() -> Result<(), bitfront::Error> {
    let read = b"ACGTAC";
    let reference = b"TTACGATACGG";

    assert_eq!(bitfront::distance(read, reference)?, 5);
    assert_eq!(bitfront::infix_distance(read, reference)?, 1);

    let hit = bitfront::infix_locate_at_most(read, reference, 1)?.unwrap();
    assert_eq!(hit.target, 2..9);
    assert_eq!(&reference[hit.target], b"ACGATAC");
    Ok(())
}
```

The cutoff is inclusive. A distance above the limit returns `Ok(None)`. Use [`infix_align`](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md#reading-the-edit-path) for the edit path or [`batch::Aligner`](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md#processing-pairs-in-rust) to process many reads against one reference.

#### Align reads to a graph

Choose a path through a byte-labelled DAG with [`bitfront::graph`](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md). Build the alternatives with `DagBuilder`, supply IDs and edges with `Dag::new`, or borrow a progressive graph with `g.dag()`. Load GFA1 or a snapshot with `graph::io::Target::read`. Use [`graph::batch::Aligner`](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#align-independent-reads-in-order) to share one prepared target across an ordered stream. Use `scores_against` to skip traceback or [consume placements in bounded groups](https://github.com/tmokveld/bitfront/blob/main/examples/graph_batch.rs) with `alignments_against`.

| What should match? | Rust | Python | Score |
| --- | --- | --- | --- |
| Whole query and complete path | `align` | `GraphAligner.align` | Minimize cost |
| Whole query from the source | `align_prefix` | `mode="prefix"` | Minimize cost |
| Whole query anywhere on a path | `align_infix` | `mode="infix"` | Minimize cost |
| Ends with bounded overhangs | `align_overlap` with `FreeEnds` | `free_ends=(qp, qs, gp, gs)` | Minimize cost |
| Best interval inside both inputs | `graph::LocalAligner::align` | `GraphLocalAligner.align` | Maximize similarity |

For costs choose `graph::Aligner` or `graph::TwoPieceAligner`. Every mode supports one or two gap prices. The cheaper line applies to the entire gap. Overlap allowances bound the free query prefix and suffix, then the free graph prefix and suffix. At each end at least one input must reach its boundary. Local alignment can clip both inputs at both ends.

Use the corresponding `score` methods to skip traceback. A placement gives the charged query range, the start and end cut IDs, consumed vertex IDs and edits. A deletion consumes a vertex. Run [the Rust examples](examples/graph_modes.rs) with `cargo run --example graph_modes --no-default-features` or try the [Python examples](https://github.com/tmokveld/bitfront/blob/main/docs/python.md#align-reads-to-a-graph).

For [DNA reads of unknown orientation](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#select-a-dna-query-strand),
use `batch::Aligner::strands(StrandPolicy::Both)`, Python `strand="both"`
or `--strand both` on `graph score` and `graph align`. The graph stays
forward. Forward wins ties and remains the default. The reverse complement
preserves case and ambiguity letters compare literally. The winning strand
gives no confidence estimate. See the [Rust](https://github.com/tmokveld/bitfront/blob/main/examples/graph_strands.rs)
and [Python](https://github.com/tmokveld/bitfront/blob/main/examples/graph_strands.py) examples.

Use `.strands(StrandPolicy::Both).evidence()` to [compare strands and walks](#compare-strands-and-walks).
Its `score` method records both strand outcomes without traceback.
Call `.alternatives().align(...)` on that view to request a second walk.
Use [`graph::support::Support`](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#count-support-on-a-fixed-graph)
to count placements on a fixed graph. See the runnable examples in
[Rust](https://github.com/tmokveld/bitfront/blob/main/examples/graph_evidence.rs)
and [Python](https://github.com/tmokveld/bitfront/blob/main/examples/graph_evidence.py).

Whole-query cost workers can follow a wavefront along sparsely branching paths. All modes can use packed dynamic programming and retry with wide rows. [The algorithms](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/graph-alignment.md) preserve ties and the original inclusive cutoff.

Call `bitfront::estimate_template(["AA", "AB", "BC", "CC"])?` for owned
bytes, or `g.estimate_template()?` to reuse a progressive graph. A shared
error or a long repeat can mislead the estimate. For larger inputs,
[`poa::TemplateEstimator`](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#fit-with-several-workers)
can fit observations with several workers. The default is serial.

Each `bitfront::poa` addition uses one affine penalty and aligns globally to a complete path. The resulting multiple alignment depends on read order. Consensus uses traversal counts and can combine parts of different reads. This heuristic has no confidence calibration. See [the complete example](examples/poa.rs) for snapshots, paths and support.

```rust
use bitfront::{graph::Aligner, poa::Graph};

fn main() -> Result<(), bitfront::graph::Error> {
    let mut a = Aligner::new(2, 5, 1)?;
    let reads = [b"AC".as_slice(), b"AGC", b"AC"];
    let g = Graph::from_reads(reads, &mut a)?;
    let rows: Vec<Vec<_>> = g.msa().map(Iterator::collect).collect();
    assert_eq!(rows[0], [Some(b'A'), None, Some(b'C')]);
    let path = g.consensus()?;
    assert_eq!(path.sequence, b"AC");
    assert_eq!(path.edge_support, [3, 2, 3]);
    Ok(())
}
```

### C and C++

Download the `bitfront-c-<version>-<target>.tar.gz` SDK for your platform from [GitHub Releases](https://github.com/tmokveld/bitfront/releases/latest). It includes `bitfront.h`, shared and static libraries, CMake and pkg-config metadata, and runnable C99 examples. Consumers need neither Rust nor Python. A program dynamically linked against ABI 1 can use later compatible libraries on the same platform without recompiling.

```c
#include <bitfront.h>
#include <stdio.h>

int main(void) {
    bitfront_bytes query = {(const uint8_t *)"ACGTAC", 6};
    bitfront_bytes target = {(const uint8_t *)"ACGATAC", 7};
    bitfront_results *results = NULL;
    bitfront_hit hit;
    bitfront_status s = bitfront_align(query, target, NULL, &results);
    if (s == BITFRONT_OK) s = bitfront_results_get(results, 0, &hit);
    if (s == BITFRONT_OK) puts(hit.cigar); /* 3=1D3= */
    else fprintf(stderr, "%s\n", bitfront_status_message(s));
    bitfront_results_free(results);
    return s != BITFRONT_OK;
}
```

For just the distance, use `bitfront_score`. The [graph example](https://github.com/tmokveld/bitfront/blob/main/bitfront-c/examples/graph.c) uses an immutable target and `bitfront_graph_align_many`. The [strand example](https://github.com/tmokveld/bitfront/blob/main/bitfront-c/examples/graph_strands.c) scores both orientations. For strand comparisons, alternative walks and support, see the [C and C++ evidence examples](https://github.com/tmokveld/bitfront/blob/main/docs/c-api.md#compare-strands-and-alternative-walks). Use SDK 0.8.0 or later for the [graph symbols](https://github.com/tmokveld/bitfront/blob/main/docs/c-api.md#prepare-a-graph-and-align-independent-queries). See the [C guide](https://github.com/tmokveld/bitfront/blob/main/docs/c-api.md) for compilation, linking, ownership, cutoffs, parallel batches, reusable search panels and a Go example.

## Choosing an alignment mode

The mode controls how much of each input must align. Use Levenshtein distance to count edits or [affine and two-piece affine gap penalties](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md#affine-gap-penalties) to set separate costs for opening and extending a gap. All three models support the four modes below with an optional inclusive cutoff.

The read `GATTACA` appears in the middle of the reference `CCGATTACAGGG`. All four modes align the entire read (the query). The brackets show which part of the reference (the target) counts toward the score.

| Mode | Where the read must align | Target | Levenshtein distance |
| --- | --- | --- | ---: |
| Global (end-to-end) | Across the entire reference | `[CCGATTACAGGG]` | 5 |
| Prefix | At the start of the reference | `[CCGATTACA]GGG` | 2 |
| Suffix | At the end of the reference | `CC[GATTACAGGG]` | 3 |
| Infix (glocal or fitting) | Anywhere in the reference | `CC[GATTACA]GGG` | 0 |

### Aligning an overlap

If a read extends beyond the reference, [set a free overhang at each end](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md#aligning-an-overlap) with either affine model. For a shared region that can start and end inside both inputs, use local alignment instead.

### Choosing a score

| Task | Scoring model | Result | Cutoff |
| --- | --- | --- | --- |
| Count substitutions, insertions and deletions | Levenshtein | Minimum edit count | Maximum edits |
| Charge separately for opening and extending a gap | Affine or two-piece affine | Minimum cost | Maximum cost |
| Find similar substrings in both inputs | Local, with fixed or configurable gap penalties | Maximum similarity | Minimum similarity |
| Search records for one or more patterns | Unit edit costs | Selected hits per pattern and record | Maximum edits per hit |

An affine gap of length `n` costs `open + n * extend`, including the first extension. [Two-piece scoring](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md#charging-less-per-base-for-long-gaps) uses the cheaper of two formulas for each whole gap.

Pairwise alignment compares bytes literally, even in FASTA and FASTQ. It never tries the reverse complement. To compare records in order or reuse a reference, use [batch alignment](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#aligning-batches):

```sh
# Compare record 0 with record 0, record 1 with record 1, and so on.
bitfront align --pairs queries.fa targets.fa --output-format tsv

# Load exactly one reference and reuse it for every read.
bitfront align --reference ref.fa reads.fq.gz --mode infix -j 4 --output-format paf

# Score each input line against one literal target.
printf 'colour\ncolor\n' | bitfront distance --reference-string color --input-format text -

# Read literal query/target fields from stdin. The second pair misses.
printf 'ACGT\tACCT\nAAAA\tTTTT\n' | bitfront align --pairs-tsv - -k 1 --output-format jsonl --stats
```

## Approximate search

Use `search` when a record may contain several hits. FASTA and FASTQ searches ignore case, match IUPAC ambiguity codes and check both strands by default. Text searches run forward and compare bytes literally unless you request case folding with `-i`.

Pass `-p` for an inline pattern, `-f` for FASTA patterns or `-l` for one pattern per line. The inclusive edit limit `-k` defaults to zero and must be smaller than the shortest pattern.

| Command | Default output |
| --- | --- |
| `bitfront search` | One TSV row per hit on stdout |
| `bitfront search --count hits` | Number of hits across all records |
| `bitfront search --count records` | Number of records with at least one hit |
| `bitfront search --count hits-per-record` | One TSV row per record, including those with zero hits |
| `bitfront grep` | Alignments with surrounding context on stderr |
| `bitfront filter` | Selected records on stdout, preserving wrapping and qualities |
| `bitfront agrep PATTERN K` | Matching text lines on stdout |

By default, search reports local minima. Use `--best` for one lowest-cost hit per pattern and record, or `--all` for every qualifying end, including overlaps. [Hit selection](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#selecting-hits) explains ties and how to report distinct paths.

In Python or Rust, compile the patterns once with `Searcher` and reuse them across records. Here `GTT` matches the reverse complement of `AAC` in the first record:

```python
import bitfront

panel = bitfront.Searcher(["AAC"], max_distance=0)
hits = panel.search_many(["ttgttcc", b"AAC"])
assert [(h.text_index, h.strand, h.start, h.end) for h in hits] == [
    (0, "-", 2, 5),
    (1, "+", 0, 3),
]
```

Use `search_iter` in Python to stream records, or `contains` for a yes/no answer. For case-sensitive byte search, choose `alphabet="literal"` in Python or [`Options::literal()`](https://github.com/tmokveld/bitfront/blob/main/docs/search.md) in Rust.

## How it works

Wavefront alignment (WFA) skips long runs of matches, so it works well when two sequences are similar. As edits accumulate, the wavefront can widen, making each step more expensive. For **Levenshtein distance**, Bitfront can then switch to the bit-parallel Myers algorithm from [rust-edlib](https://github.com/tmokveld/rust-edlib). It detects AVX2 and AVX-512 at runtime on x86-64, uses NEON when the ARM64 target guarantees it and has a portable fallback.

For long global comparisons, Bitfront can [certify a partition](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/certified-partitions.md) while the wavefront is still available. A matching substring suggests a cut, but Bitfront must rule out cheaper placements of each piece. When Bitfront hands off the remaining search, rust-edlib can [check the boundaries of a narrow corridor](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/exact-corridors.md) and widen it wherever a better path might leave and come back. If that proof is inconclusive, ordinary Myers finishes the search with the original cutoff.

For **affine and two-piece affine gaps**, Bitfront can sometimes [prove the optimal score](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/affine-proofs.md) before starting a general search. Take the global alignment of `ACGTAC` and `ACGATAC` from the quick start. The length difference forces at least one gap. A single gap at the extra `A` makes every other base match, so no alignment can cost less. For long global pairs, Bitfront searches a corridor around a likely path and [checks its boundary in every gap state](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/exact-corridors.md#when-opening-a-gap-has-its-own-price).

| Route | How Bitfront finds the minimum cost |
| --- | --- |
| Direct proof | Detects identical sequences or a single gap that explains the entire difference, as above. |
| Bounded proof | Uses a lower bound on the cost of additional gaps to prove that a few substitutions, possibly alongside one required gap, are optimal. |
| [Certified anchors](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/affine-anchors.md) | Proves that matching an embedded copy between two gaps is optimal when a cheaper alignment could not disrupt all its unique words. |
| Wavefront | Explores alignments in order of increasing cost, skipping runs of matches. This works well when the optimal cost is low. |
| SIMD grid | Packs differences between neighboring scores into single bytes so the CPU can update many cells at once. This can be faster when the wavefront grows wide. |

If the proofs leave the score open, Bitfront estimates how much work the wavefront and SIMD grid would each require. When the choice is close, it can try a short wavefront search before switching to the grid.

For large global affine alignments, a quick search in a narrow band can also [rule out whole blocks of cells](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/advanced-affine.md). If it finds a path costing 40, Bitfront can skip any block that would cost at least 41 in gap penalties alone, while still looking outside the band for a cheaper path.

Bitfront’s affine wavefront implementation draws on [WFA2-lib](https://github.com/Marco-Sola-Lab/WFA2-lib) and can combine [BiWFA](https://doi.org/10.1093/bioinformatics/btad074) with [Singletrack](https://doi.org/10.1093/bioinformatics/btag183) to [reconstruct a path even when the two searches meet inside a gap](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/traceback.md). For **local alignment**, Bitfront adapts [lWFA](https://doi.org/10.64898/2026.11.23.768503) and can switch to SIMD Smith–Waterman when it encounters long flanks or many edits. Switching algorithms preserves the optimal score, though tied optima can yield different paths.

For **graph alignment**, the choice of path matters when the next read will use the same graph. A global alignment of `A` to a path spelling `AA` can match either vertex at the same cost. Bitfront [breaks ties backwards](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/graph-alignment.md), so both the wavefront and SIMD algorithms match the second vertex and delete the first.

## Documentation

- [CLI](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md): input formats, output schemas, exit codes and resource limits
- [Worked examples](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md): compare human DNA sequences, filter FASTQ reads and count overlapping repeats
- [Alignment proofs](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/README.md): check optimal scores by hand, see why a narrow search can be exact and [move edits without changing the distance](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/algorithm-selection.md)
- [Python](https://github.com/tmokveld/bitfront/blob/main/docs/python.md): reusable aligners, statistics and streaming
- [Rust alignment](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md): scoring, CIGAR, coordinate mapping and batches
- [Graph interchange](https://github.com/tmokveld/bitfront/blob/main/docs/graph-formats.md) covers GFA1, binary snapshots and GAF coordinates.
- [Rust search](https://github.com/tmokveld/bitfront/blob/main/docs/search.md): compiled patterns, strands, hit selection and [why filtering keeps every qualifying end](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/lossless-search.md)
- [C and C++](https://github.com/tmokveld/bitfront/blob/main/docs/c-api.md): linking, ownership and ABI compatibility
- [Benchmark methodology](https://github.com/tmokveld/bitfront/blob/main/docs/benchmarks.md): reproduce the workloads and interpret timing and memory results from [GitHub Actions](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml)

### Install the agent skill

The [Bitfront skill](https://github.com/tmokveld/bitfront/blob/main/skills/bitfront/SKILL.md) helps agents choose the right command, interpret hits and handle cutoff misses. Install it separately from the CLI:

```sh
npx skills add tmokveld/bitfront --skill bitfront
```

To use the skill from a local checkout, run `npx skills add . --skill bitfront` from the repository root.

## Testing

Run `cargo test --locked` for the Rust library, CLI and API examples. For Python, install the checkout in a virtual environment with `python -m pip install ./bitfront-py`, then run `python -m unittest discover -s bitfront-py/tests`. The [C test instructions](https://github.com/tmokveld/bitfront/blob/main/docs/c-api.md#building-and-testing-from-source) cover native consumers and binary compatibility.

## Related projects

[rust-edlib](https://github.com/tmokveld/rust-edlib) is Bitfront’s bit-parallel backend for Levenshtein alignment. You can use it directly if you want a dependency-free Rust library for unit-cost alignment or need to report every target position tied for the best match.

## License

[MIT](https://github.com/tmokveld/bitfront/blob/main/LICENSE).

Contact: Tom Mokveld <info@tomokveld.com>

## Development

Bitfront was developed extensively with the assistance of AI coding agents.
