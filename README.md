# Bitfront

<p align="center">
  <img src="https://raw.githubusercontent.com/tmokveld/bitfront/main/assets/bitfront.png" width="128" alt="Bitfront logo">
</p>

[![crates.io](https://img.shields.io/crates/v/bitfront.svg)](https://crates.io/crates/bitfront)
[![PyPI](https://img.shields.io/pypi/v/bitfront.svg)](https://pypi.org/project/bitfront/)
[![docs.rs](https://docs.rs/bitfront/badge.svg)](https://docs.rs/bitfront)
[![CI](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml/badge.svg?branch=main)](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/tmokveld/bitfront/blob/main/LICENSE)

Bitfront computes **exact pairwise and sequence-to-graph alignments**. You choose the scoring model. Bitfront can [switch algorithms mid-alignment](#how-it-works) without changing the optimal score. Ask for just the score to skip traceback, a matching interval to slice the reference, or a CIGAR string to inspect the edits.

Use the CLI, Rust, Python, C or C++ to [compare graph walks](#compare-strands-and-walks) or [search FASTA, FASTQ and plain text](#approximate-search) for approximate matches. The CLI also [builds a multiple alignment and consensus](#from-reads-to-consensus-and-new-placements) from noisy reads.

[CLI](#command-line-alignment-and-search) · [Python](#python) · [Rust](#rust-api) · [C and C++](#c-and-c) · [Graphs and consensus](#align-reads-to-a-graph) · [Worked examples](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md) · [Proofs](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/README.md) · [Benchmarks on GitHub Actions](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml)

## Quick start

### Command-line alignment and search

Download a [binary](https://github.com/tmokveld/bitfront/releases/latest) for Linux, macOS or Windows, or run `cargo install bitfront` with Rust 1.91.1 or newer. The [installation guide](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#installation) lists supported CPUs and explains when to choose the x86-64-v3 build.

The read `ACGTAC` is missing one `A` from `ACGATAC`. Pass the read first. Use `distance` to count edits and `align --mode infix` to place the whole read inside a longer reference.

```sh
bitfront distance ACGTAC ACGATAC
bitfront align --mode infix ACGTAC TTACGATACGG
```

```text
1
score=1  query=0..6  target=2..9  cigar=3=1D3=

query   ACG-TAC
        ||| |||
target  ACGATAC
```

The first command prints the edit distance, `1`. The second places the read at `2..9`, skipping the flanking `TT` and `GG`. Ranges use zero-based byte offsets and exclude the end. The CIGAR `3=1D3=` means three matches, one byte present only in the target, then three more matches.

### Python

Run `python -m pip install bitfront` or `uv add bitfront` with CPython 3.11 or newer. [PyPI wheels](https://pypi.org/project/bitfront/) for x86-64 use AVX2 when available. Pass `bytes` or ASCII `str`.

```python
import bitfront

reference = "TTACGATACGG"
hit = bitfront.align("ACGTAC", reference, mode="infix", max_distance=1)
assert hit is not None
assert reference[slice(*hit.target)] == "ACGATAC"
assert (hit.score, hit.target, hit.cigar) == (1, (2, 9), "3=1D3=")
```

A cutoff is inclusive. With `max_distance=0` this call returns `None`. Use `locate` for a score and ranges without an edit path or [stream reads against one reference](https://github.com/tmokveld/bitfront/blob/main/docs/python.md#stream-independent-pairs) with `align_iter`.

### Rust API

Run `cargo add bitfront` with Rust 1.91.1 or newer. Add `--no-default-features` to omit CLI dependencies and keep the full [library API](https://docs.rs/bitfront).

```rust
fn main() -> Result<(), bitfront::Error> {
    let read = b"ACGTAC";
    let reference = b"TTACGATACGG";
    let hit = bitfront::infix_locate_at_most(read, reference, 1)?.unwrap();
    assert_eq!(hit.score, 1);
    assert_eq!(hit.target, 2..9);
    assert_eq!(&reference[hit.target], b"ACGATAC");
    Ok(())
}
```

A cutoff miss returns `Ok(None)`. Use [`infix_align`](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md#reading-the-edit-path) for the edit path or [`batch::Aligner`](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md#processing-pairs-in-rust) for many reads.

### C and C++

Download the [SDK for your platform](https://github.com/tmokveld/bitfront/blob/main/docs/c-api.md#install-a-release-and-run-an-alignment) from [GitHub Releases](https://github.com/tmokveld/bitfront/releases/latest). It includes `bitfront.h`, shared and static libraries, CMake and pkg-config files, and runnable examples. You can use the prebuilt SDK with just a C or C++ compiler and the platform runtime.

```c
#include <bitfront.h>
#include <stdio.h>

int main(void) {
    bitfront_bytes query = {(const uint8_t *)"ACGTAC", 6};
    bitfront_bytes target = {(const uint8_t *)"TTACGATACGG", 11};
    bitfront_options options;
    bitfront_location hit;
    if (bitfront_options_init(&options, sizeof options) != BITFRONT_OK) return 1;
    options.mode = BITFRONT_INFIX;
    if (bitfront_locate(query, target, &options, &hit) != BITFRONT_OK) return 1;
    printf("%zu..%zu\n", hit.target_start, hit.target_end); /* 2..9 */
    return 0;
}
```

Use `bitfront_score` for just the distance. The SDK's [`alignment.c`](https://github.com/tmokveld/bitfront/blob/main/bitfront-c/examples/alignment.c) also retrieves the CIGAR and shows when to free the result. Programs linked dynamically against ABI 1 can load later compatible libraries on the same platform without recompiling.

## Common use cases

| Input | What you need | Start with |
| --- | --- | --- |
| A read and a reference | One optimal placement of the whole read | [`align --mode infix`](#choosing-an-alignment-mode) |
| Two files in the same order | A score or path for each pair of records | [`--pairs`](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md#align-paired-records-or-reuse-a-reference) |
| A set of primers and FASTQ reads | Matching records with their original quality scores | [`filter`](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md#extract-reads-matching-any-of-three-sequences) |
| A fixed graph and new reads | Support for each vertex and edge | [`graph support`](#compare-strands-and-walks) |
| Noisy copies of a sequence | A supported path or a template that can leave the graph | [`consensus` or `estimate`](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md#choose-a-supported-path-or-estimate-a-template) |
| A text file | Lines containing a word within one edit | [`agrep`](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md#find-spelling-variants-in-text) |

## Choosing an alignment mode

Pairwise alignment compares bytes literally, including case, even in FASTA and FASTQ. It always uses the supplied orientation. In these four modes the entire query `GATTACA` must align. Brackets mark the part of the target that counts toward the score. The same four modes work with unit, affine and two-piece affine costs.

| Mode | Where the query must align | Target | Edit distance |
| --- | --- | --- | ---: |
| Global | Across the entire target | `[CCGATTACAGGG]` | 5 |
| Prefix | At the start | `[CCGATTACA]GGG` | 2 |
| Suffix | At the end | `CC[GATTACAGGG]` | 3 |
| Infix | Anywhere inside the target | `CC[GATTACA]GGG` | 0 |

### Aligning an overlap

If the read extends beyond the target, [set a free overhang at each end](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md#aligning-an-overlap) with either affine model. At each end, the alignment must reach the boundary of at least one input. For a shared region that can start and end inside both inputs, use local alignment.

### Choosing a score

| Goal | Scoring model | Cutoff |
| --- | --- | --- |
| Minimize substitutions, insertions and deletions | Levenshtein | Maximum edits |
| Minimize cost with separate prices for opening and extending a gap | Affine or two-piece affine | Maximum cost |
| Maximize similarity between two intervals | Local | Minimum similarity |

An [affine gap](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md#affine-gap-penalties) of length `n` costs `open + n * extend`, including the first extension. [Two-piece scoring](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md#charging-less-per-base-for-long-gaps) uses the cheaper formula for each whole gap.

For [batches](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md#align-paired-records-or-reuse-a-reference), use `--pairs` to compare records in order, `--reference` to reuse one target or `--pairs-tsv` to read explicit pairs. Here the first pair meets the cutoff and the second yields a `miss` row.

```sh
printf 'ACGT\tACCT\nAAAA\tTTTT\n' | bitfront align --pairs-tsv - -k 1 --output-format jsonl
```

## Align reads to a graph

A directed acyclic graph (DAG) lets several reference sequences share parts of a path. Load [GFA1 or a Bitfront snapshot](https://github.com/tmokveld/bitfront/blob/main/docs/graph-formats.md), construct a DAG in [Rust](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#prepare-two-alternatives) or [Python](https://github.com/tmokveld/bitfront/blob/main/docs/python.md#align-reads-to-a-graph), or [build one from reads](#from-reads-to-consensus-and-new-placements).

| What should match? | Rust | Python |
| --- | --- | --- |
| Whole read and complete path | `align` | `GraphAligner.align` |
| Whole read from the source | `align_prefix` | `mode="prefix"` |
| Whole read anywhere on a path | `align_infix` | `mode="infix"` |
| Ends with bounded overhangs | `align_overlap` with `FreeEnds` | `free_ends=(qp, qs, gp, gs)` |
| Best interval inside both inputs | `graph::LocalAligner::align` | `GraphLocalAligner.align` |

All five modes support one or two gap prices. For [overlap](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#bound-an-overlap), set the maximum free prefix and suffix of the query first, then those of the graph path. The first four modes minimize cost. Local alignment maximizes similarity.

A placement includes the query interval, start and end cuts on the graph, the walk of consumed vertex IDs and the edits. A deletion consumes a vertex. Use the corresponding `score` methods to skip traceback. For many reads, [share a prepared target](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#align-independent-reads-in-order) and receive results in input order.

### Compare strands and walks

**A read can have a clear winning strand and still fit two walks equally well.** In Bitfront 0.8.0 or later, try placing `ACT` in a graph with two segments, `GACT` and `ACTG`.

```sh
work=$(mktemp -d)
printf 'S\ta\tGACT\nS\tb\tACTG\n' > "$work/ref.gfa"
printf '>read\nACT\n' | bitfront graph align "$work/ref.gfa" - --mode infix \
  --strand both --strand-evidence --alternative --output-format jsonl
```

| Question | Option | Result for `ACT` |
| --- | --- | --- |
| Which orientation wins? | `--strand both` | Forward scores 0 and wins. |
| By how much? | `--strand-evidence` | The reverse complement `AGT` costs 2, so `strand_margin` is 2. |
| Does a different walk tie? | `--alternative` | `[2, 3, 4]` and `[5, 6, 7]` both spell `ACT`, so `walk_margin` is 0. |

Forward is the default and wins strand ties. With [both strands](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md#select-a-dna-query-strand), Bitfront also aligns the reverse complement of the read to the same forward graph. It preserves case and compares ambiguity letters literally. `--strand-evidence` reports the existing comparison on `graph score` or `graph align`.

**The extra walk search is opt-in.** On `graph align`, only `--alternative` requests it. A different walk must visit a different sequence of vertex IDs. Changing the edits on the same walk does not count. With a cutoff, a missing alternative can mean the next walk lies beyond the limit. The [margin is then unknown](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#compare-strands-or-walks).

[`graph support`](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#count-reads-on-the-fixed-graph) counts visits to vertices and traversals of edges without changing the graph. With both strands enabled, `canonical` (the default) and `exclude-strand-ties` keep this read. Only `--filter exclude-walk-ties` and `--filter exclude-ties` request the extra walk search. Both exclude this read.

The [CLI walkthrough](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md#compare-strands-and-walks) compares all four filters. To request a second walk in code, use the same graph and scoring model as for the primary alignment.

- In [Rust](https://github.com/tmokveld/bitfront/blob/main/examples/graph_evidence.rs), call `.strands(StrandPolicy::Both).evidence()` on a `graph::batch::Aligner`, then `.alternatives().align(read, dag)` on the returned view.
- In [Python](https://github.com/tmokveld/bitfront/blob/main/examples/graph_evidence.py), create a view with `aligner.evidence(dag, strand="both")` and call `view.alternatives(read)`.
- In [C and C++](https://github.com/tmokveld/bitfront/blob/main/docs/c-api.md#compare-strands-and-alternative-walks), pass `BITFRONT_GRAPH_ALTERNATIVE` to `bitfront_graph_align_report` with SDK 0.8.0 or later.

### From reads to consensus and new placements

Use `consensus` to grow a graph one read at a time and choose a supported path. With `AC`, `AGC` and `AC`, the aligned rows are `A-C`, `AGC` and `A-C`. The default consensus is `AC`. Read order can affect the result.

```sh
printf 'AC\nAGC\nAC\n' | bitfront consensus
```

Use `estimate` to recover a single template from noisy copies when the answer can fall outside the graph. For example, reads `AA`, `AB`, `BC` and `CC` give the estimate `AC` even though their graph cannot spell it. Both consensus and estimation are heuristic.

The [worked example](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md#from-reads-to-consensus-and-new-placements) saves a graph, aligns new reads in parallel and shows how to inspect the result in Python and Rust.

## Approximate search

Use `search` to find a pattern in many records or to report several hits in one record. This example finds the same interval as the [quick start](#quick-start), allowing one edit.

```sh
printf '>ref\nTTACGATACGG\n' | bitfront search -p ACGTAC -k 1 --best --no-stats
```

FASTA and FASTQ searches ignore case, match IUPAC ambiguity codes and check both strands by default. Use `--no-rc` for forward only. Plain text searches run forward and compare bytes literally. Pass `-i` to ignore ASCII case in text.

Pass `-p` for an inline pattern, `-f` for FASTA patterns or `-l` for one pattern per line. The inclusive edit limit `-k` defaults to zero and must be smaller than the shortest pattern.

| Command | Output |
| --- | --- |
| `bitfront search` | One TSV row per hit |
| `bitfront search --count hits` | Total hits |
| `bitfront search --count records` | Number of records with at least one hit |
| `bitfront search --count hits-per-record` | One count per record, including zeros |
| `bitfront grep` | Alignments with context on stderr |
| `bitfront filter` | Selected records with original wrapping and qualities |
| `bitfront agrep PATTERN K` | Matching text lines |

By default, search reports local minima. Use `--best` for one lowest-cost hit per pattern and record or `--all` for every qualifying end, including overlaps. See [hit selection](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#selecting-hits) and [worked examples](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md#count-overlapping-telomeric-repeats).

In [Python](https://github.com/tmokveld/bitfront/blob/main/docs/python.md#search-independent-records) and [Rust](https://github.com/tmokveld/bitfront/blob/main/docs/search.md), compile patterns once with `Searcher` and reuse them. Here `GTT` matches the reverse complement of `AAC` in the first record.

```python
import bitfront

panel = bitfront.Searcher(["AAC"], max_distance=0)
hits = panel.search_many(["ttgttcc", b"AAC"])
assert [(h.text_index, h.strand, h.start, h.end) for h in hits] == [
    (0, "-", 2, 5),
    (1, "+", 0, 3),
]
```

Use `search_iter` in Python to stream records or `contains` for a yes/no answer. For case-sensitive byte search, choose `alphabet="literal"` in Python or `Options::literal()` in Rust.

## How it works

Bitfront can sometimes [prove a score is optimal](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/affine-proofs.md) before filling a table. In the quick start, the length difference between `ACGTAC` and `ACGATAC` forces at least one gap. A gap at the extra `A` makes every other byte match. This alignment attains the lower bound of one edit.

For harder pairs, the distribution of edits matters. Wavefront alignment skips long runs of matches. As edits accumulate, the wavefront can widen, making each step more expensive. Bitfront estimates how much work remains and can [switch algorithms](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/algorithm-selection.md). Before skipping any region on cost grounds, it needs a bound that rules out a better score there.

- **Levenshtein distance.** Bitfront can hand the remaining work to the bit-parallel Myers algorithm in [rust-edlib](https://github.com/tmokveld/rust-edlib). On long global comparisons, Bitfront can also [prove where to split the problem](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/certified-partitions.md). A [narrow corridor](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/exact-corridors.md) can save work when its boundaries rule out cheaper paths. Otherwise the search can widen or finish with ordinary Myers.
- **Affine gaps.** Bitfront can [certify an anchor](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/affine-anchors.md), try a wavefront or update many cells at once with SIMD. For example, if a known path costs 40, a [bound on gap penalties](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/advanced-affine.md) can exclude a whole block of cells that would cost at least 41. The wavefront draws on [WFA2-lib](https://github.com/Marco-Sola-Lab/WFA2-lib) and combines ideas from [BiWFA](https://doi.org/10.1093/bioinformatics/btad074) and [Singletrack](https://doi.org/10.1093/bioinformatics/btag183) to [reconstruct a path across a gap](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/traceback.md).
- **Local alignment.** Bitfront adapts [lWFA](https://doi.org/10.64898/2026.11.23.768503) and can switch to SIMD Smith–Waterman on long flanks or many edits.

On x86-64 the bit-parallel backend detects AVX2 and AVX-512 at runtime. It uses NEON when the ARM64 target guarantees it and has a portable fallback.

Pairwise algorithms can choose different paths on a tie. Graph alignment [breaks ties backwards](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/graph-alignment.md) so that different algorithms pick the same walk. For example, aligning `A` globally to a path spelling `AA` matches the second vertex and deletes the first.

## Documentation

- **Interfaces** — [CLI](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md), [Python](https://github.com/tmokveld/bitfront/blob/main/docs/python.md), [C and C++](https://github.com/tmokveld/bitfront/blob/main/docs/c-api.md), [Rust alignment](https://github.com/tmokveld/bitfront/blob/main/docs/alignment.md), [graph alignment](https://github.com/tmokveld/bitfront/blob/main/docs/graph.md), [graph formats](https://github.com/tmokveld/bitfront/blob/main/docs/graph-formats.md) and [Rust search](https://github.com/tmokveld/bitfront/blob/main/docs/search.md).
- **Worked examples** — [reuse a reference](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md#align-paired-records-or-reuse-a-reference), [filter FASTQ reads](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md#extract-reads-matching-any-of-three-sequences) or [find spelling variants](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md#find-spelling-variants-in-text).
- **Correctness** — [alignment proofs](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/README.md), [lossless search](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/lossless-search.md) and the [inventory of assumptions, tests and limits](https://github.com/tmokveld/bitfront/blob/main/docs/proofs/coverage.md).
- **Performance** — [benchmark methodology](https://github.com/tmokveld/bitfront/blob/main/docs/benchmarks.md) and [results on GitHub Actions](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml).

### Install the agent skill

The [Bitfront skill](https://github.com/tmokveld/bitfront/blob/main/skills/bitfront/SKILL.md) helps agents choose the right command, interpret hits and handle cutoff misses. Install it separately from the CLI.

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

Contact Tom Mokveld at <info@tomokveld.com>

## Development

Bitfront was developed extensively with the assistance of AI coding agents.
