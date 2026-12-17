# Bitfront

<p align="center">
  <img src="https://raw.githubusercontent.com/tmokveld/bitfront/main/assets/bitfront.png" width="128" alt="Bitfront logo">
</p>

Bitfront provides exact pairwise alignment and [approximate search](https://github.com/tmokveld/bitfront/blob/main/docs/search.md) on the [command line](#command-line-alignment-and-search) and in [Python](#python), [Rust](#rust-api), [C and C++](#c-and-c). Use it to count edits between two sequences, locate a read in a reference or search FASTA, FASTQ and plain text.

You choose the [alignment mode](#choosing-an-alignment-mode) and scoring model. Bitfront’s adaptive aligner chooses the algorithm for each pair and can switch algorithms mid-search without changing the optimal score.

Bitfront’s wavefront search draws on [WFA2-lib](https://github.com/Marco-Sola-Lab/WFA2-lib) and adapts [Li et al.’s lWFA](https://doi.org/10.64898/2026.11.23.768503) for local alignment. For affine gaps, it can combine [BiWFA](https://doi.org/10.1093/bioinformatics/btad074) with [Singletrack](https://doi.org/10.1093/bioinformatics/btag183) traceback. For Levenshtein distance, it also uses the bit-parallel Myers algorithm from [rust-edlib](https://github.com/tmokveld/rust-edlib).

## Benchmarks

The [benchmark guide](https://github.com/tmokveld/bitfront/blob/main/docs/benchmarks.md) links to CI timing and memory reports, x86-64 and ARM64 plots for alignment and search, and instructions for reproducing the comparisons.

## Command-line alignment and search

### Install the CLI

Download a [prebuilt binary](https://github.com/tmokveld/bitfront/releases/latest) for Linux (x86-64 or ARM64), macOS (Apple silicon) or Windows (x86-64). See the [installation guide](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#installation) for filenames and checksums.

With Rust 1.91.1 or newer, install the same CLI from [crates.io](https://crates.io/crates/bitfront):

```sh
cargo install bitfront
bitfront distance ACGTAC ACGATAC  # 1
```

### Install the agent skill

The [Bitfront skill](https://github.com/tmokveld/bitfront/blob/main/skills/bitfront/SKILL.md) helps agents choose the right command, interpret hits and handle cutoff misses. Install it separately from the CLI:

```sh
npx skills add tmokveld/bitfront --skill bitfront
```

To use the skill from a local checkout, run `npx skills add . --skill bitfront` from the repository root.

### Align two strings

Pass the query first and the target second. Use `distance` for the edit count or `align` to see where the sequences differ.

```sh
bitfront align GATTACA GATACA
bitfront align --mode local GATTACA TTGATTACAGG
bitfront align --mode global --affine 2,3,1 GATTACA GATACA
bitfront distance GATTACA GATACA
```

`align` shows the score, byte ranges, extended CIGAR and aligned rows. Use `--output-format json`, `--output-format tsv` or `--output-format cigar` for scripts. `distance` and `align --score-only` skip traceback. See [pairwise scoring and cutoffs](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#aligning-two-strings).

### Align records in order

```sh
# Compare record 0 with record 0, record 1 with record 1, and so on.
bitfront align --pairs queries.fa targets.fa --output-format tsv

# Load exactly one reference and reuse it for every read.
bitfront align --reference ref.fa reads.fq.gz --mode infix -j 4 --output-format paf

# Read literal query/target fields from stdin. The second pair misses.
printf 'ACGT\tACCT\nAAAA\tTTTT\n' | bitfront align --pairs-tsv - -k 1 --output-format jsonl --stats
```

Use `distance` instead of `align` for scores without traceback. Batch TSV (default) and JSON Lines include a zero-based pair index, names, lengths and `status` (`ok` or `miss`). Add `--include-sequences` to return the full `query` and `target` on every row. PAF skips misses and empty spans. Pairing uses position, never names or a Cartesian product. Different record counts are an error. All comparisons use literal bytes, even in FASTA and FASTQ.

Limit workers with `-j` and read-ahead with `--batch-size` and `--batch-bytes`. Each chunk is processed before the next is read. One large input, paths and worker scratch can exceed the byte target. See the [CLI guide](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md) for schemas, error handling and memory limits, or [try the included reads](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md).

### Search records

This command reads FASTA from stdin and reports the best match within one edit:

```sh
printf '>ref\nTTACCTACGG\n' | bitfront search -p ACGTAC -k 1 --best
```

| Command | Default output |
| --- | --- |
| `bitfront search` | One TSV row per hit on stdout |
| `bitfront search --count hits` | Number of hits across all records |
| `bitfront search --count records` | Number of records with at least one hit |
| `bitfront grep` | Alignments with surrounding context on stderr |
| `bitfront filter` | Selected records on stdout, preserving wrapping and qualities |
| `bitfront agrep PATTERN K` | Matching text lines on stdout |

For `search`, `grep` and `filter`, use `-p` for an inline pattern, `-f` for FASTA patterns or `-l` for one pattern per line. `-k` sets the maximum number of edits (default `0`).

For scripts, use `--input-format` to specify the record type and `--output-format` to choose the result encoding. Use `--error-format json` for structured diagnostics on stderr. `bitfront schema` describes commands and options as JSON.

```sh
# Preview up to five hits, or summarize all records without printing individual hits.
bitfront search -p PATTERN -k 1 --limit 5 --output-format jsonl input.txt
bitfront search -p PATTERN -k 1 --summary --output-format json input.txt
```

Try the [worked examples](https://github.com/tmokveld/bitfront/blob/main/docs/examples.md) to compare a sickle-cell hemoglobin sequence with GRCh38, filter FASTQ reads or count overlapping repeats. See the [command-line guide](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md) for matching rules, output formats and exit codes.

## Python

Add [Bitfront](https://pypi.org/project/bitfront/) to a uv project with `uv add bitfront`. For an existing virtual environment, use `uv pip install bitfront` or `python -m pip install bitfront`.

Prebuilt wheels support standard CPython 3.11 and newer on Linux (x86-64 and ARM64), macOS (Intel and Apple silicon) and Windows (x86-64). To build from a checkout, run `uv pip install ./bitfront-py` from the repository root with Rust 1.91.1 or newer.

Pass `bytes` or ASCII `str` as the query and target. Pairwise alignment compares bytes literally. Ranges are zero-based and exclude the end, so you can use them directly in Python slices.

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

Use `distance` for an edit count, `locate` for the score and ranges, or `align` for the path. All three accept [global, prefix, suffix and infix modes](#choosing-an-alignment-mode). `distance_many` and `align_many` compare one query with many targets in parallel, preserving input order and returning `None` for each miss.

```python
assert bitfront.distance_many(read, [read, "ACGATAC", "TT"], max_distance=1) == [0, 1, None]

aligner = bitfront.AffineAligner(mismatch=2, gap_open=3, gap_extend=1)
assert aligner.score(read, reference, mode="infix") == 4
assert aligner.align(read, reference, mode="infix", max_score=3) is None

local_hit = bitfront.local_align("CCGATTACA", "GATTACAGG")
assert local_hit.score == 14
```

`AffineAligner` minimizes cost. For an [overlap](#aligning-an-overlap), pass `free_ends=(query_prefix, query_suffix, target_prefix, target_suffix)` instead of `mode`. For [local alignment](#aligning-two-substrings), `local_score`, `local_locate` and `local_align` maximize similarity. Use `LocalAligner(reward=2, mismatch=6, gap_open=5, gap_extend=3)` to choose your own scores. Both aligners reuse scratch space, offer `score`, `locate` and `align`, and accept `second_gap=(open, extend)` for two-piece gaps. Cutoffs are inclusive: use `max_score` for affine costs and `min_score` for local similarity.

### Stream pairs and inspect statistics

```python
import bitfront

pairs = ((q, "ACGT") for q in ["ACCT", "TTTT", "ACGT"])
for index, hit in enumerate(bitfront.align_iter(pairs, max_distance=1)):
    if hit is None:
        print(index, "miss")
    else:
        print(index, hit.score, hit.cigar, hit.stats.identity)

reads = iter(["ACGT", "ACCT"])
scores = bitfront.distance_iter(reads, reference="TTACGTAA", mode="infix", batch_size=64)
assert list(scores) == [0, 1]
```

`AffineAligner` and `LocalAligner` have `score_iter` and `align_iter` methods. For fixed local scoring use `local_score_iter` and `local_align_iter`. [Python streaming](https://github.com/tmokveld/bitfront/blob/main/docs/python.md) covers lazy inputs, batch limits and error propagation.

Statistics describe the returned path, which can differ between tied optima. Each `I` consumes a query byte and each `D` a target byte. `edits` counts mismatches plus both kinds of gap bytes, not the weighted cost or similarity. `identity` is matches divided by aligned columns including gaps. Query and target coverage divide consumed bytes by the respective original lengths. Free overhangs and clips contribute no columns. A zero denominator gives `None`.

### Search multiple records

`Searcher` compiles patterns once. By default it matches IUPAC DNA on both strands, ignoring case. Use `alphabet="literal"` for case-sensitive forward searches. `max_distance` must be smaller than the shortest pattern.

```python
panel = bitfront.Searcher(["AAC"], max_distance=0)
hits = panel.search_many(["ttgttcc", b"AAC"])
assert [(h.text_index, h.strand, h.start, h.end) for h in hits] == [
    (0, "-", 2, 5),
    (1, "+", 0, 3),
]
```

Use `panel.search(text)` for one record or `panel.contains(text)` for a yes/no answer. `search_many` processes independent records in parallel. Each hit includes its `pattern_index`, `score` and extended `cigar`. The [search modes](https://github.com/tmokveld/bitfront/blob/main/docs/search.md#choosing-which-hits-to-report) are `minima` (default), `best`, `all` and `alignments`.

`search_iter` accepts an iterable of records. It preserves the global record index across batches, including records without hits. It buffers the hits for a batch, so a single dense record can still produce a large result.

```python
import bitfront

panel = bitfront.Searcher(["AAC"], max_distance=0)
records = (s for s in ["ttgttcc", "", "AAC"])
for hit in panel.search_iter(records, batch_size=2):
    print(hit.text_index, hit.start, hit.end)
```

## Rust API

### Add to your project

With Rust 1.91.1 or newer, run `cargo add bitfront` or add the following to `Cargo.toml`:

```toml
[dependencies]
bitfront = "0.3"
```

The [library](https://docs.rs/bitfront) and CLI share one crate. For just the library without command-line dependencies, use `bitfront = { version = "0.3", default-features = false }`. All alignment and search APIs are available either way.

### Choose a function

Pairwise alignment compares two byte slices (`&[u8]`) literally. Pass the query first and the target second.

| Task | Call | Result |
| --- | --- | --- |
| [Count edits](#comparing-a-read-with-a-reference) | `bitfront::distance(query, target)` | Minimum edits across both full inputs |
| [Locate a substring](#finding-the-read-in-a-longer-reference) | `bitfront::infix_locate(query, target)` | Score and one optimal target range |
| [Find overlapping hits](#finding-overlapping-hits) | `bitfront::infix_endpoints_at_most(query, target, k, visit)` | Calls `visit(end, score)` for each qualifying end |
| [Get the edit path](#reading-the-edit-path) | `bitfront::align(query, target)` | Score, target range and edit runs for a global alignment |
| [Align two substrings](#aligning-two-substrings) | `bitfront::local::locate(query, target)` | Maximum similarity, both ranges and their edit distance |

Use `prefix_`, `suffix_` or `infix_` on `distance` and `align` to [change which target ends are free](#choosing-an-alignment-mode). All three also support `locate`. Append `_at_most` to any of these functions and pass an inclusive cutoff `k` last. `Ok(None)` means the best score exceeds `k`.

Import `Alignment`, `Location`, `Run`, `Op`, `Cigar`, `CigarFormat` and `Error` from `bitfront`. These are Bitfront's own types, not aliases for rust-edlib types. Paths own their runs; CIGAR formatting and coordinate mapping borrow them.

For [affine gap penalties](#affine-gap-penalties), create a reusable `bitfront::affine::Aligner` with `new` or `two_piece`. Pass the alignment mode to `score`, `locate`, `summary` or `align`.

For [searching records in Rust](https://github.com/tmokveld/bitfront/blob/main/docs/search.md), compile patterns with `bitfront::search::Searcher::new(patterns, k, options)`. Use `search` for one record, `search_many` for a batch or `contains` for a yes/no answer. The default searches both strands with IUPAC matching. Use `Options::literal()` for case-sensitive bytes.

### Processing pairs in Rust

`batch::Aligner` accepts iterators of owned or borrowed byte sequences. Use `scores` or `alignments` for `(query, target)` pairs, and `scores_against` or `alignments_against` for many queries against a borrowed target.

```rust
use bitfront::{AlignmentSteps, affine::Mode, batch::{Aligner, Scoring}};

fn main() -> Result<(), bitfront::batch::Error> {
    let mut aligner = Aligner::new(Scoring::Levenshtein {
        mode: Mode::Infix, max_distance: Some(1),
    })?;
    let reference = b"TTACGATACGG";
    let reads = ["ACGTAC", "CCCCCC"];
    for (index, result) in aligner.alignments_against(reads, reference).enumerate() {
        match result? {
            Some(hit) => {
                let stats = hit.stats(reads[index].len(), reference.len());
                println!("{index}: {} edits, {} gaps", stats.edits, stats.gap_opens);
            }
            None => println!("{index}: miss"),
        }
    }
    Ok(())
}
```

The iterator processes at most 1,024 pairs per chunk and stops filling after 1 MiB of sequence data by default, excluding a shared reference. Use `set_batch_limits` to change both limits. The current Rayon pool supplies workers. Set `RAYON_NUM_THREADS=1` for serial execution. Already have a bounded slice of pairs? `score_batch` and `align_batch` return one result per slot. Neither collects more input. Drop the aligner to release retained scratch.

`AlignmentSteps::stats` works with single-pair and batch paths. Pass the **original** lengths, including clipped ends. `AlignmentStats::from_runs` accepts a borrowed run slice. Both count contiguous insertion and deletion runs separately, even when they touch.

## C and C++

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

For just the distance, use `bitfront_score`. See the [C guide](https://github.com/tmokveld/bitfront/blob/main/docs/c-api.md) for compilation, linking, ownership, cutoffs, parallel batches, reusable search panels and a Go example.

## Choosing an alignment mode

The mode controls how much of each input must align. Use Levenshtein distance to count edits or [affine and two-piece affine gap penalties](#affine-gap-penalties) to set separate costs for opening and extending a gap. All three models support the four modes below with an optional inclusive cutoff.

The read `GATTACA` appears in the middle of the reference `CCGATTACAGGG`. All four modes align the entire read (the query). The brackets show which part of the reference (the target) counts toward the score.

| Mode | Where the read must align | Target | Levenshtein distance |
| --- | --- | --- | ---: |
| Global (end-to-end) | Across the entire reference | `[CCGATTACAGGG]` | 5 |
| Prefix | At the start of the reference | `[CCGATTACA]GGG` | 2 |
| Suffix | At the end of the reference | `CC[GATTACAGGG]` | 3 |
| Infix (glocal or fitting) | Anywhere in the reference | `CC[GATTACA]GGG` | 0 |

Prefix alignment counts the two leading `C`s and skips the three trailing `G`s. Suffix alignment does the reverse.

If the read extends beyond the reference, use [`Mode::EndsFree`](#aligning-an-overlap) with either affine model to set a free overhang at each end. If you want the most similar region shared by the two inputs, use [local alignment](#aligning-two-substrings). It can leave both ends of both inputs unaligned.

## Comparing a read with a reference

Pass the read (query) first and the reference (target) second. `distance` returns the minimum number of edits needed to turn one into the other. Here the read `ACGTAC` is missing the middle `A` in the reference `ACGATAC`.

```rust
fn main() -> Result<(), bitfront::Error> {
    let read = b"ACGTAC";
    let reference = b"ACGATAC";

    assert_eq!(bitfront::distance(read, reference)?, 1);
    assert_eq!(bitfront::distance_at_most(read, reference, 1)?, Some(1));
    assert_eq!(bitfront::distance_at_most(read, reference, 0)?, None);
    Ok(())
}
```

The cutoff is inclusive, so a limit of 1 gives the exact distance, `Ok(Some(1))`. Lower the limit to 0 and the same comparison returns `Ok(None)` because the distance exceeds the limit. Bitfront returns `Error::InputTooLong` if the required dimensions or buffers are too large.

<details>
<summary>How Bitfront computes the distance</summary>

Each wavefront tracks how far the alignment can advance at a given cost, skipping runs of matching bytes. When the inputs differ in many places, Bitfront can switch to the bit-parallel Myers algorithm.

On x86-64, rust-edlib checks for AVX2 and AVX-512 at runtime. On ARM64, it can use NEON when the Rust target guarantees it. Portable implementations remain available without special build flags.

</details>

## Finding the read in a longer reference

Adding `TT` to the start of the reference and `GG` to the end raises the global distance from 1 to 5. Infix alignment skips both pairs of bases, so only the missing `A` counts.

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

If you only want exact matches, set the cutoff to `0`. Both Levenshtein and affine infix searches then use a linear-time substring search.

For prefix, suffix and infix searches, `*_distance` returns the edit count. `*_locate` also returns a half-open range you can use to slice the original reference.

```rust
fn main() -> Result<(), bitfront::Error> {
    let reference = b"TTACGATACGG";

    let left = bitfront::prefix_locate(b"TTACG", reference)?;
    let right = bitfront::suffix_locate(b"TACGG", reference)?;
    assert_eq!((left.score, left.target), (0, 0..5));
    assert_eq!((right.score, right.target), (0, 6..11));
    Ok(())
}
```

### Finding overlapping hits

For overlapping matches, `infix_endpoints_at_most(query, target, k, |end, score| { … })` visits each qualifying end once, in increasing order, without storing a list of alignments. To get a path for a particular end, call `suffix_align_at_most(query, &target[..end], score)`.

To search two patterns against the same text, use `infix_pair_endpoints_at_most([a, b], target, k, |index, end, score| { … })`. The callback receives the pattern index (`0` or `1`). Ends increase within each pattern, but results for the two patterns can interleave.

For many targets, compile equal-length byte patterns once with `InfixBatch::new(&[a, b, c], k)`. It returns `None` for an empty batch, mixed lengths or lengths outside `1..=64`. `batch.endpoints(target, |index, end, score| { … })` visits qualifying ends in increasing order within each pattern. Return `std::ops::ControlFlow::Continue(())` to keep searching or `Break(())` to stop the whole scan. Patterns match bytes literally and need not be distinct.

## Reading the edit path

The range `2..9` tells you where the read aligns. To find the missing base, call `infix_align`. Read the extended CIGAR `3=1D3=` from left to right: three matches, a one-base deletion, then three more matches.

```rust
use bitfront::{AlignmentSteps, CigarFormat, Op};

fn main() -> Result<(), bitfront::Error> {
    let read = b"ACGTAC";
    let reference = b"TTACGATACGG";
    let hit = bitfront::infix_align(read, reference)?;

    assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "3=1D3=");
    let gap = hit.steps().find(|step| step.op == Op::Delete).unwrap();
    assert_eq!(gap.query, 3..3);
    assert_eq!(gap.target, 5..6);
    assert_eq!(&reference[gap.target], b"A");
    Ok(())
}
```

`steps()` walks `hit.runs` without allocating. Each step gives the byte ranges in the original query and target. At a deletion, the query range is empty. At an insertion, the target range is empty. If you trim or edit the path, use `Steps::from_runs(runs, query_start, target_start)` to walk the result.

For the other modes, use `align`, `prefix_align` or `suffix_align`. All four alignment functions have an `_at_most` variant, as do the distance and location functions.

### Mapping bytes and ranges

Import `AlignmentSteps` to translate positions between the query and target in a Levenshtein, affine or local alignment. Positions start at zero in each original input.

In `3=1D3=`, query byte 3 lines up with reference byte 6. Reference byte 5 is the missing base. It maps to the gap just before query byte 3.

```rust
use bitfront::{AlignmentSteps, MappedPosition::{Byte, Gap}};

fn main() -> Result<(), bitfront::Error> {
    let hit = bitfront::infix_align(b"ACGTAC", b"TTACGATACGG")?;

    assert_eq!(hit.query_to_target(3), Some(Byte(6)));
    assert_eq!(hit.target_to_query(5), Some(Gap(3)));
    assert_eq!(hit.target_to_query(1), None); // free overhang
    assert_eq!(hit.project_query_range(2..4), Some(4..7));
    assert_eq!(hit.project_target_range(5..6), Some(3..3));
    Ok(())
}
```

Matches and mismatches map to `Byte`. A byte opposite a gap maps to `Gap(i)`, the boundary before byte `i` in the other input. The boundary can be anywhere from `0` (before the first byte) to the input length (after the last). Positions in free overhangs or outside the input return `None`.

When you project a half-open range, the result includes gaps between the first and last bytes, but excludes gaps at either edge. In the example, two query bytes span three reference bytes because the missing base falls between them. A range entirely inside one gap projects to an empty range at the gap boundary. Empty, reversed or partially unaligned source ranges return `None`.

Each lookup scans the runs from the start until it finds the answer, without allocating. If you have many positions in order, walk `steps()` once instead.

## Affine gap penalties

With Levenshtein distance, one six-base gap and six separate one-base gaps both cost 6. With affine penalties, you pay once to open each gap and then for every base in it, including the first. A gap of `n` bases costs `open + n * extend`.

`Aligner::new(2, 3, 1)` sets the mismatch cost to 2, the gap opening cost to 3 and the cost per base to 1. The missing `A` now costs 4: 3 to open the gap and 1 for the base.

```rust
use bitfront::affine::{Aligner, Mode};

fn main() -> Result<(), bitfront::affine::Error> {
    let mut aligner = Aligner::new(2, 3, 1)?;
    let read = b"ACGTAC";

    assert_eq!(aligner.score(read, b"ACGATAC", Mode::Global)?, 4);
    let hit = aligner.locate(read, b"TTACGATACGG", Mode::Infix)?;
    assert_eq!((hit.score, hit.query, hit.target), (4, 0..6, 2..9));
    assert_eq!(aligner.locate_at_most(read, b"TTACGATACGG", Mode::Infix, 3)?, None);
    Ok(())
}
```

You can reuse the same aligner across reads and modes to keep its scratch space. Choose the method based on how much detail you need:

- `score` returns the minimum cost.
- `locate` also returns the query and target ranges. Neither method needs to reconstruct the edit path.
- `align` returns the edit runs you need to produce a CIGAR or map coordinates.
- `summary` counts matching bytes and returns the same cost and ranges as `align` without storing the runs.

When several paths tie, `locate` can choose a different start from `align`. All four methods have an `_at_most` variant. Pass the inclusive cost limit after the mode. If the score is within the limit, you get the same result as you would without a cutoff.

### Aligning an overlap

Use `Mode::EndsFree` to align the end of the read `GATTACA` with the start of the reference `TTAGCAGGG`. Here the read extends two bases to the left of the reference, and the reference extends three bases to the right of the read.

```text
Read       GA[TTA-CA]
Reference    [TTAGCA]GGG
```

The leading `GA` and trailing `GGG` are free. The gap (`-`) opposite the `G` inside the brackets still costs 4.

```rust
use bitfront::affine::{Aligner, Mode};

fn main() -> Result<(), bitfront::affine::Error> {
    let mut aligner = Aligner::new(2, 3, 1)?;
    let overlap = Mode::EndsFree {
        query_prefix: 2, query_suffix: 0,
        target_prefix: 0, target_suffix: 3,
    };

    let hit = aligner.align(b"GATTACA", b"TTAGCAGGG", overlap)?;
    assert_eq!((hit.query, hit.target, hit.score), (2..7, 0..6, 4));
    Ok(())
}
```

Each limit sets the maximum number of bytes Bitfront can skip for free at that end. Set it to `0` to include that end in the alignment. Bitfront leaves free overhangs out of the edit runs and the match count.

Unlike local alignment, `EndsFree` requires the alignment to start at the beginning of at least one input and reach the end of at least one input. Here it starts at the first base of the reference and ends at the last base of the read. The overlap can be empty if the limits allow it.

### Charging less per base for long gaps

With two-piece affine scoring, Bitfront uses the cheaper of two formulas for each whole gap. Here `short` has a lower opening cost, so it is cheaper for the missing `A`. For six extra `A`s, `long` costs less because it charges only 1 per base.

```rust
use bitfront::affine::{Aligner, Gap, Mode};

fn main() -> Result<(), bitfront::affine::Error> {
    let short = Gap { open: 3, extend: 2 };
    let long = Gap { open: 7, extend: 1 };
    let mut aligner = Aligner::two_piece(2, short, long)?;
    let read = b"ACGTAC";

    assert_eq!(aligner.score(read, b"ACGATAC", Mode::Global)?, 5);
    assert_eq!(aligner.score(read, b"ACGAAAAAATAC", Mode::Global)?, 13);
    Ok(())
}
```

## Aligning two substrings

Use `local` when neither input has to align in full. Instead of minimizing an edit cost, local alignment maximizes similarity. A match scores +2, a mismatch −1, and each gap byte −2. Clipped ends score zero. In this example, six matches and a one-byte gap score 10:

```rust
use bitfront::{local, CigarFormat};

fn main() -> Result<(), bitfront::Error> {
    let (q, t) = (b"xxABCDEFy", b"zABC!DEFww");
    let hit = local::align_at_least(q, t, 10)?.unwrap();
    assert_eq!((&hit.query, &hit.target), (&(2..8), &(1..8)));
    assert_eq!((hit.score, hit.edits), (10, 1));
    assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "3=1D3=");
    assert_eq!(local::score_at_least(q, t, 11)?, None);
    Ok(())
}
```

`local::score` returns the maximum similarity. `local::locate` also gives both half-open byte ranges and the exact edit distance between them. `local::align` adds the runs. All three accept an inclusive minimum similarity via `_at_least`. If no bytes match, the optimum is zero with two empty ranges at the origin. Tied placements are not canonical.

For long flanks or many edits, Bitfront can switch from the wavefront search to SIMD Smith–Waterman. Both find the exact optimum, with quadratic time in the worst case. `locate` needs only linear scratch space; `align` reconstructs a path on the selected substrings. If the entire query must match somewhere in a long target, use `infix_locate` instead.

### Choosing affine local scores

Use `local::Aligner::new(reward, mismatch, open, extend)` to set the scoring scheme once and reuse it. A match adds `reward`, a mismatch subtracts `mismatch`, and a gap of `n` bytes subtracts `open + n * extend`. All four arguments are positive integers except `open`, which can be zero. In this example a single missing byte costs 8, so 12 matches and one gap score 16:

```rust
use bitfront::{local, CigarFormat};

fn main() -> Result<(), local::AffineError> {
    let mut a = local::Aligner::new(2, 6, 5, 3)?;
    let hit = a.align(b"xABCDEFGHIJKLy", b"zABCDEF!GHIJKLw")?;
    assert_eq!((hit.score, &hit.query, &hit.target), (16, &(1..13), &(1..14)));
    assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "6=1D6=");
    Ok(())
}
```

`score`, `locate` and `align` have the same inclusive `_at_least` variants as the free functions. Affine results report similarity rather than an edit count. `AlignmentSteps` maps the path in the original inputs.

For different short- and long-gap rates, use `local::Aligner::two_piece` with the same `affine::Gap` values as global alignment. Each insertion or deletion pays the cheaper price for its **whole** length, including the first extension. Here one gap costs `4 + 2 × 1 = 6`, the other `24 + 32 = 56`. Neither the score nor the path includes a clipping penalty.

```rust
use bitfront::{affine::Gap, local::Aligner, CigarFormat};

fn main() -> Result<(), bitfront::local::AffineError> {
    let mut a = Aligner::two_piece(2, 6, Gap { open: 4, extend: 2 }, Gap { open: 24, extend: 1 })?;
    let q = [[b'A'; 64], [b'C'; 64], [b'G'; 64]].concat();
    let t = [&q[..64], b"T", &q[64..128], &[b'T'; 32], &q[128..]].concat();
    let hit = a.align_at_least(&q, &t, 322)?.unwrap();
    assert_eq!(hit.score, 322);
    assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "64=1D64=32D64=");
    Ok(())
}
```

## Tests

Run `cargo test --locked` for the Rust library, CLI and API examples. For Python, install the checkout in a virtual environment with `python -m pip install ./bitfront-py`, then run `python -m unittest discover -s bitfront-py/tests`. The [C test instructions](https://github.com/tmokveld/bitfront/blob/main/docs/c-api.md#building-and-testing-from-source) cover native consumers and binary compatibility.

## Related projects

[rust-edlib](https://github.com/tmokveld/rust-edlib) is Bitfront’s bit-parallel backend for Levenshtein alignment. You can use it directly if you want a dependency-free Rust library for unit-cost alignment or need to report every target position tied for the best match.

## License

[MIT](https://github.com/tmokveld/bitfront/blob/main/LICENSE).

## Disclaimer

Much of Bitfront was generated through agentic engineering using AI coding agents.