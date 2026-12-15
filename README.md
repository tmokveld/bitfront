# Bitfront

<p align="center">
  <img src="assets/bitfront.png" width="128" alt="Bitfront logo">
</p>

Bitfront is a [Rust library](#rust-api) for exact pairwise alignment and [approximate search](docs/search.md), with a [command-line tool](docs/cli.md) for FASTA, FASTQ and plain text. Use Levenshtein distance to count edits. With [affine and two-piece affine gap penalties](#affine-gap-penalties), you can set separate costs for opening a gap and extending it.

All three cost models support [global, prefix, suffix and infix alignment](#choosing-an-alignment-mode) with an optional inclusive cutoff. Both affine models also let you [set a free overhang at each end](#aligning-an-overlap). For a region shared by two inputs, [local alignment](#aligning-two-substrings) maximizes similarity and can leave both ends of both inputs unaligned.

Bitfront uses a wavefront search inspired by [WFA2-lib](https://github.com/Marco-Sola-Lab/WFA2-lib). Each wavefront tracks how far the alignment can advance at a given cost, skipping runs of matching bytes. When the inputs differ in many places, Bitfront can switch to the bit-parallel Myers algorithm from [rust-edlib](https://github.com/tmokveld/rust-edlib) to compute Levenshtein distance. For affine alignment, it can combine [bidirectional wavefront search (BiWFA)](https://doi.org/10.1093/bioinformatics/btad074) with [Singletrack](https://doi.org/10.1093/bioinformatics/btag183) traceback.

The [benchmark guide](docs/benchmarks.md) links to CI timing and memory reports, x86-64 and ARM64 plots for alignment and search, and instructions for reproducing the comparisons.

## Add to your project

Bitfront requires Rust 1.89.0 or newer. Cargo fetches [rust-edlib](https://crates.io/crates/rust-edlib) from crates.io. To use a local Bitfront checkout from a neighboring project, add this to its `Cargo.toml`:

```toml
[dependencies]
bitfront = { path = "../bitfront" }
```

On x86-64, rust-edlib checks for AVX-512F at runtime and can use it for multiword global scoring and traceback. Other CPUs use the portable implementation. Neither requires special build flags.

## Rust API

For one alignment, pass two byte slices (`&[u8]`), query first and target second. Pairwise alignment compares bytes literally. Choose the function by the result you need:

| Task | Call | Result |
| --- | --- | --- |
| [Count edits](#comparing-a-read-with-a-reference) | `bitfront::distance(query, target)` | Minimum edits across both full inputs |
| [Locate a substring](#finding-the-read-in-a-longer-reference) | `bitfront::infix_locate(query, target)` | Score and one optimal target range |
| [Align two substrings](#aligning-two-substrings) | `bitfront::local::locate(query, target)` | Maximum similarity, both ranges and their edit distance |
| [Get the edit path](#reading-the-edit-path) | `bitfront::align(query, target)` | Score, target range and edit runs for a global alignment |
| [Find overlapping hits](#finding-the-read-in-a-longer-reference) | `bitfront::infix_endpoints_at_most(query, target, k, visit)` | Calls `visit(end, score)` for each qualifying end |

Use `prefix_`, `suffix_` or `infix_` on `distance` and `align` to [change which target ends are free](#choosing-an-alignment-mode). All three also support `locate`. Append `_at_most` to any of these functions and pass an inclusive cutoff `k` last. `Ok(None)` means the best score exceeds `k`.

Import `Alignment`, `Location`, `Run`, `Op`, `Cigar`, `CigarFormat` and `Error` from `bitfront`. These are Bitfront's own types, not aliases for rust-edlib types. Paths own their runs; CIGAR formatting and coordinate mapping borrow them.

For [affine gap penalties](#affine-gap-penalties), create a reusable `bitfront::affine::Aligner` with `new` or `two_piece`. Pass the alignment mode to `score`, `locate`, `summary` or `align`.

For [searching records in Rust](docs/search.md), compile patterns with `bitfront::search::Searcher::new(patterns, k, options)`. Use `search` for one record, `search_many` for a batch or `contains` for a yes/no answer. The default searches both strands with IUPAC matching. Use `Options::literal()` for case-sensitive bytes.

## Command-line alignment and search

Install from the repository root with `cargo install --locked --path cli`. To compare two literal strings, pass the query first and the target second:

```sh
bitfront align GATTACA GATACA
bitfront align --mode local GATTACA TTGATTACAGG
bitfront align --mode global --affine 2,3,1 GATTACA GATACA
bitfront distance GATTACA GATACA
```

`align` shows the score, byte ranges, extended CIGAR and aligned rows. Use `--format json`, `--format tsv` or `--format cigar` for scripts. `distance` and `align --score-only` skip traceback. See [pairwise scoring and cutoffs](docs/cli.md#aligning-two-strings).

To search records instead, this example reads FASTA from stdin and reports the best match within one edit:

```sh
printf '>ref\nTTACCTACGG\n' | bitfront search -p ACGTAC -k 1 --best
```

| Command | Default output |
| --- | --- |
| `bitfront search` | One TSV row per hit on stdout |
| `bitfront grep` | Alignments with surrounding context on stderr |
| `bitfront filter` | Selected records on stdout, preserving wrapping and qualities |
| `bitfront agrep PATTERN K` | Matching text lines on stdout |

For `search`, `grep` and `filter`, use `-p` for an inline pattern, `-f` for FASTA patterns or `-l` for one pattern per line. `-k` sets the maximum number of edits (default `0`).

Try the [worked examples](docs/examples.md) to compare a sickle-cell hemoglobin sequence with GRCh38, filter FASTQ reads or count overlapping repeats. See the [command-line guide](docs/cli.md) for matching rules, output formats and exit codes.

## Choosing an alignment mode

The mode controls how much of each input must align. The scoring model sets the cost of mismatches and gaps.

The read `GATTACA` appears in the middle of the reference `CCGATTACAGGG`. All four modes align the entire read (the query). The brackets show which part of the reference (the target) counts toward the score.

| Mode | Where the read must align | Target | Levenshtein distance |
| --- | --- | --- | ---: |
| Global (end-to-end) | Across the entire reference | `[CCGATTACAGGG]` | 5 |
| Prefix | At the start of the reference | `[CCGATTACA]GGG` | 2 |
| Suffix | At the end of the reference | `CC[GATTACAGGG]` | 3 |
| Infix (glocal or fitting) | Anywhere in the reference | `CC[GATTACA]GGG` | 0 |

Prefix alignment counts the two leading `C`s and skips the three trailing `G`s. Suffix alignment does the reverse.

If the read extends beyond the reference, you can leave part of the read unaligned too. Use [`Mode::EndsFree`](#aligning-an-overlap) with either affine model.

## Aligning two substrings

Use `local` when neither input has to align in full. A match scores +2, a mismatch −1, and each gap byte −2. Clipped ends score zero. In this example, six matches and a one-byte gap score 10:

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

Local alignment starts with a wavefront for similar inputs and can switch to SIMD Smith–Waterman for long flanks or many edits. Both find the exact optimum, with quadratic time in the worst case. `locate` needs only linear scratch space; `align` reconstructs a path on the selected substrings. If the entire query must match somewhere in a long target, use `infix_locate` instead.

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

For overlapping matches, `infix_endpoints_at_most(query, target, k, |end, score| { … })` visits each qualifying end once, in increasing order, without storing a list of alignments. To get a path for a particular end, call `suffix_align_at_most(query, &target[..end], score)`.

To search two patterns against the same text, use `infix_pair_endpoints_at_most([a, b], target, k, |index, end, score| { … })`. The callback receives the pattern index (`0` or `1`). Ends increase within each pattern, but results for the two patterns can interleave.

For many targets, compile equal-length byte patterns once with `InfixBatch::new(&[a, b, c], k)`. It returns `None` for an empty batch, mixed lengths or lengths outside `1..=64`. `batch.endpoints(target, |index, end, score| { … })` visits qualifying ends in increasing order within each pattern. Return `std::ops::ControlFlow::Continue(())` to keep searching or `Break(())` to stop the whole scan. Patterns match bytes literally and need not be distinct.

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

## Tests

Run `cargo test --locked` for the library tests and API examples.

## License

[MIT](LICENSE).