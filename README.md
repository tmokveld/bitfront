# Bitfront

<p align="center">
  <img src="assets/bitfront.png" width="128" alt="Bitfront logo">
</p>

Bitfront is a Rust library for exact pairwise alignment of byte slices. Use Levenshtein distance to count edits. With [affine and two-piece affine gap penalties](#affine-gap-penalties), you can set separate costs for opening a gap and extending it.

All three scoring models support [global, prefix, suffix and infix alignment](#choosing-an-alignment-mode) with an optional inclusive cutoff. Both affine models also let you [set a free overhang at each end](#aligning-an-overlap).

Bitfront uses a wavefront search inspired by [WFA2-lib](https://github.com/Marco-Sola-Lab/WFA2-lib). Each wavefront tracks how far the alignment can advance at a given cost, skipping runs of matching bytes. When the inputs differ in many places, Bitfront can switch to the bit-parallel Myers algorithm from [rust-edlib](https://github.com/tmokveld/rust-edlib) to compute Levenshtein distance. For affine alignment, it can combine [bidirectional wavefront search (BiWFA)](https://doi.org/10.1093/bioinformatics/btad074) with [Singletrack](https://doi.org/10.1093/bioinformatics/btag183) traceback.

The [benchmarks](docs/benchmarks.md) compare Bitfront with rust-edlib and WFA2-lib.

## Add to your project

Bitfront requires Rust 1.89.0 or newer. It is not published on crates.io, so add it as a Git dependency in your `Cargo.toml`:

```toml
[dependencies]
bitfront = { git = "https://github.com/tmokveld/bitfront.git" }
```

On x86-64, the [rust-edlib backend](https://crates.io/crates/rust-edlib) checks for AVX-512F at runtime and can use it for multiword global scoring and traceback. Other CPUs use the portable implementation. Neither requires special build flags.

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

Import `AlignmentSteps` to translate positions between the query and target in either a Levenshtein or an affine alignment. Positions start at zero in each original input.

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