# Bitfront

<p align="center">
  <img src="assets/bitfront.png" width="128" alt="Bitfront logo">
</p>

Bitfront is a Rust library for exact pairwise alignment of byte slices. It supports Levenshtein distance and [affine and two-piece affine gap penalties](#affine-gap-penalties).

All three models support global, prefix, suffix and infix alignment with an optional inclusive cutoff. With affine penalties, you can also [set a free overhang at each end](#aligning-an-overlap).

Bitfront uses a wavefront search inspired by [WFA2-lib](https://github.com/Marco-Sola-Lab/WFA2-lib). Each wavefront tracks how far the alignment can advance at a given cost, skipping over runs of matching bytes. For Levenshtein distance, Bitfront can switch to [rust-edlib's](https://github.com/tmokveld/rust-edlib) bit-parallel Myers scorer when edits are dense. For affine alignment, Bitfront combines bidirectional search with [Singletrack](https://doi.org/10.1093/bioinformatics/btag183) traceback.

## Add to your project

Bitfront is not published on crates.io. Use the repository's Git clone URL in your `Cargo.toml`:

```toml
[dependencies]
bitfront = { git = "https://github.com/tmokveld/bitfront.git" }
```

Bitfront requires Rust 1.89.0 or newer. Its [rust-edlib backend](https://crates.io/crates/rust-edlib) detects AVX-512F at runtime on x86-64 and can use it for multiword global scoring and traceback. Other CPUs use the portable backend. No build flags are needed.

## Comparing a read with a reference

The read `ACGTAC` is missing one `A` from the reference `ACGATAC`. Pass the read first (the query) and the reference second (the target). `distance` counts the edits needed to align both sequences end to end.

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

The cutoff is inclusive. `Ok(Some(1))` gives the exact distance, while `Ok(None)` means the distance exceeds the limit. `Error::InputTooLong` means the required dimensions or buffers are too large.

## Finding the read in a longer reference

Now add `TT` and `GG` around the same reference. A global alignment counts those four extra bases as edits. An infix alignment lets the read match anywhere inside the reference, so the missing `A` is still the only edit.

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

For an exact match, pass `0` as the cutoff. Both Levenshtein and affine infix searches then use a linear-time substring search.

If you know which end a read covers, use a prefix search to pin the start or a suffix search to pin the end. All three modes consume the whole read. Choose `*_distance` for the edit count or `*_locate` for the count and a half-open range in the original reference.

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

The range `2..9` tells us where the read aligns. To find the missing base, use `infix_align`. Its extended CIGAR, `3=1D3=`, shows three matches on either side of a one-base deletion.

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

`steps()` walks `hit.runs` without allocating. Each step gives the original byte ranges on both sides. A deletion leaves the query range empty at the gap position. An insertion leaves the target range empty. For a trimmed or edited path, use `Steps::from_runs(runs, query_start, target_start)`.

Use `align`, `prefix_align` or `suffix_align` for the other modes. Like the distance and location functions, each has an `_at_most` variant.

### Mapping bytes and ranges

Import `AlignmentSteps` to map coordinates on either a Levenshtein or an affine path. In `3=1D3=`, query byte 3 pairs with reference byte 6. Reference byte 5 sits in the gap just before query byte 3.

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

Positions are zero-based in the original inputs. Matches and mismatches map to `Byte`. An insertion or deletion maps to `Gap(i)`, the boundary before byte `i`, including `0` and the input length. Free overhangs and out-of-bounds positions return `None`.

A half-open range includes the columns from its first through its last byte. This includes gaps between those bytes, but no extra columns at either edge. A range inside one gap projects to an empty range at its boundary. Empty, reversed and partially unaligned source ranges return `None`. Each lookup scans runs up to the answer without allocating. For many ordered lookups, walk `steps()` once instead.

## Affine gap penalties

Levenshtein distance counts a gap of six bases as six edits, just like six separate one-base gaps. With affine penalties, you pay to open each gap, then to extend it by each base. A gap of length `n` costs `open + n * extend`.

`Aligner::new(2, 3, 1)` charges 2 for a mismatch, 3 to open a gap and 1 per gap base. The missing `A` now costs 4. Reuse the same aligner across reads and modes to keep its scratch space.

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

Use `score` for the minimum cost or `locate` for the cost and both byte ranges. Neither needs traceback.

Use `align` for edit runs, CIGARs or coordinate mapping. `summary` returns the same cost and ranges as `align` and counts matching bytes without storing the runs. When several paths tie, `locate` can choose a different start.

All four methods have an `_at_most` variant. Pass the inclusive cost limit after the mode. A successful cutoff leaves the result unchanged.

### Aligning an overlap

Suppose the read extends two bases to the left of the reference, and the reference extends two bases to the right of the read. `Mode::EndsFree` lets you ignore those overhangs while still charging for the gap inside the overlap.

```rust
use bitfront::affine::{Aligner, Mode};

fn main() -> Result<(), bitfront::affine::Error> {
    let mut aligner = Aligner::new(2, 3, 1)?;
    let overlap = Mode::EndsFree {
        query_prefix: 2, query_suffix: 0,
        target_prefix: 0, target_suffix: 2,
    };

    let hit = aligner.align(b"TTACGTAC", b"ACGATACGG", overlap)?;
    assert_eq!((hit.query, hit.target, hit.score), (2..8, 0..7, 4));
    Ok(())
}
```

Each limit is a maximum. Free overhangs don't appear in the edit runs or count as matches. The path must start at the beginning of at least one input and reach the end of at least one input. If the limits allow it, the overlap can be empty.

### Charging less per base for long gaps

With two-piece affine scoring, Bitfront chooses the cheaper of two costs for each whole gap. Here `3 + 2n` wins for the missing `A`. If the reference has six extra `A`s instead, `7 + n` wins.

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

## Benchmark results

Times are medians per pair. The benchmarks compare Bitfront `ab3f306` with the [WFA2-lib fork at `24748ec`](https://github.com/tmokveld/WFA2-lib/commit/24748eca999013d464e36e9e29e15596dafa8f3a) via [rust-wfa2 at `83d1b29`](https://github.com/tmokveld/rust-wfa2/tree/83d1b29cd06f8a7f8051b316d95ab0c5de7af073), using one thread and no WFA2 heuristics.

Edit rates describe changes to the template. Path timings include creating and dropping the result. The runners check scores and replay paths before timing.

### Levenshtein

The [Levenshtein benchmark](tools/align-bench/README.md) uses four fixed-seed DNA pairs per workload and 30 Criterion samples per engine. Bitfront and [rust-edlib 0.7.1](https://crates.io/crates/rust-edlib/0.7.1) use rust-edlib's portable kernel on arm64. WFA2 uses `MemoryHigh`.

Times are in **ns/pair**. Parentheses show each library's time divided by Bitfront's, before rounding. For the 1,024 bp targets, the extra 768 bases follow the template for global and prefix, precede it for suffix, and split evenly between both ends for infix.

#### Score only

| Search | Template bp | Query bp | Target bp | Edits | Distance | Bitfront | rust-edlib | WFA2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Global | 64 | 64 | 64 | 0% | 0 | 4 | 4 (0.99×) | 30 (7.00×) |
| Global | 1000 | 1001–1006 | 1000 | 5% | 48–49 | 1465 | 5205 (3.55×) | 2353 (1.61×) |
| Global | 10000 | 9996–10030 | 10000 | 10% | 938–966 | 130442 | 167970 (1.29×) | 564583 (4.33×) |
| Global | 256 | 253–261 | 1024 | 5% | 765–771 | 941 | 2111 (2.24×) | 129529 (137.66×) |
| Prefix | 256 | 253–261 | 1024 | 5% | 12–13 | 198 | 1585 (8.01×) | 425 (2.15×) |
| Suffix | 256 | 253–261 | 1024 | 5% | 12–13 | 212 | 1645 (7.77×) | 14378 (67.90×) |
| Infix | 256 | 253–261 | 1024 | 5% | 12–13 | 761 | 5263 (6.92×) | 14238 (18.71×) |

#### Score + path

| Search | Template bp | Query bp | Target bp | Edits | Distance | Bitfront | rust-edlib | WFA2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Global | 64 | 64 | 64 | 0% | 0 | 17 | 16 (0.96×) | 59 (3.53×) |
| Global | 1000 | 1001–1006 | 1000 | 5% | 48–49 | 2292 | 10473 (4.57×) | 2812 (1.23×) |
| Global | 10000 | 9996–10030 | 10000 | 10% | 938–966 | 346027 | 393041 (1.14×) | 602158 (1.74×) |
| Global | 256 | 253–261 | 1024 | 5% | 765–771 | 3972 | 3989 (1.00×) | 135284 (34.06×) |
| Prefix | 256 | 253–261 | 1024 | 5% | 12–13 | 336 | 4513 (13.44×) | 1935 (5.77×) |
| Suffix | 256 | 253–261 | 1024 | 5% | 12–13 | 348 | 4740 (13.60×) | 16138 (46.32×) |
| Infix | 256 | 253–261 | 1024 | 5% | 12–13 | 1117 | 9420 (8.43×) | 15631 (14.00×) |

<details>
<summary>Cutoff hits and misses (ns/pair)</summary>

Replacing 32 bases of each 256 bp query with `N` gives an exact distance of 32. All four pairs hit at 32 and miss at 31. The global target is 256 bp. The other targets are 1,024 bp.

| Search | Cutoff | Task | Bitfront | rust-edlib | WFA2 |
|---|---|---|---:|---:|---:|
| Global | 32 | Score | 632 | 490 (0.78×) | 1168 (1.85×) |
| Global | 32 | Path | 818 | 2758 (3.37×) | 1324 (1.62×) |
| Global | 31 | Score | 602 | 489 (0.81×) | 1125 (1.87×) |
| Global | 31 | Path | 555 | 1290 (2.32×) | 1042 (1.88×) |
| Prefix | 32 | Score | 954 | 1497 (1.57×) | 1703 (1.78×) |
| Prefix | 32 | Path | 1185 | 4358 (3.68×) | 3361 (2.84×) |
| Prefix | 31 | Score | 936 | 1480 (1.58×) | 1667 (1.78×) |
| Prefix | 31 | Path | 934 | 1598 (1.71×) | 1661 (1.78×) |
| Suffix | 32 | Score | 982 | 1550 (1.58×) | 36327 (36.98×) |
| Suffix | 32 | Path | 1166 | 4514 (3.87×) | 37594 (32.23×) |
| Suffix | 31 | Score | 941 | 1536 (1.63×) | 35755 (38.00×) |
| Suffix | 31 | Path | 924 | 1611 (1.74×) | 36114 (39.08×) |
| Infix | 32 | Score | 421 | 4772 (11.32×) | 35386 (83.97×) |
| Infix | 32 | Path | 1584 | 9179 (5.80×) | 37562 (23.71×) |
| Infix | 31 | Score | 410 | 4725 (11.53×) | 35269 (86.03×) |
| Infix | 31 | Path | 423 | 4683 (11.08×) | 34971 (82.72×) |

</details>

### Affine

The [affine benchmark](tools/align-bench/README.md#affine-searches) reuses aligners and rotates execution order over nine rounds. Both libraries use native CPU optimizations. Matches are free.

| Model | Mismatch | Gap of length `n` |
|---|---:|---|
| Affine | 2 | `5 + n` |
| Two-piece | 4 | `min(6 + 2n, 24 + n)` |

#### Long reads: score + path

Each workload uses four fixed-seed pairs. The runner measures **ms/pair** and **peak live heap in MiB** in separate processes. Heap includes aligner storage and returned paths, but excludes the inputs. Bitfront can split a long traceback into smaller pieces that share storage, so peak heap can drop as the input grows.

The WFA2 columns use `MemorySingletrack` and `MemoryUltraLow` (BiWFA). The pinned fork supports BiWFA with free ends, which upstream WFA2-lib v2.3.6 does not.

**Global alignment, 1% edits**

| Template | Model | Bitfront ms | Singletrack ms | BiWFA ms | Bitfront MiB | Singletrack MiB | BiWFA MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| 10 kb | Affine | 0.105 | 0.178 | 0.259 | 0.50 | 4.33 | 12.77 |
| 10 kb | Two-piece | 0.263 | 0.441 | 2.098 | 1.05 | 8.41 | 16.85 |
| 20 kb | Affine | 0.378 | 0.680 | 0.978 | 1.93 | 8.64 | 13.08 |
| 20 kb | Two-piece | 1.028 | 1.870 | 7.213 | 3.94 | 24.97 | 17.16 |
| 50 kb | Affine | 2.354 | 4.867 | 5.990 | 12.16 | 37.90 | 13.94 |
| 50 kb | Two-piece | 7.134 | 12.341 | 30.021 | 1.86 | 74.65 | 26.29 |
| 100 kb | Affine | 10.486 | 19.824 | 22.534 | 1.67 | 112.50 | 15.43 |
| 100 kb | Two-piece | 27.797 | 48.498 | 94.412 | 4.16 | 217.61 | 36.00 |

**10 kb templates, 5% edits**

Prefix, suffix and infix targets include 512 extra bases in total. The four-free-end case adds 32 bases on each side of the template and allows up to 64 free bases at each end of both inputs.

| Mode | Model | Bitfront ms | Singletrack ms | BiWFA ms | Bitfront MiB | Singletrack MiB | BiWFA MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| Global | Affine | 2.566 | 3.821 | 4.861 | 12.47 | 28.85 | 12.72 |
| Global | Two-piece | 6.364 | 10.857 | 27.287 | 1.92 | 53.37 | 20.99 |
| Prefix | Affine | 3.623 | 5.418 | 22.091 | 1.03 | 28.87 | 12.74 |
| Prefix | Two-piece | 10.742 | 14.598 | 116.348 | 2.17 | 53.38 | 25.09 |
| Suffix | Affine | 5.334 | 30.292 | 22.848 | 1.47 | 102.28 | 12.74 |
| Suffix | Two-piece | 12.563 | 59.420 | 129.114 | 2.41 | 155.34 | 41.41 |
| Infix | Affine | 6.879 | 30.187 | 54.243 | 1.43 | 102.28 | 12.74 |
| Infix | Two-piece | 18.964 | 59.233 | 392.806 | 2.33 | 155.34 | 33.25 |
| Four free ends | Affine | 2.374 | 5.825 | 5.493 | 10.02 | 28.85 | 12.72 |
| Four free ends | Two-piece | 7.266 | 14.798 | 28.538 | 2.35 | 53.37 | 20.99 |

<details>
<summary>Long reads: score only (ms/pair and peak heap in MiB)</summary>

These runs use the same pairs without traceback. WFA2 uses `MemoryHigh` or BiWFA.

**Global alignment, 1% edits**

| Template | Model | Bitfront ms | High ms | BiWFA ms | Bitfront MiB | High MiB | BiWFA MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| 10 kb | Affine | 0.094 | 0.170 | 0.152 | 0.03 | 4.13 | 12.45 |
| 10 kb | Two-piece | 0.228 | 0.481 | 1.072 | 0.13 | 4.15 | 12.48 |
| 20 kb | Affine | 0.397 | 0.647 | 0.450 | 0.05 | 4.17 | 12.56 |
| 20 kb | Two-piece | 0.912 | 1.979 | 2.821 | 0.26 | 8.30 | 12.60 |
| 50 kb | Affine | 2.240 | 4.604 | 2.724 | 0.15 | 4.32 | 12.88 |
| 50 kb | Two-piece | 6.347 | 12.010 | 10.935 | 0.53 | 12.55 | 21.13 |
| 100 kb | Affine | 9.588 | 19.242 | 10.967 | 0.31 | 4.53 | 13.39 |
| 100 kb | Two-piece | 26.471 | 48.404 | 34.657 | 1.06 | 25.12 | 29.87 |

**10 kb templates, 5% edits**

| Mode | Model | Bitfront ms | High ms | BiWFA ms | Bitfront MiB | High MiB | BiWFA MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| Global | Affine | 1.996 | 3.708 | 2.130 | 0.30 | 4.19 | 12.50 |
| Global | Two-piece | 6.036 | 10.679 | 9.970 | 1.06 | 12.43 | 20.76 |
| Prefix | Affine | 3.815 | 5.235 | 15.275 | 0.58 | 4.19 | 12.50 |
| Prefix | Two-piece | 11.891 | 14.160 | 79.588 | 2.07 | 12.43 | 24.83 |
| Suffix | Affine | 4.201 | 29.946 | 15.050 | 0.58 | 4.19 | 12.50 |
| Suffix | Two-piece | 12.614 | 59.671 | 82.657 | 2.07 | 12.43 | 24.83 |
| Infix | Affine | 10.769 | 30.059 | 42.557 | 0.97 | 4.19 | 12.50 |
| Infix | Two-piece | 20.267 | 59.596 | 325.897 | 3.22 | 12.43 | 28.91 |
| Four free ends | Affine | 2.224 | 5.565 | 2.402 | 0.32 | 4.19 | 12.50 |
| Four free ends | Two-piece | 6.509 | 14.871 | 10.588 | 1.69 | 12.43 | 20.76 |

</details>

<details>
<summary>Short alignments: scores, paths and match counts (ns/pair)</summary>

The global edit workloads use 1,000 bp queries. For the 90 bp gap, the runner inserted 30 copies of `CAG` into the target after introducing 1% edits. The tandem repeat and overlap workloads use [example reads](https://github.com/PacificBiosciences/trgt/tree/main/example). Ratios use unrounded times.

#### Score only

| Workload | Model | Pairs | Bitfront | WFA2 High | WFA2 / Bitfront |
|---|---|---:|---:|---:|---:|
| Global, 1% edits | Affine | 8 | 2404 | 3724 | 1.55× |
| Global, 1% edits | Two-piece | 8 | 4588 | 7377 | 1.61× |
| Global, 5% edits | Affine | 8 | 25165 | 40800 | 1.62× |
| Global, 5% edits | Two-piece | 8 | 72766 | 114604 | 1.57× |
| Global, 1% edits + 90 bp gap | Affine | 8 | 8951 | 20901 | 2.34× |
| Global, 1% edits + 90 bp gap | Two-piece | 8 | 18038 | 40909 | 2.27× |

#### Score + path

The four-free-end case allows 15 bp at each end of both inputs. The free-query-ends case allows 20 bp at the start and 40 bp at the end of the query.

| Workload | Model | Pairs | Bitfront | WFA2 Singletrack | WFA2 / Bitfront |
|---|---|---:|---:|---:|---:|
| Global, 1% edits | Affine | 8 | 2618 | 3886 | 1.48× |
| Global, 1% edits | Two-piece | 8 | 4834 | 7669 | 1.59× |
| Global, 5% edits | Affine | 8 | 28078 | 42161 | 1.50× |
| Global, 5% edits | Two-piece | 8 | 71328 | 103818 | 1.46× |
| Global, 1% edits + 90 bp gap | Affine | 8 | 10644 | 21242 | 2.00× |
| Global, 1% edits + 90 bp gap | Two-piece | 8 | 21531 | 37826 | 1.76× |
| Four free ends | Affine | 16 | 595 | 937 | 1.58× |
| Four free ends | Two-piece | 16 | 593 | 820 | 1.38× |
| Free query ends only | Affine | 8 | 3666 | 5542 | 1.51× |
| Global, tandem repeat | Affine | 32 | 704 | 2258 | 3.21× |

#### Alignment summaries

`summary` counts matching bytes without returning edit runs. The synthetic queries are 250 bp long. In a partial overlap, part of the query extends beyond the target. The unit-cost rows use the affine API with a mismatch cost of 1 and a gap cost of `n`.

| Workload | Model | Pairs | Bitfront | WFA2 Singletrack | WFA2 / Bitfront |
|---|---|---:|---:|---:|---:|
| Infix, exact match | Affine | 16 | 328 | 1122 | 3.42× |
| Infix, 1% edits | Affine | 16 | 6692 | 11591 | 1.73× |
| Infix, 5% edits | Affine | 16 | 45823 | 66612 | 1.45× |
| Infix, unrelated target | Affine | 4 | 230448 | 355635 | 1.54× |
| Global, 1% edits | Affine | 16 | 376 | 471 | 1.26× |
| Infix, full overlap | Affine | 62 | 4871 | 9178 | 1.88× |
| Infix, full overlap | Unit cost | 62 | 1691 | 3243 | 1.92× |
| Infix, partial overlap | Affine | 4 | 95818 | 153698 | 1.60× |
| Infix, partial overlap | Unit cost | 4 | 48781 | 67745 | 1.39× |

</details>

## License

[MIT](LICENSE).