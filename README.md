# Bitfront

<p align="center">
  <img src="assets/bitfront.png" width="128" alt="Bitfront logo">
</p>

Bitfront is a Rust library for exact pairwise alignment of byte slices. It supports Levenshtein distance, and [affine and two-piece affine gap penalties](#affine-gap-penalties).

Both scoring models support global, prefix, suffix and infix alignment. All searches support an optional inclusive cutoff.

Bitfront uses a wavefront search inspired by [WFA2-lib](https://github.com/Marco-Sola-Lab/WFA2-lib). Each wavefront tracks how far the alignment can advance at a given cost, skipping over runs of matching bytes. For Levenshtein distance, Bitfront can switch to [rust-edlib's](https://github.com/tmokveld/rust-edlib) bit-parallel Myers scorer when edits are dense. For affine alignment, Bitfront uses [Singletrack](https://doi.org/10.1093/bioinformatics/btag183) traceback to recover the alignment path while storing only the match wavefronts.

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

## Affine gap penalties

Levenshtein distance counts a gap of six bases as six edits, just like six separate one-base gaps. With affine penalties, you pay to open each gap, then to extend it by each base. A gap of length `n` costs `open + n * extend`.

`Aligner::new(2, 3, 1)` charges 2 for a mismatch, 3 to open a gap and 1 per gap base. The missing `A` now costs 4. Reuse the same aligner across reads and modes to keep its scratch space.

```rust
use bitfront::affine::{Aligner, Mode};

fn main() -> Result<(), bitfront::affine::Error> {
    let mut aligner = Aligner::new(2, 3, 1)?;
    let read = b"ACGTAC";

    assert_eq!(aligner.score(read, b"ACGATAC", Mode::Global)?, 4);
    let hit = aligner.summary(read, b"TTACGATACGG", Mode::Infix)?;
    assert_eq!((hit.score, hit.matches, hit.target), (4, 6, 2..9));
    Ok(())
}
```

Use `score` for the cost alone. It keeps a rolling set of wavefronts and skips traceback. Use `summary` for both ranges and the match count, or `align` for the full path. Affine paths support the same `cigar()` and `steps()` methods. The `_at_most` variants take a limit in penalty units after the mode.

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

Each limit is a maximum. The path must start at the beginning of at least one input and reach the end of at least one input. If the limits allow it, the overlap can be empty.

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

The [Levenshtein](#levenshtein) and [affine](#affine) benchmarks report **median nanoseconds per pair**. Ratios use unrounded times. A ratio above 1× favors Bitfront.

Both benchmarks ran on an Apple M5 Pro (macOS 26.6.2, arm64) with Rust 1.99.1. They used [WFA2-lib](https://github.com/Marco-Sola-Lab/WFA2-lib) via [rust-wfa2 at `83d1b29`](https://github.com/tmokveld/rust-wfa2/tree/83d1b29cd06f8a7f8051b316d95ab0c5de7af073) with heuristics disabled.

### Levenshtein

The [Levenshtein benchmark](tools/align-bench/README.md) compares Bitfront with [rust-edlib 0.6.0](https://crates.io/crates/rust-edlib/0.6.0) and WFA2 in `MemoryHigh` mode. Both Rust entries used rust-edlib's portable kernel on arm64.

Both tables use the same four fixed-seed DNA pairs per workload and 30 Criterion samples per engine. The infix rows place the 256 bp template between two 384 bp flanks. For the bounded searches, the runner replaced 32 query bases with `N`. The same pairs hit at a cutoff of 32 and miss at 31.

#### Score only

These calls return the distance without constructing an edit path.

| Search | Template bp | Query bp | Target bp | Edit rate | Distance | Bitfront ns/pair | rust-edlib ns/pair | WFA2 ns/pair | rust-edlib / Bitfront | WFA2 / Bitfront |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| global | 64 | 64 | 64 | 0.00% | 0 | 4 | 4 | 30 | 1.05× | 7.28× |
| global | 1000 | 1001–1006 | 1000 | 5.00% | 48–49 | 1427 | 5812 | 2275 | 4.07× | 1.59× |
| global | 10000 | 9996–10030 | 10000 | 10.00% | 938–966 | 135476 | 170933 | 559672 | 1.26× | 4.13× |
| global | 256 | 253–261 | 1024 | 5.00% | 765–771 | 926 | 5914 | 127097 | 6.39× | 137.23× |
| prefix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 193 | 1571 | 398 | 8.14× | 2.06× |
| suffix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 205 | 1595 | 14024 | 7.79× | 68.46× |
| infix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 732 | 5207 | 13756 | 7.11× | 18.79× |
| global ≤ 32 (4/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 614 | 1389 | 1142 | 2.26× | 1.86× |
| global ≤ 31 (0/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 594 | 1379 | 1110 | 2.32× | 1.87× |
| prefix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 926 | 1507 | 1659 | 1.63× | 1.79× |
| prefix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 890 | 1486 | 1624 | 1.67× | 1.83× |
| suffix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 952 | 1530 | 34537 | 1.61× | 36.29× |
| suffix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 904 | 1521 | 34135 | 1.68× | 37.78× |
| infix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 409 | 4694 | 34305 | 11.49× | 83.96× |
| infix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 407 | 4629 | 33733 | 11.36× | 82.80× |

#### Score + path

Timings include constructing and dropping the result. The runner checks scores and replays each path against its target span before timing.

| Search | Template bp | Query bp | Target bp | Edit rate | Distance | Bitfront ns/pair | rust-edlib ns/pair | WFA2 ns/pair | rust-edlib / Bitfront | WFA2 / Bitfront |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| global | 64 | 64 | 64 | 0.00% | 0 | 16 | 15 | 57 | 0.93× | 3.52× |
| global | 1000 | 1001–1006 | 1000 | 5.00% | 48–49 | 2234 | 10980 | 2793 | 4.92× | 1.25× |
| global | 10000 | 9996–10030 | 10000 | 10.00% | 938–966 | 352642 | 416531 | 584180 | 1.18× | 1.66× |
| global | 256 | 253–261 | 1024 | 5.00% | 765–771 | 3906 | 3853 | 140622 | 0.99× | 36.00× |
| prefix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 321 | 4763 | 1923 | 14.84× | 5.99× |
| suffix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 343 | 4877 | 15738 | 14.23× | 45.90× |
| infix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 1076 | 9490 | 15496 | 8.82× | 14.40× |
| global ≤ 32 (4/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 784 | 2831 | 1318 | 3.61× | 1.68× |
| global ≤ 31 (0/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 527 | 1424 | 1032 | 2.70× | 1.96× |
| prefix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 1148 | 4488 | 3222 | 3.91× | 2.81× |
| prefix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 892 | 1617 | 1561 | 1.81× | 1.75× |
| suffix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 1127 | 4647 | 36399 | 4.12× | 32.29× |
| suffix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 894 | 1612 | 34057 | 1.80× | 38.08× |
| infix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 1532 | 9332 | 36175 | 6.09× | 23.62× |
| infix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 408 | 4669 | 34155 | 11.44× | 83.68× |

### Affine

The affine benchmark used `-C target-cpu=native`. WFA2 used `MemoryHigh` for score-only calls and `MemorySingletrack` for traceback. Both libraries reused their aligners across pairs. The runner rotated the execution order over nine rounds.

Reads for the tandem repeat and both overlap workloads came from the TRGT example.

The tables use three scoring models:

- **Affine:** a mismatch costs 2 and a gap of length `n` costs `5 + n`.
- **Two-piece:** a mismatch costs 4 and a gap costs `min(6 + 2n, 24 + n)`.
- **Unit cost:** a mismatch costs 1 and a gap costs `n`.

#### Score only

The global workloads use 1,000 bp queries. For the 90 bp gap, the runner inserted 30 copies of `CAG` into the target after introducing 1% edits.

| Global workload | Model | Pairs | Bitfront ns/pair | WFA2 High ns/pair | High / Bitfront |
|---|---|---:|---:|---:|---:|
| 1% edits | Affine | 8 | 2476 | 3926 | 1.59× |
| 1% edits | Two-piece | 8 | 4682 | 7705 | 1.65× |
| 5% edits | Affine | 8 | 27924 | 42245 | 1.51× |
| 5% edits | Two-piece | 8 | 72479 | 117344 | 1.62× |
| 1% edits + 90 bp gap | Affine | 8 | 10607 | 21445 | 2.02× |
| 1% edits + 90 bp gap | Two-piece | 8 | 20936 | 41948 | 2.00× |

#### Score + path

These timings include returning the aligned ranges and edit runs. With four free ends, up to 15 bp are free at each end of both inputs. With free query ends only, the limits are 20 bp at the start and 40 bp at the end. Bitfront and WFA2 returned identical scores, ranges and runs.

| Workload | Model | Pairs | Bitfront ns/pair | WFA2 Singletrack ns/pair | WFA2 / Bitfront |
|---|---|---:|---:|---:|---:|
| Global, 1% edits | Affine | 8 | 2530 | 4070 | 1.61× |
| Global, 1% edits | Two-piece | 8 | 4753 | 7772 | 1.64× |
| Global, 5% edits | Affine | 8 | 28397 | 42893 | 1.51× |
| Global, 5% edits | Two-piece | 8 | 72505 | 108385 | 1.49× |
| Global, 1% edits + 90 bp gap | Affine | 8 | 10641 | 21667 | 2.04× |
| Global, 1% edits + 90 bp gap | Two-piece | 8 | 21496 | 40021 | 1.86× |
| Four free ends | Affine | 16 | 558 | 940 | 1.68× |
| Four free ends | Two-piece | 16 | 583 | 833 | 1.43× |
| Free query ends only | Affine | 8 | 3702 | 5795 | 1.57× |
| Global, tandem repeat | Affine | 32 | 703 | 2391 | 3.40× |

#### Alignment summaries

These workloads use `summary` to count matching bytes without returning an edit path. Infix alignment finds the best match for a short query anywhere in a longer target. Global alignment compares the two inputs end to end.

In the partial-overlap cases, the matching region extends beyond one end of the target. The aligner still has to account for every byte of the query.

| Workload | Model | Pairs | Bitfront ns/pair | WFA2 Singletrack ns/pair | WFA2 / Bitfront |
|---|---|---:|---:|---:|---:|
| Infix, exact match | Affine | 16 | 325 | 1234 | 3.79× |
| Infix, 1% edits | Affine | 16 | 6966 | 11932 | 1.71× |
| Infix, 5% edits | Affine | 16 | 46284 | 67604 | 1.46× |
| Infix, unrelated target | Affine | 4 | 235229 | 361042 | 1.53× |
| Global, 1% edits | Affine | 16 | 342 | 466 | 1.36× |
| Infix, full overlap | Affine | 62 | 2914 | 5501 | 1.89× |
| Infix, full overlap | Unit cost | 62 | 639 | 1828 | 2.86× |
| Infix, partial overlap | Affine | 4 | 92818 | 146396 | 1.58× |
| Infix, partial overlap | Unit cost | 4 | 36648 | 50448 | 1.38× |

## License

[MIT](LICENSE).