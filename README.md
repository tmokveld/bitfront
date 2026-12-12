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

The [Levenshtein benchmark](tools/align-bench/README.md) compares Bitfront with [rust-edlib 0.7.1](https://crates.io/crates/rust-edlib/0.7.1) and WFA2 in `MemoryHigh` mode. Both Rust entries used rust-edlib's portable kernel on arm64.

Both tables use the same four fixed-seed DNA pairs per workload and 30 Criterion samples per engine. The infix rows place the 256 bp template between two 384 bp flanks. For the bounded searches, the runner replaced 32 query bases with `N`. The same pairs hit at a cutoff of 32 and miss at 31.

#### Score only

These calls return the distance without constructing an edit path.

| Search | Template bp | Query bp | Target bp | Edit rate | Distance | Bitfront ns/pair | rust-edlib ns/pair | WFA2 ns/pair | rust-edlib / Bitfront | WFA2 / Bitfront |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| global | 64 | 64 | 64 | 0.00% | 0 | 4 | 4 | 31 | 0.98× | 6.98× |
| global | 1000 | 1001–1006 | 1000 | 5.00% | 48–49 | 1555 | 5282 | 2375 | 3.40× | 1.53× |
| global | 10000 | 9996–10030 | 10000 | 10.00% | 938–966 | 142400 | 184169 | 584659 | 1.29× | 4.11× |
| global | 256 | 253–261 | 1024 | 5.00% | 765–771 | 973 | 2197 | 133349 | 2.26× | 137.04× |
| prefix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 201 | 1600 | 422 | 7.96× | 2.10× |
| suffix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 214 | 1652 | 14961 | 7.71× | 69.80× |
| infix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 799 | 5336 | 14584 | 6.68× | 18.25× |
| global ≤ 32 (4/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 648 | 504 | 1192 | 0.78× | 1.84× |
| global ≤ 31 (0/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 614 | 492 | 1153 | 0.80× | 1.88× |
| prefix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 978 | 1517 | 1738 | 1.55× | 1.78× |
| prefix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 947 | 1491 | 1705 | 1.57× | 1.80× |
| suffix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 992 | 1556 | 36596 | 1.57× | 36.91× |
| suffix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 945 | 1560 | 35838 | 1.65× | 37.93× |
| infix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 429 | 4805 | 36138 | 11.21× | 84.32× |
| infix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 421 | 4720 | 35910 | 11.22× | 85.33× |

#### Score + path

Timings include constructing and dropping the result. The runner checks scores and replays each path against its target span before timing.

| Search | Template bp | Query bp | Target bp | Edit rate | Distance | Bitfront ns/pair | rust-edlib ns/pair | WFA2 ns/pair | rust-edlib / Bitfront | WFA2 / Bitfront |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| global | 64 | 64 | 64 | 0.00% | 0 | 17 | 16 | 60 | 0.90× | 3.51× |
| global | 1000 | 1001–1006 | 1000 | 5.00% | 48–49 | 2422 | 10601 | 2942 | 4.38× | 1.21× |
| global | 10000 | 9996–10030 | 10000 | 10.00% | 938–966 | 362715 | 407379 | 612560 | 1.12× | 1.69× |
| global | 256 | 253–261 | 1024 | 5.00% | 765–771 | 4083 | 3994 | 139485 | 0.98× | 34.17× |
| prefix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 338 | 4702 | 1984 | 13.93× | 5.88× |
| suffix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 368 | 4845 | 16702 | 13.15× | 45.34× |
| infix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 1174 | 9590 | 16462 | 8.17× | 14.02× |
| global ≤ 32 (4/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 818 | 2783 | 1400 | 3.40× | 1.71× |
| global ≤ 31 (0/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 552 | 1312 | 1076 | 2.37× | 1.95× |
| prefix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 1207 | 4363 | 3416 | 3.62× | 2.83× |
| prefix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 936 | 1599 | 1665 | 1.71× | 1.78× |
| suffix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 1183 | 4563 | 38578 | 3.86× | 32.61× |
| suffix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 928 | 1620 | 36040 | 1.75× | 38.82× |
| infix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 1624 | 9180 | 38261 | 5.65× | 23.56× |
| infix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 432 | 4737 | 36082 | 10.96× | 83.46× |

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
| 1% edits | Affine | 8 | 2432 | 3904 | 1.61× |
| 1% edits | Two-piece | 8 | 4625 | 7763 | 1.68× |
| 5% edits | Affine | 8 | 27530 | 42315 | 1.54× |
| 5% edits | Two-piece | 8 | 75062 | 121344 | 1.62× |
| 1% edits + 90 bp gap | Affine | 8 | 10558 | 21595 | 2.05× |
| 1% edits + 90 bp gap | Two-piece | 8 | 21698 | 42536 | 1.96× |

#### Score + path

These timings include returning the aligned ranges and edit runs. With four free ends, up to 15 bp are free at each end of both inputs. With free query ends only, the limits are 20 bp at the start and 40 bp at the end. Bitfront and WFA2 returned identical scores, ranges and runs.

| Workload | Model | Pairs | Bitfront ns/pair | WFA2 Singletrack ns/pair | WFA2 / Bitfront |
|---|---|---:|---:|---:|---:|
| Global, 1% edits | Affine | 8 | 2617 | 4073 | 1.56× |
| Global, 1% edits | Two-piece | 8 | 4697 | 7852 | 1.67× |
| Global, 5% edits | Affine | 8 | 28086 | 42797 | 1.52× |
| Global, 5% edits | Two-piece | 8 | 74026 | 110818 | 1.50× |
| Global, 1% edits + 90 bp gap | Affine | 8 | 10318 | 21741 | 2.11× |
| Global, 1% edits + 90 bp gap | Two-piece | 8 | 21660 | 41367 | 1.91× |
| Four free ends | Affine | 16 | 560 | 938 | 1.67× |
| Four free ends | Two-piece | 16 | 578 | 810 | 1.40× |
| Free query ends only | Affine | 8 | 3684 | 5792 | 1.57× |
| Global, tandem repeat | Affine | 32 | 693 | 2397 | 3.46× |

#### Alignment summaries

These workloads use `summary` to count matching bytes without returning an edit path. Infix alignment finds the best match for a short query anywhere in a longer target. Global alignment compares the two inputs end to end.

In the partial-overlap cases, the matching region extends beyond one end of the target. The aligner still has to account for every byte of the query.

| Workload | Model | Pairs | Bitfront ns/pair | WFA2 Singletrack ns/pair | WFA2 / Bitfront |
|---|---|---:|---:|---:|---:|
| Infix, exact match | Affine | 16 | 322 | 1134 | 3.53× |
| Infix, 1% edits | Affine | 16 | 6834 | 11811 | 1.73× |
| Infix, 5% edits | Affine | 16 | 46083 | 67279 | 1.46× |
| Infix, unrelated target | Affine | 4 | 231781 | 357156 | 1.54× |
| Global, 1% edits | Affine | 16 | 341 | 465 | 1.36× |
| Infix, full overlap | Affine | 62 | 2830 | 5384 | 1.90× |
| Infix, full overlap | Unit cost | 62 | 637 | 1503 | 2.36× |
| Infix, partial overlap | Affine | 4 | 90385 | 142208 | 1.57× |
| Infix, partial overlap | Unit cost | 4 | 35487 | 50016 | 1.41× |

## License

[MIT](LICENSE).