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

Use `score` for the cost alone, `summary` for both ranges and the match count, or `align` for the full path. Affine paths support the same `cigar()` and `steps()` methods. The `_at_most` variants take a limit in penalty units after the mode.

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

The [Levenshtein](#levenshtein) and [affine](#affine) benchmarks report **median nanoseconds per pair**. Ratios use unrounded times.

Both benchmarks used [WFA2-lib](https://github.com/Marco-Sola-Lab/WFA2-lib) via [rust-wfa2 at `83d1b29`](https://github.com/tmokveld/rust-wfa2/tree/83d1b29cd06f8a7f8051b316d95ab0c5de7af073) with heuristics disabled.

### Levenshtein

The [Levenshtein benchmark](tools/align-bench/README.md) compares Bitfront with [rust-edlib 0.6.0](https://crates.io/crates/rust-edlib/0.6.0) and WFA2 in `MemoryHigh` mode. Both Rust entries used rust-edlib's portable kernel on arm64.

Both tables use the same four fixed-seed DNA pairs per workload and 30 Criterion samples. The infix rows place the 256 bp template between two 384 bp flanks.

#### Score only

These calls return the distance without constructing an edit path.

| Search | Template bp | Query bp | Target bp | Edit rate | Distance | Bitfront ns/pair | rust-edlib ns/pair | WFA2 ns/pair | rust-edlib / Bitfront | WFA2 / Bitfront |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| global | 64 | 64 | 64 | 0.00% | 0 | 4 | 4 | 28 | 1.06× | 7.47× |
| global | 1000 | 1001–1006 | 1000 | 5.00% | 48–49 | 1402 | 5816 | 2226 | 4.15× | 1.59× |
| global | 10000 | 9996–10030 | 10000 | 10.00% | 938–966 | 134165 | 170297 | 547056 | 1.27× | 4.08× |
| global | 256 | 253–261 | 1024 | 5.00% | 765–771 | 913 | 5832 | 126590 | 6.39× | 138.64× |
| prefix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 187 | 1558 | 408 | 8.33× | 2.18× |
| suffix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 201 | 1573 | 13950 | 7.84× | 69.55× |
| infix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 1093 | 5161 | 13762 | 4.72× | 12.60× |
| global ≤ 32 (4/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 596 | 1359 | 1113 | 2.28× | 1.87× |
| global ≤ 31 (0/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 575 | 1353 | 1070 | 2.35× | 1.86× |
| prefix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 906 | 1481 | 1692 | 1.63× | 1.87× |
| prefix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 872 | 1465 | 1617 | 1.68× | 1.86× |
| suffix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 934 | 1502 | 34222 | 1.61× | 36.64× |
| suffix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 892 | 1479 | 33528 | 1.66× | 37.57× |
| infix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 5423 | 4600 | 34078 | 0.85× | 6.28× |
| infix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 5387 | 4540 | 33639 | 0.84× | 6.24× |

#### Score + path

Timings include constructing and dropping the result. The runner checks scores and replays each path against its target span before timing.

| Search | Template bp | Query bp | Target bp | Edit rate | Distance | Bitfront ns/pair | rust-edlib ns/pair | WFA2 ns/pair | rust-edlib / Bitfront | WFA2 / Bitfront |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| global | 64 | 64 | 64 | 0.00% | 0 | 16 | 15 | 56 | 0.92× | 3.40× |
| global | 1000 | 1001–1006 | 1000 | 5.00% | 48–49 | 2201 | 10962 | 2773 | 4.98× | 1.26× |
| global | 10000 | 9996–10030 | 10000 | 10.00% | 938–966 | 348405 | 414535 | 571788 | 1.19× | 1.64× |
| global | 256 | 253–261 | 1024 | 5.00% | 765–771 | 3907 | 3841 | 130687 | 0.98× | 33.45× |
| prefix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 327 | 4704 | 1908 | 14.41× | 5.84× |
| suffix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 329 | 4843 | 15608 | 14.72× | 47.45× |
| infix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 1422 | 9494 | 15422 | 6.67× | 10.84× |
| global ≤ 32 (4/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 775 | 2824 | 1314 | 3.64× | 1.69× |
| global ≤ 31 (0/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 523 | 1378 | 997 | 2.63× | 1.91× |
| prefix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 1141 | 4380 | 3230 | 3.84× | 2.83× |
| prefix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 887 | 1565 | 1582 | 1.76× | 1.78× |
| suffix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 1092 | 4563 | 36202 | 4.18× | 33.16× |
| suffix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 866 | 1585 | 33834 | 1.83× | 39.08× |
| infix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 9952 | 9072 | 36005 | 0.91× | 3.62× |
| infix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 5429 | 4598 | 34048 | 0.85× | 6.27× |

### Affine

WFA2 used `MemoryHigh` for score-only calls and `MemorySingletrack` for traceback. Both libraries reused their aligners across pairs. The runner rotated the execution order over nine rounds.

The tables use three scoring models:

- **Affine:** a mismatch costs 2 and a gap of length `n` costs `5 + n`.
- **Two-piece:** a mismatch costs 4 and a gap costs `min(6 + 2n, 24 + n)`.
- **Unit cost:** a mismatch costs 1 and a gap costs `n`.

#### Score only

The global workloads use 1,000 bp queries. For the 90 bp gap, the runner inserted 30 copies of `CAG` into the target after introducing 1% edits.

| Global workload | Model | Pairs | Bitfront ns/pair | WFA2 High ns/pair | High / Bitfront |
|---|---|---:|---:|---:|---:|
| 1% edits | Affine | 8 | 2326 | 3659 | 1.57× |
| 1% edits | Two-piece | 8 | 4480 | 7593 | 1.69× |
| 5% edits | Affine | 8 | 26374 | 40318 | 1.53× |
| 5% edits | Two-piece | 8 | 70880 | 111120 | 1.57× |
| 1% edits + 90 bp gap | Affine | 8 | 9908 | 20310 | 2.05× |
| 1% edits + 90 bp gap | Two-piece | 8 | 20171 | 39662 | 1.97× |

#### Score + path

These timings include returning the aligned ranges and edit runs. With four free ends, up to 15 bp are free at each end of both inputs. With free query ends only, the limits are 20 bp at the start and 40 bp at the end. Bitfront and WFA2 returned identical scores, ranges and runs.

| Workload | Model | Pairs | Bitfront ns/pair | WFA2 Singletrack ns/pair | WFA2 / Bitfront |
|---|---|---:|---:|---:|---:|
| Global, 1% edits | Affine | 8 | 2487 | 3847 | 1.55× |
| Global, 1% edits | Two-piece | 8 | 4472 | 7286 | 1.63× |
| Global, 5% edits | Affine | 8 | 26115 | 40719 | 1.56× |
| Global, 5% edits | Two-piece | 8 | 70302 | 101651 | 1.45× |
| Global, 1% edits + 90 bp gap | Affine | 8 | 10214 | 20474 | 2.00× |
| Global, 1% edits + 90 bp gap | Two-piece | 8 | 21049 | 37654 | 1.79× |
| Four free ends | Affine | 16 | 525 | 880 | 1.68× |
| Four free ends | Two-piece | 16 | 543 | 769 | 1.42× |
| Free query ends only | Affine | 8 | 3489 | 5575 | 1.60× |
| Global, tandem repeat | Affine | 32 | 687 | 2261 | 3.29× |

#### Alignment summaries

These workloads use `summary` to count matching bytes without returning an edit path. Infix alignment finds the best match for a short query anywhere in a longer target. Global alignment compares the two inputs end to end.

In the partial-overlap cases, the matching region extends beyond one end of the target. The aligner still has to account for every byte of the query.

| Workload | Model | Pairs | Bitfront ns/pair | WFA2 Singletrack ns/pair | WFA2 / Bitfront |
|---|---|---:|---:|---:|---:|
| Infix, exact match | Affine | 16 | 303 | 1110 | 3.67× |
| Infix, 1% edits | Affine | 16 | 6578 | 11398 | 1.73× |
| Infix, 5% edits | Affine | 16 | 44878 | 65357 | 1.46× |
| Infix, unrelated target | Affine | 4 | 229864 | 353864 | 1.54× |
| Global, 1% edits | Affine | 16 | 323 | 447 | 1.38× |
| Infix, full overlap | Affine | 62 | 4719 | 9072 | 1.92× |
| Infix, full overlap | Unit cost | 62 | 1419 | 3420 | 2.41× |
| Infix, partial overlap | Affine | 4 | 92781 | 149531 | 1.61× |
| Infix, partial overlap | Unit cost | 4 | 44971 | 63172 | 1.40× |

## License

[MIT](LICENSE).