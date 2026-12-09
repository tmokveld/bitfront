# Bitfront

<p align="center">
  <img src="assets/bitfront.png" width="128" alt="Bitfront logo">
</p>

Bitfront computes exact global, prefix, suffix, and infix Levenshtein alignments on byte slices. Ask for a score alone, a score with an edit path, or a score with just the matching prefix, suffix, or infix range. All support an optional inclusive cutoff.

## Add to your project

Bitfront is not published on crates.io. Use the repository's Git clone URL in your `Cargo.toml`:

```toml
[dependencies]
bitfront = { git = "https://github.com/tmokveld/bitfront.git" }
```

Bitfront requires Rust 1.89.0 or newer. Its [rust-edlib backend](https://crates.io/crates/rust-edlib) detects AVX-512F at runtime on x86-64 and can use it for multiword global scoring and traceback. Other CPUs use the portable backend. No build flags are needed.

## Comparing a read with a reference

It takes two edits to turn `ACGTAC` into `ACTTACC`: substitute `T` for `G`, then append `C`. Use `distance` to get that score, or `distance_at_most` to ask whether the read is within an edit limit.

```rust
fn main() -> Result<(), bitfront::Error> {
    let read = b"ACGTAC";
    let reference = b"ACTTACC";
    assert_eq!(bitfront::distance(read, reference)?, 2);

    // Two edits are allowed at the cutoff of 2, but not at the cutoff of 1.
    assert_eq!(bitfront::distance_at_most(read, reference, 2)?, Some(2));
    assert_eq!(bitfront::distance_at_most(read, reference, 1)?, None);
    Ok(())
}
```

## Matching part of a reference

Pass the read first and the reference second. These modes consume the whole read but only a contiguous part of the reference, which may be empty. Prefix and suffix scoring pin one end; `infix_distance` leaves both flanks free.

```rust
fn main() -> Result<(), bitfront::Error> {
    let reference = b"ACGTTAGC";
    // Left end: ACCT differs from the prefix ACGT by one substitution.
    assert_eq!(bitfront::prefix_distance(b"ACCT", reference)?, 1);
    assert_eq!(bitfront::prefix_distance_at_most(b"ACCT", reference, 0)?, None);
    // Right end: TAGC matches the suffix exactly.
    assert_eq!(bitfront::suffix_distance(b"TAGC", reference)?, 0);
    assert_eq!(bitfront::suffix_distance_at_most(b"TAGC", reference, 0)?, Some(0));
    // Anywhere: GTT is an internal match, so even with a cutoff of 1 the score is 0.
    assert_eq!(bitfront::infix_distance_at_most(b"GTT", reference, 1)?, Some(0));
    // Global scoring charges for the four leading bases that suffix scoring ignores.
    assert_eq!(bitfront::distance(b"TAGC", reference)?, 4);
    Ok(())
}
```

All scoring functions return a `Result`. With an inclusive cutoff `k`, `Ok(Some(d))` gives the exact distance and `Ok(None)` proves it exceeds `k`. `Error::InputTooLong` means the required dimensions or buffers cannot be accommodated, not that the cutoff was exceeded.

If you need to know *where* the query matched, `prefix_locate`, `suffix_locate`, and `infix_locate` return the score and one half-open byte range in the original target.

```rust
fn main() -> Result<(), bitfront::Error> {
    let target = b"ACGTTAGC";
    assert_eq!(bitfront::prefix_locate(b"ACG", target)?.target, 0..3);
    assert_eq!(bitfront::suffix_locate(b"TAGC", target)?.target, 4..8);
    let hit = bitfront::infix_locate_at_most(b"GTT", target, 1)?.unwrap();
    assert_eq!((hit.score, hit.target), (0, 2..5));
    Ok(())
}
```

## Getting an edit path

Use `align`, `prefix_align`, `suffix_align`, or `infix_align` to get one optimal alignment. Each has an `_at_most` variant: a hit includes the exact score and a path, and `Ok(None)` proves the score exceeds the cutoff. The `distance` functions do not construct paths.

```rust
fn main() -> Result<(), bitfront::Error> {
    let hit = bitfront::prefix_align(b"ACGT", b"ATCGTzz")?;
    assert_eq!(hit.score, 1);
    assert_eq!(hit.target, 0..5); // Only ATCGT is consumed.
    assert_eq!(hit.runs[1], bitfront::Run { op: bitfront::Op::Delete, len: 1 });
    assert_eq!(hit.cigar(bitfront::CigarFormat::Extended).to_string(), "1=1D3=");
    Ok(())
}
```

## How it works

Bitfront trims matching bytes from both ends for global distance, or just the pinned end for prefix and suffix distance. Its [WFA2-lib](https://github.com/Marco-Sola-Lab/WFA2-lib)-inspired wavefront searches in order of edit count and skips runs of equal bytes. When edits are dense, Bitfront can switch to [rust-edlib's](https://github.com/tmokveld/rust-edlib) bit-parallel Myers scorer.

For a global edit path, Bitfront uses the wavefront's progress to estimate both the work left and the traceback history it will need. It can switch to rust-edlib when restarting is likely to be cheaper, even if the path would fit in memory. The switch preserves the edit distance and the caller's cutoff; either engine may return a different optimal path on a tie.

## Tests

Run `cargo test --locked` for the library tests and API examples.

## Benchmark results

The [benchmark runner](tools/align-bench/README.md) compared Bitfront with [rust-edlib 0.6.0](https://crates.io/crates/rust-edlib/0.6.0) and [WFA2-lib via rust-wfa2 at `83d1b29`](https://github.com/tmokveld/rust-wfa2/tree/83d1b29cd06f8a7f8051b316d95ab0c5de7af073) on an Apple M5 Pro (arm64 macOS, rustc 1.99.1). Both Rust entries used rust-edlib's portable kernel, not AVX-512. WFA2 reused a `MemoryHigh` aligner with heuristics disabled. The tables show selected global, prefix, and suffix workloads; the runner does not benchmark infix.

Both tables use the same four fixed-seed DNA pairs per workload. Times are **median nanoseconds per pair** over 30 Criterion samples. Ratios use unrounded times: above 1× favors Bitfront.

### Score only

These calls return the distance without constructing an edit path.

| Search | Template bp | Query bp | Target bp | Edit rate | Distance | Bitfront ns/pair | rust-edlib ns/pair | WFA2 ns/pair | rust-edlib / Bitfront | WFA2 / Bitfront |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| global | 64 | 64 | 64 | 0.00% | 0 | 4 | 4 | 28 | 1.06× | 7.47× |
| global | 1000 | 1001–1006 | 1000 | 5.00% | 48–49 | 1402 | 5816 | 2226 | 4.15× | 1.59× |
| global | 10000 | 9996–10030 | 10000 | 10.00% | 938–966 | 134165 | 170297 | 547056 | 1.27× | 4.08× |
| global | 256 | 253–261 | 1024 | 5.00% | 765–771 | 913 | 5832 | 126590 | 6.39× | 138.64× |
| prefix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 187 | 1558 | 408 | 8.33× | 2.18× |
| suffix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 201 | 1573 | 13950 | 7.84× | 69.55× |
| global ≤ 32 (4/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 596 | 1359 | 1113 | 2.28× | 1.87× |
| global ≤ 31 (0/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 575 | 1353 | 1070 | 2.35× | 1.86× |
| prefix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 906 | 1481 | 1692 | 1.63× | 1.87× |
| prefix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 872 | 1465 | 1617 | 1.68× | 1.86× |
| suffix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 934 | 1502 | 34222 | 1.61× | 36.64× |
| suffix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 892 | 1479 | 33528 | 1.66× | 37.57× |

### Score + path

Each run includes the score and a path. Timings include constructing and dropping that result. The runner checks scores and replays each path against its target span before timing.

| Search | Template bp | Query bp | Target bp | Edit rate | Distance | Bitfront ns/pair | rust-edlib ns/pair | WFA2 ns/pair | rust-edlib / Bitfront | WFA2 / Bitfront |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| global | 64 | 64 | 64 | 0.00% | 0 | 16 | 15 | 56 | 0.92× | 3.40× |
| global | 1000 | 1001–1006 | 1000 | 5.00% | 48–49 | 2201 | 10962 | 2773 | 4.98× | 1.26× |
| global | 10000 | 9996–10030 | 10000 | 10.00% | 938–966 | 348405 | 414535 | 571788 | 1.19× | 1.64× |
| global | 256 | 253–261 | 1024 | 5.00% | 765–771 | 3907 | 3841 | 130687 | 0.98× | 33.45× |
| prefix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 327 | 4704 | 1908 | 14.41× | 5.84× |
| suffix | 256 | 253–261 | 1024 | 5.00% | 12–13 | 329 | 4843 | 15608 | 14.72× | 47.45× |
| global ≤ 32 (4/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 775 | 2824 | 1314 | 3.64× | 1.69× |
| global ≤ 31 (0/4 hit) | 256 | 256 | 256 | 12.50% | 32 | 523 | 1378 | 997 | 2.63× | 1.91× |
| prefix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 1141 | 4380 | 3230 | 3.84× | 2.83× |
| prefix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 887 | 1565 | 1582 | 1.76× | 1.78× |
| suffix ≤ 32 (4/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 1092 | 4563 | 36202 | 4.18× | 33.16× |
| suffix ≤ 31 (0/4 hit) | 256 | 256 | 1024 | 12.50% | 32 | 866 | 1585 | 33834 | 1.83× | 39.08× |

## License

[MIT](LICENSE).