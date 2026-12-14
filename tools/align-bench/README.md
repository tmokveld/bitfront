# Running the alignment benchmark

The benchmark compares Bitfront, direct calls to [the same rust-edlib release from crates.io](https://crates.io/crates/rust-edlib), and WFA2-lib on identical byte slices. By default it reports **score** and **path** rows separately for global, prefix, suffix and infix alignment. Use `--task score`, `--task path` or `--task both` to select.

Score rows request no traceback. Path rows time production and drop of the owned result: Bitfront and rust-edlib both return one optimal target span and coalesced runs (`align_runs` for direct rust-edlib); WFA2 returns a packed SAM CIGAR. The heap comparison uses the same calls. WFA2 reuses one single-threaded `MemoryHigh` aligner per case and task, with heuristics disabled; only path rows use alignment scope. Before timing, each path is replayed against the original query and reported target range, and its edit cost is checked against the unbounded distance. Ties need not choose the same path or span.

The [CI benchmark](../../.github/workflows/benchmark.yml) builds WFA2-lib with a C/C++ toolchain, Make, CMake 3.16 or newer, and `libclang`. Bitfront itself does not need these tools.

From the repository root, run the locked release benchmark:

```sh
RUSTUP_TOOLCHAIN=1.99.1 sh tools/align-bench/run.sh
```

By default, Criterion takes 30 samples per engine and workload. One iteration aligns all four fixed-seed pairs; the table divides Criterion’s median time per iteration by four. `--smoke` uses one pair, a smaller panel, and 10 samples per engine. Use `--samples N` (or `--sample-size N`) to override either default; Criterion requires at least 10.

The script writes the timing table to stdout first, followed by a **Score memory** table, a **Path memory** table, or both, according to `--task`. Criterion’s progress and confidence intervals go to stderr. Estimates and samples are saved under `tools/align-bench/target/criterion` by default (`CRITERION_HOME` overrides this). Path group IDs end in `-path`; their direct rust-edlib series is `rust-edlib-runs`, distinct from older unit-path measurements. Score IDs are unchanged. For timing only, with native Criterion filters, run `cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --bench align -- --help`. The [benchmark results](../../docs/benchmarks.md#levenshtein) show score-only and score-plus-path timings separately for the same workloads.

Memory is measured in a separate process on macOS and glibc Linux; the timing process never loads allocation hooks. **Peak B** is the most live heap for one engine across the same seeded pairs, not a sum or a median. It counts allocator-usable bytes (including size-class rounding) for Rust and native C allocations. WFA2 starts with a fresh aligner per row; its construction, retained buffers and owned results all count. Each result is dropped before the next pair. **Returned B** is the largest amount freed by dropping a path result, already included in peak; the two maxima can come from different pairs. On a cutoff miss, work can use heap without returning any. A zero peak means no heap allocation, not zero memory: stack, input buffers, allocator metadata and process RSS are not measured.

Both memory tables show each engine’s peak heap divided by Bitfront’s peak heap for the same row. `2.00×` means the engine used twice as much heap as Bitfront. A dash (`—`) means Bitfront used zero heap bytes, so no ratio is defined. Returned-path sizes stay in bytes.

The timing and memory tables show the unedited **Template bp**, the actual **Query bp** and **Target bp**, and the unbounded **Exact distance** (even for cutoff misses). Values that differ across pairs are shown as ranges. **Global extra edits** is the exact distance minus the absolute query–target length difference, computed separately for each pair before taking the range. It is shown as `—` for prefix and suffix searches.

On macOS, if `bindgen` cannot find Homebrew LLVM, set `LIBCLANG_PATH="$(brew --prefix llvm)/lib"`.

To time one workload, pass `--case MODE TEMPLATE_BP RATE_BP [CUTOFF]`. `MODE` is `global`, `prefix`, `suffix`, or `infix`; `TEMPLATE_BP` is the positive unedited length in bases, and `RATE_BP` is the number of edits per 10,000 template bases (0–10000). Omit `CUTOFF` for an unbounded search. For example, this measures traceback on a 10,000 bp template at 1% edits against a 40,000 bp target:

```sh
sh tools/align-bench/run.sh --task path --case prefix 10000 100 --samples 50
```

Prefix, suffix and infix cases add three times the template length in free target bases. Prefix and suffix cases put them at the free end. Infix splits them evenly between both ends, with any odd base on the right. The same seed gives all three modes the same query and template. To measure both score and path on a 256 bp template with 384 bases on each side:

```sh
sh tools/align-bench/run.sh --case infix 256 500
```

Custom global cases can add trailing bases to the generated target with `--flank BP` (a nonnegative integer, default 0). To select the standard flanked global workload:

```sh
sh tools/align-bench/run.sh --task path --case global 256 500 --flank 768
```

Add `--swap` to a custom global case to exchange its query and target after generation, without changing the seeds. Reports mark these rows as `global (swapped)` and show lengths in the measured orientation. Swapped Criterion IDs add `-swap` before the optional `-path` suffix; unswapped IDs are unchanged. The `--flank` and `--swap` flags may precede or follow `--case`, but cannot be used with `--smoke` or with prefix, suffix or infix cases.

Numeric bounded `--case` inputs replace selected template bases with `N`, which never occurs in the other input. The standard and smoke panels include hits at `CUTOFF=32` and misses at `31` for all four searches. These prefix, suffix and infix cases use a 256 bp query and a 1,024 bp target. Both panels also include `--case infix 256 312 7` and `--case infix 256 312 8`: the same eight edits just outside and exactly at the cutoff.

The standard panel also includes a 10,000 bp global miss at `999` and hit at `1000` on the same four pairs. Run `sh tools/align-bench/run.sh --case global 10000 1000 999` (change the last argument for the hit) to get score and owned-path timings and their separate heap tables.

The standard panel (including CI, not `--smoke`) adds named controls. For each pair, `d` is its unbounded rust-edlib distance, computed before timing and heap sampling. A cutoff range in the table is **not one shared bound**.

| `--case` name | What differs |
|---|---|
| `mixed-below`, `mixed-at` | Same four 10,000 bp global pairs with shared-alphabet substitutions and indels, at `d−1` and `d`. |
| `sparse-loose`, `noisy-ends` | 10,000 bp global pairs at `4096`. Eight dispersed substitutions, or 80 substitutions at each end around a seven-base shift with eight interior substitutions. |
| `infix-early`, `infix-late` | Same 256 bp exact match seven bases from either end of a 16,384 bp target. |
| `infix-repeat` | Repeating 32 bp motif, eight marked substitutions, cutoff `d−1`. |
| `infix-unbounded`, `infix-vacuous` | Same 2,048 bp periodic query and one-edit hit after a long unrelated prefix, unbounded or at the query length. |
| `infix-mixed-below`, `infix-mixed-at` | Same 12.5% nominal rate as the 31/32 controls, but with shared-alphabet substitutions and indels in the flanked 256 bp template, at `d−1` and `d`. |

Run one without the rest of the panel:

```sh
sh tools/align-bench/run.sh --case mixed-below   # also: mixed-at, sparse-loose
```

## ARM64 and AVX-512 figures

The [cross-platform figure](../../docs/benchmarks.md#arm64-and-avx-512) compares Bitfront with both search engines in [sassy 0.3.1](https://crates.io/crates/sassy/0.3.1) and the pinned WFA2 fork. The `figures` feature enables Sassy and native WFA2 code generation only in this benchmark workspace.

Build and run **on each machine**, using Rust 1.99.1 and its native C toolchain. Pass the uncompressed GRCh38 no-alt analysis set FASTA with its `.fai` index alongside it. On a cluster, run the entire command on the allocated compute node, not the login node. The runner requires NEON on ARM64 or AVX-512F and AVX-512BW on x86-64.

```sh
RAYON_NUM_THREADS=1 RUSTFLAGS="-C target-cpu=native" \
  cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features figures --bench figures -- /path/to/human_GRCh38_no_alt_analysis_set.fasta > arm64.csv
```

To rerun just the best-hit comparison, replace the FASTA path with `--sassy`. This produces only the Sassy rows; keep the other two comparisons when updating an existing CSV.

Use `avx512.csv` for the x86-64 run. Compare the input fingerprints printed to stderr. Put both CSVs in the same directory and pass it to the Python 3 renderer to generate `comparison.svg`:

```sh
python3 tools/align-bench/plot.py assets/benchmarks
```

The CSVs contain all nine rounds in nanoseconds per record, scan or pair. For each workload the runner warms each engine for at least 200 ms, then doubles its sweep count until the sample takes at least 5 ms. It rotates engine order between rounds and excludes input generation, reusable panel construction, validation and file I/O. It times the libraries' native results without converting them to a common representation.

Each row also records `peak_heap_bytes`. A separate process on macOS or glibc Linux measures peak live heap across two sweeps of the same inputs, starting with a fresh engine. This includes pattern compilation, retained buffers and native results, but not input data, validation, stack space or allocator metadata. It is not process RSS. The figure uses the fastest competitor by median time for **both** ratios. If Bitfront uses zero heap, the row shows bytes and a dash instead of a heap ratio.

- **Sassy:** Four seeds each generate one pattern and 64 independent 1,024 bp records. Half contain a copy with substitutions, insertions and deletions sampled at distinct sites. The edit count equals `k` except for the 128 bp rows, which share the same six-edit inputs. `infix_align_at_most` and both Sassy best-match calls must agree with unbounded rust-edlib after applying the cutoff.
- **Sassy2:** Take 1,048,576 bases from each of `chr1` through `chr16` at zero-based offset 10,000,000, moving to 40,000,000 if the first window is all `N`. Draw 128 fixed-seed 23 bp patterns from these windows in chromosome order, cycling through the windows. Each smaller panel is a prefix of this list. Time one pass through all 16 uppercase records, one record at a time, with Bitfront `search_prepared` and Sassy2 `search_encoded_patterns`. Both search both strands with IUPAC matching and `k = 3`. The multiset of pattern, strand, end and cost must match for every record. Bitfront returns owned matches; Sassy2 lends its result buffer.
- **WFA2-lib:** Use the [global affine path comparison](#affine-searches) at 1% planted edits. Four fixed-seed pairs per length are shared by all three aligners.

Every panel replays the paths before timing. Tied alignments can use different starts or edit operations.

## Local alignment

```sh
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --bench local
```

The panel times Bitfront's `score`, `locate` and `align` separately. **SW score** is a scalar, rolling-row Smith–Waterman baseline for `score` only, using identical scoring (+2 match, −1 mismatch, −2 per gap byte). Before timing, the runner checks the three similarities against Smith–Waterman, verifies the located spans' edit distance and replays each path. Times are median ns/pair over nine rotating rounds. A separate process measures peak live heap in bytes, including owned results but excluding inputs and stack storage.

`Template bp` is the unedited core. Four fixed-seed pairs share the same template and planted edit sites when only the flanks change. `Q clip` and `T clip` are incompatible bytes added **per end** of the query and target. Additional core bytes may also be clipped by the optimum. `Penalty` is the observed range of combined input lengths minus maximum similarity, including all clips and three units per internal edit.

To run one case, pass `--case TEMPLATE_BP RATE_BP QUERY_CLIP TARGET_CLIP`. For example, plant 1% edits in a 1,000 bp core and add 32 bytes on each of the four ends:

```sh
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --bench local -- --case 1000 100 32 32
```

### Parasail SIMD comparison

The optional `parasail` benchmark feature adds [Parasail 2.6.2](https://github.com/jeffdaily/parasail/releases/tag/v2.6.2) striped, prefix-scan and diagonal Smith–Waterman to the same local panel. Build the static library once in the benchmark target directory, or set `PARASAIL_LIB_DIR` to the absolute directory containing `libparasail.a`.

```sh
dir=tools/align-bench/target
git clone --depth 1 --branch v2.6.2 https://github.com/jeffdaily/parasail.git "$dir/parasail-2.6.2"
cmake -S "$dir/parasail-2.6.2" -B "$dir/parasail-build" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DBUILD_SHARED_LIBS=OFF -DWITH_OPENMP=OFF
cmake --build "$dir/parasail-build" --target parasail --parallel
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --features parasail --bench local
```

Append the same `-- --case` arguments for a single workload. Use nonempty inputs up to 16,382 bytes each. The runner checks that the 16-bit dispatchers return SIMD results without saturation. The default matrix scores matches +2 and mismatches −1, including distinct `X` and `Y` flank symbols.

For affine local alignment, pass `--affine MATCH MISMATCH OPEN EXTEND` before the optional `--case`. For example, to use the paper's scoring:

```sh
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --features parasail --bench local -- --affine 2 6 5 3
```

Bitfront charges `OPEN + n * EXTEND` per gap. Parasail charges opening **instead of** extension for the first byte, so this example passes Parasail `open=8, extend=3`. `Penalty` is `MATCH * (query length + target length) − 2 * similarity`, halved for even match rewards. The scalar baseline uses the affine Smith–Waterman recurrence. The runner checks both located ranges with a global affine reference and replays each path using the original scores. Each Bitfront task reuses its own aligner; heap measurements include scratch growth from a fresh aligner. Omit `--features parasail` to run the same panel without the native library.

Compare `score` with the three Parasail score columns, and `align` with the three path columns. Parasail score calls also report ends, not starting positions. Path calls include native traceback and owned packed CIGAR extraction. All paths are replayed before timing, allowing different optimal spans. Matrix construction is outside timing and heap sampling; query profile creation, result allocation and destruction are included per pair.

### Local wavefront comparison

The `lwfa` feature adds the [authors’ C++ lWFA and lBiWFA kernels](https://github.com/ljw20180420/wavefront_local/tree/c9a1b4c5740ffe8005f588c7cc02c864ea44454e/cpp/src) to the same panel. It selects `--affine 2 6 5 3` and rejects other scoring schemes. Use a C++23 compiler and either set `LWFA_INCLUDE_DIR` to the checkout's `cpp/src` or run:

```sh
dir=tools/align-bench/target/wavefront_local
git clone https://github.com/ljw20180420/wavefront_local.git "$dir"
git -C "$dir" checkout --detach c9a1b4c5740ffe8005f588c7cc02c864ea44454e
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --features lwfa --bench local
```

Use `--features lwfa,parasail` to include Parasail, or append `-- --case 1000 100 0 0` for one workload. The upstream `bowtie_wfa` template uses doubled penalties (mismatch 16, opening 10, extension 8, clip 2). `lWFA score` skips traceback but still keeps the wave history. `lWFA path` includes `track` and reversal. lBiWFA has no score-only entry point: `lBiWFA path` includes its native path and `eval_score`. Each task reuses its own buffers. Native paths use one byte per column including clips, not Bitfront runs. Before timing, the runner checks scores against the scalar oracle and replays paths on both inputs, including clipping and affine gap charges.

The upstream headers are unmodified. The harness reserves extra diagonal space in both bidirectional tables for the stopping rule's extra score levels. It builds with `-fwrapv` for unused empty-row index arithmetic and `-ftrivial-auto-var-init=zero` for unused coordinates from unsuccessful overlaps. Combined input length is limited to 32,767 bytes for signed wave-history indexes. lWFA memory can grow quadratically with clipping and edits; use `--case` to start small.

## Affine searches

```sh
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --bench affine
```

This compares Bitfront's `score`, `locate`, `summary` and `align`. Affine costs are 2 for a mismatch and `5 + n` for a gap. Two-piece costs are 4 and `min(6 + 2n, 24 + n)`. The ×32 rows measure the cost of scaling all penalties equally. This changes the reported scores but leaves the optimal placements unchanged.

Each row uses four fixed-seed pairs. Rates are planted edit rates on the template. Global templates have 512 bytes; the 96-byte gaps are added after 1% edits. Prefix, suffix and 5% infix use a 128-byte template in 1,024 bytes. The exact and one-edit infix cases use 64 in 4,096. The repeat uses an eight-byte motif, eight marked substitutions and a 1,024-byte target. The two zero-cutoff repeats instead change only the last byte of the 256-byte needle and search in both orientations, with both free ends on the longer input. The overlap allows 16 free bytes at each end of both inputs. Bounded infix reuses the same pairs at each pair's optimum and one below it.

The runner checks scores and warms a separate aligner per operation before timing. It rotates the order over nine rounds and reports median ns/pair including result destruction. A separate process with the same heap hooks as above measures peak live bytes over two sweeps, starting with a fresh aligner **per operation and workload**. This includes growth, retained scratch space and owned results, but excludes inputs and buffers from other operations.

For an exact end-to-end comparison with the pinned WFA2-lib, pass `--case global TEMPLATE_BP RATE_BP`. Both WFA2 modes use one thread with heuristics off. The default `--task score` compares Bitfront `score` with `MemoryHigh` and `MemoryUltraLow` (BiWFA) in score-only scope, without retaining traceback history.

```sh
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features rust-wfa2/native --bench affine -- --case global 100000 500
```

Add `--two-piece` to use Bitfront `Aligner::two_piece` and WFA2 `gap_affine_2p` on the same four seeded pairs. Matches are free. Each mismatch costs 4 and each whole insertion or deletion of length `n` costs `min(6 + 2n, 24 + n)`. Without this flag, mismatches cost 2 and gaps cost `5 + n`.

```sh
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features rust-wfa2/native --bench affine -- --two-piece --case global 10000 500
```

For **free-end searches**, replace `global` with `prefix`, `suffix` or `infix`. These searches consume the whole query. Prefix leaves the target suffix free, suffix leaves the target prefix free, and infix leaves both target ends free. `--flank BP` sets the **total** number of random bases added to the target (default `3 × TEMPLATE_BP`). They go on the free end or, for infix, half on each side with any odd base on the right. Changing the flank does not change the query or template.

```sh
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features rust-wfa2/native --bench affine -- --case prefix 256 500 --flank 768
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features rust-wfa2/native --bench affine -- --two-piece --case suffix 256 500 --flank 768
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features rust-wfa2/native --bench affine -- --case infix 256 500 --flank 24
```

For **four free ends**, add `--free-ends BP` to `--case infix`. This keeps the same inputs but replaces the unrestricted target ends with a maximum of `BP` free bases at **each** end of **both** inputs. The limit must fit every generated query and target; indels can shorten the query. This example adds 12 random bases on either side of the template and allows up to 16 free bases per end:

```sh
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features rust-wfa2/native --bench affine -- --case infix 256 500 --flank 24 --free-ends 16
```

Both scoring models support all four free-end searches. The runner checks both native scores against Bitfront before timing. Affine comparisons take no cutoff. Start with short templates and flanks: wide free ends can require substantial WFA2 memory even in score-only scope. Use the pinned fork for free-end BiWFA; upstream WFA2-lib v2.3.6 exits on these requests.

Add `--task path` to any of these cases, with either scoring model, to compare Bitfront `align` with `MemorySingletrack` and `MemoryUltraLow` (BiWFA) in alignment scope on the same four pairs as `--task score`. Timing and peak heap include producing and dropping owned, coalesced runs: Bitfront returns `Run` values and WFA2 returns a packed SAM CIGAR distinguishing matches from mismatches.

Before timing, the runner checks each score against Bitfront’s unbounded score and replays each path with the selected penalties. It checks Bitfront’s reported spans against the free-end limits. WFA2 pads its CIGAR to both input lengths, so the runner exempts only the allowed part of each terminal gap and charges any remainder. Tied paths and spans can differ.

```sh
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features rust-wfa2/native --bench affine -- --task path --case global 10000 100
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features rust-wfa2/native --bench affine -- --task path --case infix 256 500 --flank 24
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features rust-wfa2/native --bench affine -- --task path --two-piece --case infix 256 500 --flank 24 --free-ends 16
```

Use lengths `10000`, `20000`, `50000` or `100000` and rates `100` (1%) or `500` (5%) for long-read comparisons. **Start small:** Singletrack retains traceback history that can grow quadratically with the score. Long, dense cases such as 100,000 bp at 5% can require substantial RAM; avoid running those cases in parallel.

## Compare with a previous Bitfront commit

Pass `--compare REV` first to add the specified revision to both the timing and memory tables for **score rows only**. Older revisions need not provide a path interface. `REV` is a commit, tag, or branch in this local Git repository. For example, compare the current working tree (including uncommitted changes) with the initial release:

```sh
RUSTUP_TOOLCHAIN=1.99.1 sh tools/align-bench/run.sh --compare 23f3d9c639a6a9950eabef29853dcdb2288c2180
```

Append `--smoke` or a custom `--case` (including `--flank` and `--swap` for global cases) to use a smaller panel. For example, `sh tools/align-bench/run.sh --compare HEAD --samples 50 --case suffix 256 1250 31` measures a bounded suffix miss. The `previous / Bitfront` column compares median time in the timing table and peak heap in the memory table; above 1× favors the working tree in both. Both versions score the same byte slices in the same release binary. The runner checks each result against the unbounded rust-edlib score for the same search mode before timing. Criterion warms up and measures one engine at a time.

This option requires Python 3 and Git. It resolves `REV` to a full commit ID and loads that source through a local Git dependency, without switching branches or modifying either tracked lockfile. Cargo resolves both versions together in a temporary project seeded with the benchmark lockfile; the chosen commit must have compatible dependencies and expose `distance`, `prefix_distance`, `suffix_distance`, and their `_at_most` variants. Revisions without `infix_distance` and `infix_distance_at_most` omit infix rows from the standard and smoke panels and reject an explicit `--case infix`.
