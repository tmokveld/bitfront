# Benchmarks

Open [Alignment benchmark in GitHub Actions](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml) and select the run for the commit you want to compare. The run summary shows the timing and heap tables. Download the plots and raw measurements under **Artifacts**.

| Artifact | Contents |
|---|---|
| `revisions-ubuntu-24.04` | Bitfront v0.1.0 vs the checked-out revision: `revisions.csv` and eight length/rate plots on Linux x86-64 |
| `revisions-ubuntu-24.04-arm` | The same paired comparison on Linux ARM64 |
| `alignment-tables` | Levenshtein and affine reports in Markdown, plus Criterion samples and estimates for Levenshtein |
| `alignment-plots-ubuntu-24.04` | Score and traceback plots, raw CSVs and runner details for Linux x86-64 |
| `alignment-plots-ubuntu-24.04-arm` | The same plots and measurements on Linux ARM64 |
| `search-plots-ubuntu-24.04` | Sassy and Sassy2 timing and peak heap plots, `search.csv` and runner details for Linux x86-64 |
| `search-plots-ubuntu-24.04-arm` | The same search plots and measurements on Linux ARM64 |

The [workflow](../.github/workflows/benchmark.yml) runs on pull requests, pushes to `main` or `master`, and manual dispatch. Compare libraries **within the same job**. GitHub can assign different CPUs to different runs. For a different baseline, [compare Levenshtein scores with another commit](../tools/align-bench/README.md#compare-with-a-previous-bitfront-commit).

## Compare with Bitfront v0.1.0

Run the [revision panel](../tools/align-bench/revisions.py) from the repository root on macOS or glibc Linux. It needs Git with the `v0.1.0` tag, `tar`, Python 3, Rust 1.91.1 via rustup and a C compiler for the heap probe. Only plotting needs Pillow 9.1 or newer and, on Linux, DejaVu fonts. The competitor libraries are not required.

```sh
rustup toolchain install 1.91.1 --profile minimal
git fetch origin tag v0.1.0  # only if the tag is missing
out=tools/align-bench/target/revision-plots
mkdir -p "$out"
python3 tools/align-bench/revisions.py --smoke > "$out/revisions.csv"
python3 tools/align-bench/plot_revisions.py "$out/revisions.csv" "$out"
```

Remove `--smoke` for the CI panel. The driver verifies the tag against `7941ef9a33e9f6eb80f834cae55cee0d73a6f3be`, exports it to a temporary directory and renames only the exported Cargo package. Both libraries are linked into one release binary with the same flags, dependencies and inputs, without the CLI feature. CI uses portable code generation and one Rayon thread. CPU and compiler details are in the job log. The separate competitor jobs may use native code generation; don't divide measurements across jobs.

The panel checks exact scores and inclusive hit/miss behavior against the release before reporting, replays returned paths and compares search results by pattern, strand, end and score. It also checks edit distances against direct rust-edlib calls and small global and local affine cases against scalar DP. Optimal tied paths need not be identical.

- **Scaling:** The eight PNGs compare score-only and traceback time and peak live heap for global Levenshtein and affine alignment. The length sweep uses 1% planted edits from 64 to 100,000 bp. The rate sweep uses 1,000 bp templates with 0–100% planted substitutions and short indels. `rate_bp` counts edits per 10,000 template bases, not the optimal distance. The logarithmic rate axis omits the 0% control.
- **Additional CSV rows:** A sparse 1 Mb pair, longer noisy global, prefix and suffix alignments, heavily flanked infix matches, repeats, a homopolymer, a structural deletion with substitutions on both sides, and the checked-in GRCh38 globin records. The panel also measures two-piece gaps, fixed and configurable local scoring, and selected `locate` and `summary` calls. `hit` sets each bound to the optimum; `miss` tightens it by one, increasing the minimum for local alignment.
- **Search:** A scan covers one target with all patterns on both strands under default IUPAC minima semantics. Cases include the globin patterns, 1–128 canonical 23-mers, a periodic record and 64 patterns against 65,536 bases with one `N` every 4,096 bases. `path` collects owned matches with `Searcher::search`; `endpoints` streams from normalized records with `visit_batch` and reusable `Buffers`. These are different amounts of work.

### Reading `revisions.csv`

`direct` measures a free function. `steady` reuses a warmed aligner or compiled search panel. At representative settings, `compile` measures construction and drop alone, and `cold` builds, calls and drops a fresh engine for every input. Input generation, validation and heap instrumentation are outside the timers.

- `round_1_ns` through `round_9_ns` report nanoseconds per call in separately calibrated rounds, alternating which revision runs first. `median_ns` and `mad_ns` are the median and median absolute deviation. Compare the same case, model, mode, task, bound and phase. A time ratio of `v0.1.0 / working` above one favors the working tree. Inspect variation before attributing small differences to a code change.
- `calls_per_s` counts alignments, scans or constructions according to the row. `alignments_per_s` is blank for compilation and multi-pattern search. `bases_per_s` counts target bases once per call, not once per pattern. `amortize_calls` estimates `ceil(compile_ns / (cold_ns − steady_ns))` where reuse saves time. This estimate excludes first-call scratch growth; it is blank without a positive measured saving.
- The separate heap process reports allocator-usable bytes including size-class rounding. `peak_bytes` is the maximum simultaneously live across a sweep, including retained state and owned results. `retained_bytes` is the live heap before that sweep. For `steady`, the probe resets after warm-up without freeing the retained buffers. `allocations` and `allocated_bytes` are totals for **one sweep**; divide by `calls` for per-call averages. A successful reallocation counts once at its full replacement size. Inputs, stack, allocator metadata and RSS are excluded.
- `scores` and `cutoffs` use semicolon-separated values. The alignment scores are unbounded optima, even on misses. Search scores are in record and hit order. Compilation rows identify the workload for which the engine was built; they perform no alignment.

## Reading the competitor plots

Each [edit-rate sweep](../tools/align-bench/README.md#edit-rate-plots) produces separate **score** and **traceback** PNGs. Each point is the median time per pair over nine rounds on four seeded 1,000 bp templates. Lower is faster. The CSVs include all 20 edit rates and every round. The logarithmic axis omits the 0% control.

| CSV | Plots per task | Target length |
|---|---|---|
| `rates.csv` | Global, prefix, suffix and infix Levenshtein | 1,000 bp global; 4,000 bp with free ends |
| `rates.csv` | Global affine and global two-piece affine | 1,000 bp |
| `local.csv` | Local affine | 1,000 bp |

The plots use unbounded calls. The tables also cover cutoffs and other lengths, with a separate Criterion run for Levenshtein. Check `runner.txt` in each plot artifact for the CPU and compiler.

## Levenshtein

The [Levenshtein panel](../tools/align-bench/README.md) compares Bitfront, rust-edlib and WFA2-lib on global, prefix, suffix and infix searches. Score and path rows use the same four seeded pairs. Cutoff cases include both hits and misses. The runner validates results before timing and measures heap in a separate process.

The table reports Criterion medians in nanoseconds per pair. Ratios divide the other library's measurement by Bitfront's, so **above 1× favors Bitfront**. Peak live heap includes working buffers and owned results, but excludes inputs and stack space.

## Affine

The [affine panel](../tools/align-bench/README.md#affine-searches) measures `score`, `locate`, `summary` and `align` for single- and two-piece gaps. The global plots compare Bitfront with WFA2 High for scores, Singletrack for traceback and BiWFA for both. The report also compares these engines on 10,000 bp templates with 1% planted edits. Matches are free.

| Model | Mismatch | Gap of length `n` |
|---|---:|---|
| Affine | 2 | `5 + n` |
| Two-piece | 4 | `min(6 + 2n, 24 + n)` |

## Local affine alignment

The [1,000 bp local panel](../tools/align-bench/README.md#local-csv-panels) compares Bitfront, SeqAn3, SSW, Parasail and lWFA, plus lBiWFA for traceback. A match scores +2, a mismatch −6, and a gap of length `k` costs `5 + 3k`.

The plots show the fastest Parasail kernel for each task and edit rate. `local.csv` includes all three kernels and peak heap measurements.

## Sassy and Sassy2

Each [search benchmark](../tools/align-bench/README.md#search-plots) produces a timing plot and a peak live heap plot. Lower is better on both. `search.csv` contains nine timing rounds, the median, hit counts and peak bytes. The plots label the native CPU features used by the build.

- **Sassy:** Time per 1,024 bp record for a single forward best hit with traceback. The seven workloads vary pattern length and edit limit. The plots show both `search` (Sassy) and `search_texts` (Sassy batch).
- **Sassy2:** Time per scan of 16 GRCh38 records of 1,048,576 bp each. Both engines search both strands with 8 to 128 patterns of length 23 and an edit limit of 3. CI downloads only the required windows and verifies their SHA-256 checksum.

A separate process measures peak live heap, including reusable indexes, scratch space and results. It excludes input records and stack space.

For paired comparisons on dedicated machines, see the [ARM64 and AVX-512 figures](../tools/align-bench/README.md#arm64-and-avx-512-figures) and [local affine reproduction instructions](../tools/align-bench/README.md#local-affine-on-arm64-and-avx-512).
