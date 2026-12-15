# Benchmarks

Open [Alignment benchmark in GitHub Actions](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml) and select the run for the commit you want to compare. The run summary shows the timing and heap tables. Download the plots and raw measurements under **Artifacts**.

| Artifact | Contents |
|---|---|
| `alignment-tables` | Levenshtein and affine reports in Markdown, plus Criterion samples and estimates for Levenshtein |
| `alignment-plots-ubuntu-24.04` | Score and traceback plots, raw CSVs and runner details for Linux x86-64 |
| `alignment-plots-ubuntu-24.04-arm` | The same plots and measurements on Linux ARM64 |
| `search-plots-ubuntu-24.04` | Sassy and Sassy2 timing and peak heap plots, `search.csv` and runner details for Linux x86-64 |
| `search-plots-ubuntu-24.04-arm` | The same search plots and measurements on Linux ARM64 |

The [workflow](../.github/workflows/benchmark.yml) runs on pull requests, pushes to `main` or `master`, and manual dispatch. Compare libraries **within the same job**. GitHub can assign different CPUs to different runs. For a before-and-after comparison on one host, [benchmark two revisions together](../tools/align-bench/README.md#compare-with-a-previous-bitfront-commit).

## Reading the plots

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
