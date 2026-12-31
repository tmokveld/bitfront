# Benchmarks

We aim to cover a wide range of workloads, but no benchmark suite can capture every application. The other libraries we compare against are excellent choices, and their relative performance can change with sequence length, edit rate, scoring model and hardware.

Before choosing a library, benchmark it on your own data and hardware. Compare the same operation across libraries: computing a score alone can give a different performance ranking than reconstructing an alignment path.

Open [Alignment benchmark in GitHub Actions](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml) and select a run. Every run includes the previous-release dashboard. For library tables and plots, choose a weekly, release or manual run. The run summary shows the timing and heap tables. Download the plots and raw measurements under **Artifacts**.

| Artifact | Contents |
|---|---|
| `regressions-ubuntu-24.04` and `regressions-ubuntu-24.04-arm` | Previous release vs working tree on one runner: `regressions.md`, paired `revisions.csv` and `runner.txt` |
| `revisions-v0.2.0-ubuntu-24.04` and `revisions-v0.2.0-ubuntu-24.04-arm` | Manual runs only: v0.2.0 vs the checked-out revision, with `revisions.csv` and eight length/rate plots per runner |
| `revisions-ubuntu-24.04` and `revisions-ubuntu-24.04-arm` | Manual runs only: the original v0.1.0 comparison on those runners |
| `alignment-tables` | Levenshtein and affine reports in Markdown, plus Criterion samples and estimates for Levenshtein |
| `alignment-plots-ubuntu-24.04` | Score and traceback plots, `affine-report.md`, `matrix.csv`, rate CSVs and runner details for Linux x86-64 |
| `alignment-plots-ubuntu-24.04-arm` | The same plots and measurements on Linux ARM64 |
| `search-plots-ubuntu-24.04` | Sassy and Sassy2 timing and peak heap plots, `search.csv` and runner details for Linux x86-64 |
| `search-plots-ubuntu-24.04-arm` | The same search plots and measurements on Linux ARM64 |

Pull requests and pushes to `main` or `master` run only the tests and previous-release dashboard. The `alignment-*` and `search-plots-*` artifacts come from weekly runs of the default branch, published releases and manual runs. To measure another branch or tag, or to also compare against v0.1.0 and v0.2.0, select **Run workflow** in [Alignment benchmark](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml).

Compare libraries **within the same job**. The portable Levenshtein table and native affine table run in parallel on separate x86-64 runners. Each job measures all engines in its table and writes its own summary. The `tables` job combines their files into `alignment-tables`. GitHub can assign different CPUs even within one workflow run. For a different baseline, [compare Levenshtein scores with another commit](../tools/align-bench/README.md#compare-with-a-previous-bitfront-commit).

## Previous-release dashboard

Start with the two native comparisons in the Actions summary. Each compares the working tree with the newest stable tag **below the package version** on the same runner. These are release comparisons, not changes since the last commit. The two versions use matching batch APIs. The panel also checks prefix scoring and traceback with 1,000 bp templates against 4,000 bp targets at 7.5%, 10%, 15% and 20% planted edits.

- **Time:** the median must increase by at least 15% and 500 ns, exceed the old median by more than three times the larger median absolute deviation, and be slower in at least seven of nine paired rounds.
- **Peak live heap:** the increase must reach both 20% and 16 KiB. Only the absolute threshold applies from zero.

Signals don't fail CI. The summary shows up to eight per metric. Inspect the raw rounds before attributing a change to code. Missing pairs, invalid measurements and correctness mismatches fail the job.

To reproduce with Python 3.11+, Git with release tags, Rust 1.91.1 and a C compiler on macOS or glibc Linux:

```sh
out=$(mktemp -d)
RUSTFLAGS='-C target-cpu=native' python3 tools/align-bench/revisions.py --baseline previous --smoke > "$out/revisions.csv"
python3 tools/align-bench/regressions.py "$out/revisions.csv" --platform "$(uname -m)"
```

Omit `--smoke` for CI coverage. `--baseline` also accepts an explicit pinned version. The driver verifies the tag against the [release pins](../tools/align-bench/revisions.py). A missing or unpinned predecessor is an error. The historical v0.1.0 and v0.2.0 panels below retain portable code generation.

## Compare with Bitfront v0.2.0

Run the [revision panel](../tools/align-bench/revisions.py) from the repository root on macOS or glibc Linux. It needs Git with the selected release tag, `tar`, Python 3, Rust 1.91.1 via rustup and a C compiler for the heap probe. Only plotting needs Pillow 9.1 or newer and, on Linux, DejaVu fonts. You don’t need to install other alignment libraries.

```sh
rustup toolchain install 1.91.1 --profile minimal
git fetch origin tag v0.2.0  # only if the tag is missing
out=tools/align-bench/target/revision-plots/v0.2.0
mkdir -p "$out"
python3 tools/align-bench/revisions.py --baseline v0.2.0 --smoke > "$out/revisions.csv"
python3 tools/align-bench/plot_revisions.py "$out/revisions.csv" "$out"
```

Remove `--smoke` for the CI panel. The driver verifies `refs/tags/v0.2.0` against `b87b1e8162f512f025857a9b1430757475386e9b`, exports that commit to a temporary directory and renames only the exported Cargo package. Both libraries are linked into one release binary with the same flags, dependencies and inputs, without the CLI feature. CI uses portable code generation and one Rayon thread. CPU and compiler details are in the job log. Jobs that compare Bitfront with other libraries may use native code generation, so calculate ratios only within a job.

The panel checks exact scores and inclusive hit/miss behavior against the release before reporting, replays returned paths and compares search results by pattern, strand, end and score. It also checks edit distances against direct rust-edlib calls and small global and local affine cases against scalar DP. Optimal tied paths need not be identical.

- **Scaling:** The eight PNGs compare score-only and traceback time and peak live heap for global Levenshtein and affine alignment. The length sweep uses 1% planted edits from 64 to 100,000 bp. The rate sweep uses 1,000 bp templates with 0–100% planted substitutions and short indels. `rate_bp` counts edits per 10,000 template bases, not the optimal distance. The logarithmic rate axis omits the 0% control.
- **Additional CSV rows:** A sparse 1 Mb pair, longer noisy global, prefix and suffix alignments, heavily flanked infix matches, repeats, a homopolymer, a structural deletion with substitutions on both sides, and the checked-in GRCh38 globin records. The panel also measures two-piece gaps, fixed and configurable local scoring, and selected `locate` and `summary` calls. `hit` sets each bound to the optimum; `miss` tightens it by one, increasing the minimum for local alignment.
- **Search:** A scan covers one target with all patterns on both strands under default IUPAC minima semantics. Cases include the globin patterns, 1–128 canonical 23-mers, a periodic record and 64 patterns against 65,536 bases with one `N` every 4,096 bases. `path` collects owned matches with `Searcher::search`; `endpoints` streams from normalized records with `visit_batch` and reusable `Buffers`. These are different amounts of work.

- **Ordered batches (v0.2.0 panel only):** `case=ordered`, `phase=batch` compares global affine batches of 8, 64 and 256 pairs (8 in smoke mode), 256 bp with 5% planted edits. The release collects an ordered vector of single-pair results using one reusable aligner. The working tree calls `score_batch` or `align_batch`. At the same widths `case=ordered-prefix` compares collecting `prefix_align` results with warmed Levenshtein `align_batch` on 10,000-byte pairs: an all-`A` query and a target with a `C` every 100 bytes starting at offset zero. The 100-edit paths exercise traceback history beyond the inline buffer. Both versions keep all results until batch completion. Timings are per pair; `calls` is the batch width and heap totals cover a whole batch. The probe measures allocations on the calling thread with a single worker.

### Compare with Bitfront v0.1.0

The historical panel remains the default. Use `--baseline v0.1.0` explicitly or omit `--baseline`; the driver checks `refs/tags/v0.1.0` against `7941ef9a33e9f6eb80f834cae55cee0d73a6f3be`. Use a separate output directory for each tag. The plotter reads the release label from the CSV and rejects mixed baselines.

```sh
git fetch origin tag v0.1.0  # only if the tag is missing
out=tools/align-bench/target/revision-plots/v0.1.0
mkdir -p "$out"
python3 tools/align-bench/revisions.py --baseline v0.1.0 --smoke > "$out/revisions.csv"
python3 tools/align-bench/plot_revisions.py "$out/revisions.csv" "$out"
```

### Reading `revisions.csv`

`direct` measures a free function. `steady` reuses a warmed aligner or compiled search panel. At representative settings, `compile` measures construction and drop alone, and `cold` builds, calls and drops a fresh engine for every input. Input generation, validation and heap instrumentation are outside the timers.

- `round_1_ns` through `round_9_ns` report nanoseconds per call in separately calibrated rounds, alternating which revision runs first. `median_ns` and `mad_ns` are the median and median absolute deviation. Compare the same case, model, mode, task, bound, input count and phase. A time ratio of `release / working` above one favors the working tree. Inspect variation before attributing small differences to a code change.
- `calls_per_s` counts alignments, scans or constructions according to the row. `alignments_per_s` is blank for compilation and multi-pattern search. `bases_per_s` counts target bases once per call, not once per pattern. `amortize_calls` estimates `ceil(compile_ns / (cold_ns − steady_ns))` where reuse saves time. This estimate excludes first-call scratch growth; it is blank without a positive measured saving.
- The separate heap process reports allocator-usable bytes including size-class rounding. `peak_bytes` is the maximum simultaneously live across a sweep, including retained state and owned results. `retained_bytes` is the live heap before that sweep. For `steady`, the probe resets after warm-up without freeing the retained buffers. `allocations` and `allocated_bytes` are totals for **one sweep**; divide by `calls` for per-call averages. A successful reallocation counts once at its full replacement size. Inputs, stack, allocator metadata and RSS are excluded.
- `scores` and `cutoffs` use semicolon-separated values. The alignment scores are unbounded optima, even on misses. Search scores are in record and hit order. Compilation rows identify the workload for which the engine was built; they perform no alignment.

## CLI and Python streams

Run [streams.py](../tools/align-bench/streams.py) with CPython 3.11+ on macOS or Linux. Use a release CLI and a clean environment with the Python extension installed from the same checkout. Linux needs `/proc` and `cc` for the [CLI memory probe](../tools/align-bench/stream_rss.c), built once outside the timers. Neither panel requires other native alignment libraries.

```sh
cargo +1.91.1 build --locked --release --bin bitfront
python3 -m venv .venv
.venv/bin/python -m pip install ./bitfront-py
out=tools/align-bench/target
mkdir -p "$out"
.venv/bin/python tools/align-bench/streams.py --cli target/release/bitfront --smoke > "$out/smoke.csv"
.venv/bin/python tools/align-bench/streams.py --cli target/release/bitfront > "$out/streams.csv"
```

Smoke mode uses one round, small record counts and eight records per batch. The full run uses three rounds, one and four workers, 256 records and a 1 MiB input target per batch. Override these with `--rounds`, `--workers`, `--batch-size` and `--batch-bytes`. To focus on memory scaling, keep worker and batch limits fixed while increasing the path count:

```sh
.venv/bin/python tools/align-bench/streams.py --cli target/release/bitfront \
  --case short-low fixed-query --workers 1 4 --batch-size 256 --batch-bytes 1048576 \
  --counts 4096 32768 262144 > "$out/scaling.csv"
```

- **Inputs:** Each workload cycles through 32 seeded DNA pairs. The generator plants substitutions and short indels, rounding edit counts to the nearest base. `short-low` and `short-high` use 128 bp templates at 1% and 20%. `long-low` uses 8,192 bp at 1%, `long-high` 4,096 bp at 20%. `mixed` interleaves three short 20% pairs with one 4,096 bp 1% pair. `affine` and `local` use 256 bp at 5%, with global mismatch 2, gap `5+k` or local reward 2, mismatch 6, gap `5+3k`. Rates are planted, not optimal distances.
- **Shared reference:** `shared` uses 128 bp templates cut from one 1,024 bp target at 5% edits. Compare `source=pairs` to `source=reference` for the same infix alignments. The CLI reads explicit TSV pairs from stdin or FASTA queries and one FASTA reference. The latter changes both the encoding and the amount of input. `short-high` also compares TSV and JSONL with and without `--stats`, plus PAF with its required counts.
- **Lists vs iterators:** `fixed-query` uses one 128 bp query and many 5%-edited targets. Compare Python `api=many` (`distance_many` or `align_many`) to `api=iter` on pairs in the same orientation. The list API doesn't accept a fixed target. Optionally pass `--baseline-python /path/to/v020/bin/python` to include `api=v0.2.0-many` from a separate installation of that release. The driver checks its version. Python `stats=True` reads each alignment's `stats` once.
- **Validation:** Before timing, the driver checks the complete template cycle against scalar API calls, replays extended CIGARs over the reported spans, and checks requested statistics and PAF fields. Tied paths can differ. During the timed run it drains all results and counts records. Python uses a lazy source over immutable templates, not a list sized to the run. CLI input files are written incrementally before timing and removed on exit; allow temporary disk space proportional to the largest input.
- **Time:** `median_ns` and `mad_ns` cover a complete run. `pairs_per_s` and `bases_per_s` use that median; `query_bp` and `target_bp` are totals. As in the revision panel, bases count logical target bases once per pair, even for a shared target. `first_ns` is the median time to the first usable result. CLI time starts before process launch, includes parsing, formatting and draining a pipe, skips any header for first-result latency and ends after exit. Python time starts just before the call in a warmed interpreter and ends after iteration; a list call must return the whole list before its first item is available. Don't compare CLI and Python as kernel timings. `speedup_1` divides the one-worker median by the row's median for the same work. Worker order rotates each round.
- **Memory:** `peak_rss_bytes` is the largest process high-water mark across rounds, normalized to bytes. Each round uses a fresh process. This includes runtime, stacks, allocator retention and, for Python, imports and bounded validation. On Linux, `wait4` can count memory from before `exec`. A small native launcher forks the CLI and reports its child's `wait4` peak, so the launcher's small pre-exec footprint sets the floor instead of the Python driver. Timing starts immediately before that fork. Python workers read their own `VmHWM` from `/proc/self/status`. macOS uses direct `wait4` for the CLI and `getrusage` for Python.
- **Scaling:** `round_ns`, `round_first_ns` and `round_rss_bytes` preserve all rounds separated by semicolons. Compare path rows within each case, API and worker count across `--counts`. Look for a plateau in the streams versus growth when materializing lists. A finite sweep is evidence for that input distribution, not a hard RSS bound: a large record, traceback, shared reference or per-worker scratch can exceed the batch byte target. For live heap and retained workspace use the instrumented Rust panel above.

## Graph and progressive alignment

[graph.py](../tools/align-bench/graph.py) compares graph alignment and progressive alignment across revisions, with time, live heap and the route of every case. For two-piece prefixes and infixes, local similarity and bounded overlaps, use `--modes --arms HEAD+wide HEAD` to compare automatic dispatch with exact wide rows on identical cases. See [how to run it](../tools/align-bench/README.md#graph-and-progressive-alignment). Every push checks the answers of the smoke panel. Timings are for local runs.

To compare a reused scalar graph aligner with serial and parallel batches
on the same DAG, run `python3 tools/align-bench/graph.py batch --threads 4 --out target/graph-batch`.
The [batch panel](../tools/align-bench/README.md#many-queries-on-one-dag)
checks full answers and records worker activity, read-ahead, throughput,
live heap, preparation, parsing and output costs. Inspect both score and
traceback rows, including the few-query control where scheduling can cost
more than alignment.

## Reading the comparison plots

Each [edit-rate sweep](../tools/align-bench/README.md#edit-rate-plots) produces separate **score** and **traceback** PNGs. Each point is the median time per pair over nine rounds on 48 seeded 1,000 bp templates. Lower is faster. The CSVs include all 20 edit rates and every round. The logarithmic axis omits the 0% control.

| CSV | Plots per task | Target length |
|---|---|---|
| `rates.csv` | Global, prefix, suffix and infix Levenshtein | 1,000 bp global; 4,000 bp with free ends |
| `rates.csv` | Global affine and global two-piece affine | 1,000 bp |
| `local.csv` | Local affine | 1,000 bp |

The plots use unbounded calls. The tables also cover cutoffs and other lengths, with a separate Criterion run for Levenshtein. Check `runner.txt` in each plot artifact for the CPU and compiler.

## Levenshtein

The [Levenshtein panel](../tools/align-bench/README.md) compares Bitfront, rust-edlib and WFA2-lib on global, prefix, suffix and infix searches. Score and path rows use the same four seeded pairs. Cutoff cases include both hits and misses. The runner validates results before timing and measures heap in a separate process.

The four `placement-` rows hold the query, target length and exact distance fixed. Compare `placement-ends` with `placement-probe` to see the effect of moving one substitution into a sampled block. [The worked example](proofs/algorithm-selection.md) derives the distance and counts the wavefront updates before the fronts meet or the scorer switches algorithms.

The table reports Criterion medians in nanoseconds per pair. Ratios divide the other library's measurement by Bitfront's. A ratio above 1× means Bitfront took less time or used less heap, depending on the column. Peak live heap includes working buffers and owned results, but excludes inputs and stack space.

## Affine

The [affine panel](../tools/align-bench/README.md#affine-searches) measures `score`, `locate`, `summary` and `align` for single- and two-piece gaps. The global plots compare Bitfront, KSW2 and WFA2-lib (High for scores, Singletrack for traceback and BiWFA for both). The run summary and `affine.md` also show median time and peak live heap on 10,000 bp templates with 1% planted edits. Matches are free.

| Model | Mismatch | Gap of length `n` |
|---|---:|---|
| Affine | 2 | `5 + n` |
| Two-piece | 4 | `min(6 + 2n, 24 + n)` |

[KSW2 from minimap2 v2.31](https://github.com/lh3/minimap2/tree/3c28777e7e2dcc90f825de1b9f17a89cca7d4452) aligns both sequences end to end, without banding or Z-drop. Its measurements include DNA encoding and a reusable allocation arena. For traceback KSW2 reuses a packed `M/I/D` CIGAR, while Bitfront and WFA2 return owned runs that distinguish matches from mismatches. The runner checks each score and replays every path before timing. These are alignment costs, not mapping times.

Compare `score` with `locate` and `summary` with `align` when interpreting the release dashboard. The first two need no traceback history. The other two can store history even on a cutoff miss, since the final score may only be known after the search. A reusable aligner keeps scratch space across pairs, so a sweep that mixes grid and wavefront searches can peak higher than any pair measured in isolation. Check the runner's CPU features as well: the crossover and history format depend on the available SIMD kernel.

### Reading the length matrix

The [global matrix](../tools/align-bench/README.md#global-matrix) runs on both Linux architectures. For each task and gap model, it crosses 128, 512, 1,000, 5,000 and 10,000 bp templates with 1%, 5%, 10% and 20% planted edits. Each cell uses four seeded pairs. The two ratios divide the faster measured WFA2 time and the KSW2 time, respectively, by Bitfront's time. **Above 1× favors Bitfront.** The WFA2 variant can change between cells. Above 500 planted edits the traceback comparison uses only BiWFA to bound memory. `matrix.csv` records each measured engine separately, including peak live heap.

## Local affine alignment

The [1,000 bp local panel](../tools/align-bench/README.md#local-csv-panels) compares Bitfront, SeqAn3, SSW, Parasail and lWFA, plus lBiWFA for traceback. A match scores +2, a mismatch −6, and a gap of length `k` costs `5 + 3k`.

The plots show the fastest Parasail kernel for each task and edit rate. `local.csv` includes all three kernels and peak heap measurements.

## Sassy and Sassy2

Each [search benchmark](../tools/align-bench/README.md#search-plots) produces a timing plot and a peak live heap plot. Lower values indicate shorter runtimes and less heap memory use, respectively. `search.csv` contains nine timing rounds, the median, hit counts and peak bytes. The plots label the native CPU features used by the build.

- **Sassy:** Time per 1,024 bp record for a single forward best hit with traceback. The seven workloads vary pattern length and edit limit. The plots show both `search` (Sassy) and `search_texts` (Sassy batch).
- **Sassy2:** Time per scan of 16 GRCh38 records of 1,048,576 bp each. Both engines search both strands with 8 to 128 patterns of length 23 and an edit limit of 3. CI downloads only the required windows and verifies their SHA-256 checksum.

A separate process measures peak live heap, including reusable indexes, scratch space and results. It excludes input records and stack space.

For paired comparisons on dedicated machines, see the [ARM64 and AVX-512 figures](../tools/align-bench/README.md#arm64-and-avx-512-figures) and [local affine reproduction instructions](../tools/align-bench/README.md#local-affine-on-arm64-and-avx-512).
