# Running the alignment benchmark

The benchmark compares Bitfront, direct calls to [rust-edlib 0.13.2](https://crates.io/crates/rust-edlib/0.13.2), and WFA2-lib on identical byte slices. By default it reports **score** and **path** rows separately for global, prefix, suffix and infix alignment. Use `--task score`, `--task path` or `--task both` to select.

Score rows request no traceback. Path rows time production and drop of the owned result: Bitfront and rust-edlib both return one optimal target span and coalesced runs (`align_runs` for direct rust-edlib); WFA2 returns a packed SAM CIGAR. The heap comparison uses the same calls. WFA2 reuses one single-threaded `MemoryHigh` aligner per case and task, with heuristics disabled; only path rows use alignment scope. Before timing, each path is replayed against the original query and reported target range, and its edit cost is checked against the unbounded distance. Ties need not choose the same path or span.

[Download the CI reports and plots](../../docs/benchmarks.md) from a weekly, release or manual run to see results without running the benchmarks yourself. The [workflow](../../.github/workflows/benchmark.yml) builds WFA2-lib with a C/C++ toolchain, Make, CMake 3.16 or newer, and `libclang`. Bitfront itself does not need these tools.

For a same-process comparison with the [previous release](../../docs/benchmarks.md#previous-release-dashboard), [v0.2.0 or v0.1.0](../../docs/benchmarks.md#compare-with-bitfront-v020), or measurements of [CLI and Python streams](../../docs/benchmarks.md#cli-and-python-streams), use the standalone drivers. Neither builds WFA2-lib.

### KSW2 and minimap2

CI includes the SIMD kernels from minimap2 v2.31 in the [global affine comparisons](#affine-searches) and [edit-rate plots](#edit-rate-plots). Run `python3 tools/align-bench/ksw2/run.py fetch` to fetch and verify the pinned source without building the separate mapper panel.

The optional `ksw2` bench uses those kernels, a reused kalloc arena, and the same WFA2 dependency, timing rounds and heap sampler as the affine panel. From the repository root:

```sh
out=tools/align-bench/target/ksw-results
python3 tools/align-bench/ksw2/run.py build
python3 tools/align-bench/ksw2/run.py synth "$out" 128 256
python3 tools/align-bench/ksw2/analyze.py "$out"
```

Omit the lengths for the full grid. For actual mapper calls, put a matched `ref.fa`, `reads.fa` and optional `mates.fa` in `tools/align-bench/target/ksw-data/LABEL/`, with `LABEL` one of `sr`, `hifi`, `hq`, `ont`. Run `python3 tools/align-bench/ksw2/run.py replay "$out" LABEL`, then rerun the analysis. This builds a separate instrumented mapper, checks its output against stock and replays the actual kernel inputs. The driver needs Git, Python 3, GNU Make, zlib headers and the WFA2 build prerequisites. Use an AArch64 or SSE4.1+ x86-64 host with macOS or glibc Linux. Build on the measurement host; these binaries target its CPU.

#### Gap fills inside minimap2

[trial/run.py](ksw2/trial/run.py) maps real reads against a whole genome with a patched minimap2 v2.31. A small [Rust shim](ksw2/trial/fill/lib.rs) replaces first-pass gap fills. KSW2 keeps end extensions, Z-drop retries and calls that are banded, spliced or contain ambiguous bases. The patch is an experiment, not a supported backend.

```sh
t=tools/align-bench/ksw2/trial/run.py
python3 tools/align-bench/ksw2/run.py fetch
python3 "$t" build GRCh38.fa   # also writes a 6 GB index
for label in hifi hq; do
  python3 "$t" sample "$label" # HG002 HiFi or GM19038 R10
  python3 "$t" compare "$label"
  python3 "$t" time "$label"
done
```

`compare` solves every fill with both libraries, replays the paths and stops on a score mismatch. It then counts the reads whose PAF records differ from stock. Equal scores can still have different paths. `time` maps eight blocks of reads on one thread and switches solver between blocks in one process: `ksw`, `equal` (a byte comparison before KSW2) and `bitfront`. Use `equal` to see how much of a gain needs no aligner at all. The unpatched mapper runs separately as a control. Sampling needs samtools with HTTPS and curl. Leave 24 GB of memory free for `compare`. Test the shim with:

```sh
cargo test --locked --manifest-path tools/align-bench/ksw2/trial/fill/Cargo.toml \
  --target-dir tools/align-bench/target/fill-trial/cargo-test
```

#### Individual affine requests

After the KSW2 build above, [paired.py](ksw2/paired.py) reuses the same inputs, engine wrappers, sampling code and heap probe. It needs the Git object for v0.3.0 (`ff6cafc7842b7d21fd2f2d14b1241920ed20539c`). Each output directory must be new. Run from the repository root.

```sh
p=tools/align-bench/ksw2/paired.py
out=$(mktemp -d)
python3 "$p" build "$out/public"
python3 "$p" synth "$out/public" "$out/times" 128 512 2000
python3 "$p" synth "$out/public" "$out/reversed" 128 512 2000 --order reverse
python3 "$p" synth "$out/public" "$out/heap" 512 --measure heap
python3 "$p" synth "$out/public" "$out/bounds" 512 --engines release,current \
  --tasks locate,summary,path-miss,path-at,score-loose
python3 "$p" build "$out/forced" --controls force
python3 "$p" synth "$out/forced" "$out/choices" 512 --engines current,wave,grid,raw
python3 "$p" build "$out/observed" --controls diagnose
python3 "$p" synth "$out/observed" "$out/checks" 512 --measure check \
  --engines currentlog,wavelog,gridlog,rawlog
```

* `current` calls the working library. `release` uses the frozen tree. Both use the benchmark lockfile. The remaining default engines are `ksw` (full), `mapper` (configured, potentially heuristic) and `wfa`. Add `bridge` for a separate path measurement that packs the current library's owned runs into a reusable M/I/D CIGAR and converts the score. Compare score with score and path with path.
* For existing captures, use `replay "$out/public" "$out/real" hifi hq --inputs DIR` in place of `synth …`. DIR contains the capture TSVs. Only canonical, complete first fills are comparable. Each retains its original call ID. For custom pairs use `panel "$out/public" "$out/custom" pairs --inputs DIR`. Each tab-separated line of `DIR/pairs.tsv` supplies kind, integer seed, rate in basis points, tariff, query hex and target hex. A tariff is `affine`, `ont`, `hifi`, `sr` or five comma-separated penalties `X,O1,E1,O2,E2`. Custom prices use a rolling scalar oracle and Rust engines only. Repeat a single piece. The benchmark limits custom arithmetic and rectangle sizes.
* `--controls` builds temporary source copies. `wave` keeps the elementary proofs but skips global grid prediction and trials. `grid` tries the fixed-end grid after equal-flank cancellation. `raw` skips equal-flank cancellation. Both grid controls still use certified banding on large rectangles. Both retain an exact fallback. Match `REQUEST` and `OBSERVE` records in the separate check log. Require nonzero grid cells and a completed grid before counting a forced SIMD result. Each instrumented request includes a cold validation followed by three warm calls. Use ordinary binaries for timing. Compute the reference minimum of applicable engines **per input** before summing. `--variant NAME=CHECKOUT` adds a compatible source tree.
* Timing CSVs include calibration counts and all nine rotated rounds. `--us` sets minimum calibration time per input. Use `--measure fresh` for construction and destruction per call. `heap` gives cold and warm allocation counts, peak across two calls and retained bytes. `tail` follows the first request with 1,024 short calls. Heap measurement includes both pooled and unpooled KSW2. Entry checks, input preparation and correctness validation are outside timing and allocation probes.
* For a sampling profiler, pass a single custom pair, one engine, one task and `--measure profile`. The log records `PROFILE`, the selected engine, completed calls, loop time in nanoseconds and the request fields. This mode repeats the first admitted call in blocks of 64 for at least five seconds. Process counters include setup and validation. Use the ordinary rotated rounds for speed comparisons.
* Check the accompanying JSON exit status and limits CSV. A timeout or a failed heuristic is never a successful exact measurement. Use `--rates` and `--seeds` to select a synthetic subset. The default synthetic budgets apply unless `--large` lists specific engines. The opt-in can require multiple gigabytes **per engine** on a 64-bit host. Allow at least 24 GiB for a full 50 kb comparison. Set `--timeout` in seconds per key. See the [GitHub Actions benchmark workflow](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml) for routine benchmark results.

### Default panel

From the repository root, run the locked release benchmark:

```sh
RUSTUP_TOOLCHAIN=1.99.1 sh tools/align-bench/run.sh
```

By default, Criterion takes 30 samples per engine and workload. One iteration aligns all four fixed-seed pairs; the table divides Criterion’s median time per iteration by four. `--smoke` uses one pair, a smaller panel, and 10 samples per engine. Use `--samples N` (or `--sample-size N`) to override either default; Criterion requires at least 10.

The script writes the timing table to stdout first, followed by a **Score memory** table, a **Path memory** table, or both, according to `--task`. Criterion’s progress and confidence intervals go to stderr. Estimates and samples are saved under `tools/align-bench/target/criterion` by default (`CRITERION_HOME` overrides this). Path group IDs end in `-path`; their direct rust-edlib series is `rust-edlib-runs`, distinct from older unit-path measurements. Score IDs are unchanged. For timing only, with native Criterion filters, run `cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --bench align -- --help`.

Weekly, release and manual CI runs measure this portable build and the native affine comparison on separate runners. Each `compare` job logs its own CPU and compiler and publishes its table in the job summary. Download `alignment-tables` for `levenshtein.md`, the Criterion data under `criterion/` and `affine.md`. Compare engines within a table, not across runners.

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
| `placement-ends`, `placement-probe`, `placement-even`, `placement-middle` | Unbounded global, 4,096 by 4,097 bytes. [Move 80 substitutions](../../docs/proofs/algorithm-selection.md) around one fixed insertion. All four placements reuse the same templates and have exact distance 81. |
| `head-16`, `head-17` | Unbounded prefix. Change one byte before the same 16,384 bp interior, from 16 to 17 leading mismatches. |
| `ends-32-gap1`, `ends-33-gap1` | Unbounded global. Change the last of 33 leading bytes before that interior. The far end has 33 mismatches and one extra target byte. |
| `global-random-ends`, `prefix-random-ends` | Same interior length, with independent random 64 bp ends (global) or a random 48 bp head (prefix). The nominal rate counts replaced positions, not necessarily mismatches. |
| `infix-early`, `infix-late` | Same 256 bp exact match seven bases from either end of a 16,384 bp target. |
| `infix-repeat` | Repeating 32 bp motif, eight marked substitutions, cutoff `d−1`. |
| `infix-unbounded`, `infix-vacuous` | Same 2,048 bp periodic query and one-edit hit after a long unrelated prefix, unbounded or at the query length. |
| `infix-mixed-below`, `infix-mixed-at` | Same 12.5% nominal rate as the 31/32 controls, but with shared-alphabet substitutions and indels in the flanked 256 bp template, at `d−1` and `d`. |

Run one without the rest of the panel:

```sh
sh tools/align-bench/run.sh --case mixed-below   # also: mixed-at, sparse-loose
```

## Compare any two revisions

[timing.py](timing.py) times the working tree against any commit, branch or tag with the 0.5 API or newer. It covers global, prefix, suffix, infix, affine, two-piece and local calls on 150 to 5,000 bp pairs, global affine and two-piece calls on 20 to 200 kb pairs, and needs only Rust and Python 3.11 or newer.

```sh
python3 tools/align-bench/timing.py                                   # against the newest release tag
python3 tools/align-bench/timing.py --base main --only "local score"  # some rows, against main
python3 tools/align-bench/timing.py --base v0.7.0 --only "mixed 256" --launches 4
python3 tools/align-bench/timing.py --only long                       # global affine pairs of 20 to 200 kb instead
python3 tools/align-bench/timing.py --check 30 --seed 7               # compare answers on random pairs
```

The `mixed 256` rows use the four global pairs from the release comparison at 12.5% edits, regardless of `--pairs`. They time score, location, summary and owned path without formatting. Each worker first checks a full sweep. A hit uses the optimum and a miss uses one less. The two-piece model charges 4 for a mismatch and the smaller of 6 + 2k and 24 + k for a gap of k bases. The single-piece control charges 2 and 5 + k. The same inputs also run without a cutoff.

For this comparison the Timing runner also selects native code on x86. With `--diagnostics DIR`, the report includes two fresh native builds of the current source against itself in the same schedule, labelled `same-native`. The directory records the assignment, number of sweeps and all nine paired rounds per launch in `launches.tsv`, plus Linux corridor symbol sizes and addresses when available. The log includes target features and executable hashes.

Use `--only "prefix path"` to include the 10 kb sparse prefix from the release comparison alongside the mixed inputs. The suffix panel reverses both sequences from the prefix panel, including the free flank. Use the substring `--only "fix path"` for both directions. The 5 kb controls vary substitution spacing and sequence complexity, including pairs that switch between long runs and random DNA halfway through. The sparse rows measure the owned alignment directly and in batches of 8, 64 and 256 with one warmed worker. They omit the CIGAR formatting included in mixed path timings. Times are per pair.

The compiler can lay out the same source differently when only the crate name changes. Identical code then differs by up to about 9%. The script therefore builds each comparison twice with the names exchanged, and marks a change only when both builds agree. Use `--base HEAD` on a clean tree to see the remaining noise. Don't time under Rosetta or while other work is running.

The [Timing workflow](../../.github/workflows/timing.yml) runs it for any branch on three x86-64 machines and one Arm machine. On x86-64 it builds for the baseline CPU, AVX2 and, where the processor has it, AVX-512. GitHub chooses the processor, so compare rows within one report.

```sh
gh workflow run timing.yml --ref my-branch -f base=main -f only="local score"
```

## Graph and progressive alignment

[graph.py](graph.py) compares any revisions that have the graph API of v0.7.0 or later. It covers global, prefix, infix and two-piece alignment to a DAG as well as progressive alignment, and times the complete public call. It needs only Git, Rust 1.91.1 and Python 3.11 or newer. It builds each revision from its own sources and lockfile, so v0.7.0 needs no copy of the harness.

```sh
python3 tools/align-bench/graph.py smoke                                # answers only, about a minute
out=tools/align-bench/target/graph
python3 tools/align-bench/graph.py compare --out "$out/tune" --split tune          # v0.7.0 against the working tree
python3 tools/align-bench/graph.py compare --out "$out/more" --split held-a \
  --arms v0.7.0 main my-branch my-branch+direct                         # several revisions in turn
python3 tools/align-bench/graph.py compare --out "$out/one" --rounds 10 --only "^two\.trace.*rise600"
python3 tools/align-bench/graph.py report "$out/tune"                   # print the summary again
python3 tools/align-bench/graph.py cases                                # every case with its baseline route
```

List the baseline first. `work` is the working tree. `+direct` rebuilds a revision without its wavefront, and shows what a trial costs or saves. Cargo needs its registry cache once. After that nothing uses the network. Stop other work before timing. The `load` column in `times.tsv` records the load average at every case.

**Placement and similarity panel.** On revisions with the expanded graph API, compare a normal build with the same revision forced to use wide rows. Run in a fresh output directory.

```sh
python3 tools/align-bench/graph.py compare --modes --arms HEAD+wide HEAD \
    --rounds 10 --ms 5 --out "$out/modes"
python3 tools/align-bench/graph.py compare --modes --arms work+wide work \
    --only '^(overlap2?|local2?)\..*\.(high|coprime)\.' --rounds 16 --ms 10 --out "$out/repeat"
```

`+wide` disables wavefronts and packed trials only in the exported copy. The driver checks the observed route. The baseline still has to match the independent answer. `--modes` selects its own 736 cases. Both arms need these operations. For older operations omit `--modes` and supply the starting revision first.

- `prefix2` and `infix2` use two gap lines. `local`, `local2`, `overlap` and `overlap2` compare one and two lines on the same inputs. Each operation measures scores and paths on fresh and reused workers. `at` accepts equality. `below` subtracts one from a positive cost, `above` adds one to a similarity and `max` leaves the objective unrestricted.
- `island31` preserves 31 central bytes between disjoint flanks. `left409` and `right163` shift the query and permit one orientation of overlap. The default overlap bounds are one fifth of the generated length at each end. `cross` inserts one short and one long run. `wide` and `high` exercise large prices with a common divisor. `coprime` raises the mismatch from 300 to 301 so the clipped worker must handle the large prices as given.
- `cases.tsv` reports the trial and finishing engine. Count `PackedRetry/Wide` for a clipped trial that needed wide rows. A wavefront refusal names its reason and the finishing engine. `-/Wide` and `-/Strips` indicate direct calls. Compare like objectives and inspect individual outliers, including their peak and retained bytes.
- The reference scores local scripts by minimizing penalties plus the reward forgone on each unmatched or skipped query byte. It checks graph flanks with two breadth-first searches. The digest includes the charged query range, both cuts, walk, runs and score on every path call.

**Cases.** An ID names everything about a case, and the same ID gives the same bytes on every machine. Its fields are operation, result, phase, graph shape, size, query edits, seed, prices and limit, as in `prefix.score.warm.nested.520.front25+mix200.s105.usual.max`. The generators in [cases.rs](graph/cases.rs) explain the shapes and edits. Limits are `max`, `k` and a number, or `below`, `at`, `above` and `half` the true cost.

- `warm` reuses one worker. `first` starts a new worker on a prepared graph. `swing` alternates with a 64-byte problem. `cold` only prepares the graph.
- `poa.build` adds a whole stream of reads, `poa.add` only the last read, and `poa.msa` and `poa.cons` consume a finished graph. `x8` means eight additions after the first read.

**Splits.** Choose thresholds on `tune` and assess them on `held-a`. Leave `held-b` for a second opinion on a finished change. Each graph shape and stream belongs to one split only. The `edge` split covers dispatch limits, strip boundaries, limits of the packed prices, dense graphs, other alphabets and tied prices.

[baseline.tsv](graph/baseline.tsv) fixes the case list, a checksum of each input and the route on v0.7.0. The groups in a report come from the baseline's routes. A case keeps its group when a later revision stops earlier or finishes, and `moved` counts those cases. A route is `Hit`, `Miss`, the reason for a retry such as `Work`, or the engine that ran without a trial. Smoke fails if the schedule or an input changes. A deliberate change needs new labels from `graph.py freeze` in the same commit.

**Checks.** [oracle.rs](graph/oracle.rs) solves each case with its own graph order, wide prices and the documented tie rules. [model.rs](graph/model.rs) builds progressive graphs from their documented rules. They share no code with the library. Before timing, each revision must reproduce the whole answer twice on one worker, and every path is replayed and priced. For a stream this includes each intermediate alignment, path, count, row and consensus. The timed loop consumes its results, and the last one is checked again. Smoke also damages correct answers and requires their rejection, and requires wavefront wins with edits on branching graphs, certified misses, retries and direct dynamic programming.

**Output.** `cases.tsv` has dimensions, costs and the route on each revision. `times.tsv` has every sample, `heap.tsv` the allocations and `environment.json` the CPU, compiler, flags and commits. `pairs.tsv` joins them by case and `summary.tsv` by group. A ratio below 1 favors the later revision. It is the median over rounds for a case, and `median`, `p95` and `worst` then compare cases. The order of revisions alternates between rounds.

Memory comes from a separate build that counts requested bytes, without allocator overhead. `peak` and `kept` describe the second of two identical calls on one worker and include the scratch retained from the first. The columns starting with `first_` describe the first call. Prepared graphs and queries are left out. The peak of a stream includes the graph that it builds. `--rss PATTERN` adds the resident memory of fresh processes, less one that only prepares the case. Routes come from a third build that exposes the library's test observer. Neither build is timed.

To use other reads, pass `--reads FILE` with one stream per line, a name without dots followed by its reads, separated by tabs. It replaces the schedule. The harness times the stream, its last addition, and all four alignments of the last read to the graph of the others.

### Consensus accuracy

Run the [synthetic cases](graph/accuracy.rs) on the current checkout.
It needs only the root library dependencies and the graph harness tools.
Choose a fresh output directory.

```sh
python3 tools/align-bench/graph.py accuracy --out target/consensus-accuracy
```

By default `--seed 71 --replicates 8` gives 224 templates. Each of
seven models crosses lengths 64 and 192 with depths four and twelve.
Use the generator in [cases.rs](graph/cases.rs) for exact copies,
mixed events at 10%, substitutions at 12%, run length changes, mixed
events on a tandem repeat, and one insertion or deletion of 12 bytes
per read. On runs of at least three bytes the chance of a one-byte
length change is 40%. A mixed event substitutes a byte or inserts or
deletes up to three. Rates describe the generator. The minimum number
of edits can differ. The mixed model relabels the four generated symbols
as zero, a literal dash, 128 and 255 after mutation.

For each template, score the original order and a seeded shuffle
separately. Each order builds one graph with mismatch 2 and gap cost
5 + k. The harness runs the [built-in selection rules](../../docs/graph.md#choose-a-consensus)
and two custom rules on each graph. The weighted rule uses twice the edge
count minus destination byte support. The custom rules use squared edge
counts and the read medoid (the first read minimizing total unit edit
distance to all reads).
Every supported output must replay using counts reconstructed from recorded paths.

* `cases.tsv` reports global unit edits to the template, the smallest
  possible error on this graph (`floor`), the difference (`excess`),
  change in edits from incoming (`delta`), and output length minus
  template length. Insertions, deletions and substitutions transform
  template to output. Traceback breaks ties by pairing two bytes first,
  then deleting, then inserting. The [reference solver](graph/oracle.rs) finds a
  closest supported walk using the complete query and unit costs.
  Its score must match the library. A separate scalar edit table checks
  distances to the chosen spellings.
* `summary.tsv` reports exact and floor hits, the number of spellable
  templates (zero floor), total edits, mean of per-template error rates,
  pooled edits per template byte, wins, ties and losses vs incoming,
  the largest signed change, serious losses (at least five extra edits
  or at least 2% of the template length in extra edits), and totals for
  length bias and each edit type. Two orders of one read set are paired
  observations. Inspect each model, length and depth alongside the totals.
* `environment.json` records the seed, replicates, construction prices,
  compiler and build. Repeat with those settings to reproduce the TSVs.

For a short run that also scores the estimated bytes, use a new directory.
The following command creates one and runs a single replicate.

```sh
python3 tools/align-bench/graph.py accuracy --replicates 1 --construction --out "$(mktemp -d)"
```

With `--construction`, the two reports above keep their usual format.
The `order` field identifies a presentation. The `builder` field records
input-order or diverse construction, independent of `prices`. The driver
builds each graph once per presentation and checks observations,
column placements, paths and support. The independent
solver also checks the distance from each estimate to a nearest walk.
On short streams, a separate enumeration visits every complete path.

* `construction.tsv` records graph size, answer bytes in hex, the edit
  breakdown and the signed difference `gap` between error and floor.
  For an estimate, `gap` can be negative. A positive `nearest` means
  that no complete walk spells the estimate. The three change columns
  use the same operation on the default construction as the reference,
  with `delta = floor_delta + gap_delta`.
* `construction-summary.tsv` groups totals by model, order, construction
  and operation. `changed` counts spellings that differ from the
  original read order under the same construction settings.

The graph can rule out exact recovery. Even when it contains the template,
two different originals can give the same reads. These scores describe
only the generated inputs.

### Query strand selection

Run the [strand panel](graph/strands.rs) on a quiet machine. Use a fresh
output directory. Set `--rounds 0` for deterministic answer checks and
allocation probes alone. There is no timing assertion.

```sh
python3 tools/align-bench/graph.py strands --threads 4 --rounds 9 --ms 20 \
    --out tools/align-bench/target/graph-strands
```

The [workloads](graph/strand_cases.rs) use the same original reads, prices,
bounds and prepared DAG across arms. They cover short and long mixed
orientations, divergent reads, repeats, sparse substitutions, nearly all
misses, local similarity, both gap families, palindromes and a palindromic
overlap whose two allowance pairs differ. Check `cases.tsv` for query
counts, bytes and how often reverse wins. Each worker is warm before
timing. `--seed` controls arm order in each round.

| Arm | Work per query |
| --- | --- |
| `ordinary` | One forward scalar call. |
| `dual` | Prepare the reverse complement and call the ordinary worker twice. Compare objectives with forward first on ties. |
| `score-first` | Score twice, then trace only the winner, if any. This comparison covers representable results on the panel. It does not test failure of a losing traceback. |
| `scalar` | One `strands(Both)` scalar call. Compare it with `dual`. |
| `legacy` | Original forward stream on one or the requested number of workers. |
| `forward`, `reverse`, `both` | Corresponding strand-aware streams with the same input limits and worker counts. |

- `samples.tsv` records timed nanoseconds and passes. `summary.tsv` gives
  median nanoseconds per read and throughput for a complete pass (`all`).
  For `first` it gives nanoseconds from opening the iterator to receiving
  one slot, excluding cancellation. Compare scores and traces separately.
- `gaf` measures checked output of precomputed forward or selected hits
  into a reusable byte buffer. See `gaf.tsv` for actual rows and byte counts.
  A change in winners can change both the emitted paths and the omissions.
- A separate allocator-instrumented binary reports requested bytes in
  `heap.tsv`. The first peak and live values and the reused peak are
  relative to the prepared inputs and pool. Retained bytes exclude the
  residual after dropping the worker. Traffic and allocation counts cover
  the warm pass. `buffers.tsv` isolates the reverse buffer before creating
  any worker pools. It uses an empty graph, a zero cutoff and already
  warmed forward scratch, including a one-MiB outlier followed by a short read.
- The strand and evidence panels use a separate heap process per pool
  size. A worker in another pool could otherwise allocate during the
  single-worker sample, even after a broadcast. Check `residual` for a
  change in process-wide live bytes after worker drop. Investigate
  nonzero values in fresh processes, including a pool-only control,
  before attributing them to the aligner.

### Strand evidence, different walks and read support

Run the [evidence panel](graph/evidence.rs) under the same conditions as
the strand panel. Use a fresh output directory for each trial.

```sh
python3 tools/align-bench/graph.py evidence --threads 4 --rounds 9 --ms 20 \
    --out tools/align-bench/target/graph-evidence
```

The panel checks each stream against scalar calls before timing. It checks
each orientation separately, replays the witnesses, rejects a second
copy of the winning ID list and compares all support rows between
checked replay and direct counting. The [script oracle](../../src/graph/tests/walks.rs)
tests optimality separately. Use `--rounds 0` for just verification and heap
accounting. The graphs include a single global chain, a growing SNP bubble,
repeats, repeated merges and a tie case with 64 independent equal branches.

* Compare `score` and `trace` with `both` (ordinary winner), `strands`
  (orientation comparison), `walks` (different walk, trace only) and
  `combined` (both comparisons). All consider both orientations. Inputs and
  graph preparation are outside the timer. The `first` phase times delivery
  of one result, excluding cancellation. The `all` phase drains the stream.
* `observe` replays precomputed results on one thread. `support` includes
  alignment with the selected worker count. The four arms accept canonical
  hits or exclude strand ties, walk ties or either tie. Each pass starts
  with a cleared table. The `table` rows measure building and dropping one
  table, merging one populated table into an empty one, or reading all
  counters in order, without formatting.
* `cases.tsv` includes byte vertices, internal edges, primary misses,
  orientation ties, qualifying alternatives and walk ties. `summary.tsv`
  reports medians and median absolute deviations in ns per read, per
  table or to first delivery, with throughput for full passes. See `samples.tsv` for raw totals
  and `environment.json` for build and shuffle details. The separate
  `heap.tsv` uses the same units and baseline as the strand panel. The
  baseline includes the prepared results for checked replay. A worker
  in the counting arms includes its own single table shared by the pool.

### Many queries on one DAG

Run the [batch panel](graph/batch.rs) on a quiet machine in a fresh output
directory. It defaults to the working tree and uses each revision's root
lockfile and the same Rust 1.91.1 release settings as the comparison above. Use `--rounds 0` to skip
timing. There is no speed requirement.

```sh
python3 tools/align-bench/graph.py batch --threads 4 --rounds 9 --ms 20 \
    --out tools/align-bench/target/graph-batch
```

Every arm uses the same prepared target, queries and inclusive bounds.
One global affine worker (mismatch 2, gap `5 + length`) processes queries
one at a time. The serial and parallel arms consume ordered batch iterators
with the default record and byte limits in a prestarted Rayon pool. Each
pass drops every result. The `first` phase constructs and drops the worker
once per pass. The `reuse` phase starts with a complete untimed pass and
keeps the worker. Pool startup and graph preparation are outside both.
Shuffle the order of the arms within each round with `--seed`.

| Workload | Input |
| --- | --- |
| `tiny` | Two exact queries of 8 bytes on a fork to expose scheduling overhead. |
| `few` and `short` | 4 or 4,096 exact queries of 32 bytes on a fork. |
| `skew` | One unrestricted noisy read on a 768-byte path followed by 31 cheap misses. |
| `noisy` | 64 reads from a 1,024-byte path with a 6% rate of substitution and short indel events. |
| `uneven` | 256 reads. Each group of 16 starts with an unrestricted noisy read on a 768-byte path. One exact match and fourteen 31-byte cutoff misses complete the group. |
| `cutoff` | 1,024 reads of 1,536 bytes. One in 16 matches at zero cost. The rest have a disjoint alphabet and the same zero bound. |

Before timing, compare all scores, misses and complete paths with scalar
calls, replay hits and solve selected inputs with the independent table.
`probes.tsv` gives work per Rayon index on a separate slice call and
maximum read-ahead on the iterators. Check the whole distribution. Very
small batches can run serially even in a multi-worker pool. The
`parallel` label describes the available pool. Larger jobs can finish
before every worker picks up a query.

- `cases.tsv` lists sizes and misses. `samples.tsv` records elapsed
  nanoseconds and complete passes. `summary.tsv` reports median time per
  read, reads/s, query MiB/s and the median, minimum and maximum paired
  speedup (scalar time divided by arm time). Below one means slower.
- `heap.tsv` uses a separate binary and counts requested live heap above
  the prepared inputs and pool, including buffered results. Reused peak
  includes scratch from the first pass. `retained` counts bytes freed by
  dropping the worker after pass two. `residual` measures the difference
  from the initial floor after that drop. Allocation traffic and requests
  cover the second pass alone. Stacks, allocator rounding and RSS are
  outside the meter.
- `io.tsv` and `io-samples.tsv` separate DAG preparation, graph decoding
  including preparation, graph writing, CLI parsing of cached FASTA and
  FASTQ files, and serialization of precomputed answers to a buffered
  counting sink. Each pass covers one graph or all reads. GFA and GAF
  use the native one-segment-per-byte representation. Longer imported
  segments can produce much shorter paths. Output timing excludes disk
  writes and uses a warmed target, including any replay index it needs.
- `environment.json` records the compiler, platform, source and binary
  hashes and run settings. Reuse a build directory with `--build DIR`.

#### Compare delivery, scheduling and encoding

Pass two or more revisions with the same graph batch API, baseline first.
The driver builds the current harness against each revision, including
its own CLI reader and writers. It checks all arms before timing and
shuffles the revision order for each round. Use a different output directory
for each panel and pool size. Run timed comparisons on an idle machine.

```sh
# Set BASE to a commit that provides the graph batch and interchange APIs.
for panel in main extra memory output confirm; do
    python3 tools/align-bench/graph.py batch --arms "$BASE" work --panel "$panel" \
        --threads 4 --rounds 7 --ms 20 --build target/batch-build --out "target/batch-$panel"
done
```

Use `--cases tiny short` to select part of a panel and `--skip-io` for
worker comparisons alone. `order.tsv` records the order and seeds.
Numbered directories correspond to the command-line revisions.
`comparison.tsv` gives medians per pass in ns, paired differences and
paired time ratios (candidate / baseline), with median absolute deviation
of the ratios and the full range. A ratio above one means slower. Examine
individual rows and repeat apparent regressions before drawing conclusions.
For a worker sweep, repeat with `--threads 2`, `4`, `8` and the machine's
available worker count. Each invocation also runs a one-worker pool.
Keep the scalar control and compare both new and reused workers.
For very short cases check the absolute difference per batch as well
as the ratio.

- `main` uses the original workloads above. `extra` adds expensive pairs
  (`pair`, `wide`, `tall`), 4,096 short misses and a dominant unrestricted
  query followed by 31 bounded misses.
- `memory` aligns 32-byte reads globally to an 8,192-byte chain. See
  [the delivery probe](graph/delivery.rs). `windows.tsv` separates streams
  and caller-owned slices. It counts queries admitted between yields on
  implementations that take one input view then join each group before
  yielding. It sums actual walk and run capacities at the high-water mark.
  The requested heap peak includes the instrumented input descriptors
  and active scratch. The graph, reference answer and prepared reads
  already exist at the floor. `first.tsv` measures time to one result and
  to drain 1,024 results without counters. `recovery.tsv` follows an
  oversized single walk through early cancellation, release of the
  caller-owned hit and reuse on a smaller target. Heap values are bytes
  above the floor with both targets prepared.
- `output` times just the writers on precomputed paths for dense and
  sparse native IDs, GFA with byte or longer segments and reloaded
  snapshots. Before timing, [check each row](graph/rows.rs) by parsing
  TSV and JSONL and reconstructing global GAF from the verified paths.
  `index.tsv` measures live and peak allocation for the first
  validated GAF write and allocation counts on first and repeated use.
  The buffer is already live. `first.tsv` measures the first GAF row on
  fresh targets, excluding snapshot loading and final flush.
- `confirm` reserves separate shapes and seeds for a check after tuning.
  It covers two short queries, sparse IDs, a noisy pair, mixed lengths
  and individual limits on nested and tandem graphs.

#### Fresh graph CLI processes

Build each CLI with the same release profile. The [CLI driver](graph_cli.py)
takes one or more executable paths. Each process reads a prepared file
and writes real buffered output. The driver checks every row against
independently generated bytes before timing. It shuffles executable order
within rounds and reports elapsed time, process peak RSS and, for pipes,
time to read the first data row. This includes startup and graph loading.
Use macOS or Linux. The Linux timing path needs `cc` for the small RSS
launcher. Use `--check` in place of `--out` to verify the same inputs
without compiling a launcher or sampling time and memory.

```sh
cargo +1.91.1 build --locked --release --bin bitfront
for panel in memory pipeline confirm; do
    python3 tools/align-bench/graph_cli.py --cli target/release/bitfront \
        --check --panel "$panel" --threads 1 4
done
python3 tools/align-bench/graph_cli.py --cli target/release/bitfront \
    --panel memory --out target/graph-rss.tsv
python3 tools/align-bench/graph_cli.py --cli "$BASE_CLI" target/release/bitfront \
    --panel pipeline --threads 1 4 --sink null file pipe --out target/graph-pipeline.tsv
```

`memory` uses one GFA segment, 1,024 FASTA reads, one worker and TSV.
It varies the batch size for global and infix paths and global scores.
`pipeline` uses 16,384 exact reads against a native snapshot and two GFA
segmentations. `confirm` uses 8,193 mixed hits and misses with escaped
names on a sparse snapshot and four longer segments. File output uses
the filesystem cache without a durability sync. Pipe samples include a
draining reader. Fixture generation and reference checks are untimed.
The summary shows median elapsed time and peak RSS, plus time to the
first data row for pipes. With several executables it also shows the
median and median absolute deviation of paired elapsed time ratios
against the first executable. Above one means slower. The TSV preserves
each sample in nanoseconds and bytes, with order, seed and binary hash.

## Edit-rate plots

CI produces separate score and traceback plots for all four Levenshtein modes and for global affine and two-piece affine alignment. To reproduce those plots with Python 3 and Pillow 9.1 or newer:

```sh
out=tools/align-bench/target/plots
mkdir -p "$out"
python3 tools/align-bench/ksw2/run.py fetch
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features ksw2 --bench rates > "$out/rates.csv"
python3 tools/align-bench/plot_rates.py "$out/rates.csv" "$out"
```

Append `-- --smoke` before the redirect for just 0%, 1%, 10% and 100% edits. The full sweep uses the [local rate panel](#local-csv-panels)'s 20 rates and 48 seeded 1,000 bp templates. Prefix, suffix and infix use 3,000 additional target bases at the free ends. All calls are unbounded. The runner checks scores and replays paths before timing. It rotates engine order over nine calibrated rounds and writes the median and each round in ns/pair. This is separate from the Criterion tables.

Levenshtein compares Bitfront, rust-edlib and WFA2 High. Both [global affine models](#affine-searches) compare Bitfront, KSW2 and BiWFA with WFA2 High for score or Singletrack for traceback. To omit KSW2, skip the fetch and use `--features rust-wfa2/native`. The 0% control stays in the CSV but has no position on the logarithmic axis. Each CI alignment plot artifact also includes the [local affine plots](#local-affine-on-arm64-and-avx-512) and `runner.txt`.

## Search plots

Weekly, release and manual CI runs include the Sassy and Sassy2 comparisons on Linux x86-64 and ARM64. Each `search-plots-*` artifact contains `sassy-time.png`, `sassy-heap.png`, `sassy2-time.png`, `sassy2-heap.png`, `search.csv` and `runner.txt`. To reproduce them on macOS or glibc Linux, use the native build dependencies above, Python 3, curl and Pillow 9.1 or newer:

```sh
out=tools/align-bench/target/search
mkdir -p "$out"
python3 tools/align-bench/fetch_windows.py "$out/grch38.bin"
RAYON_NUM_THREADS=1 RUSTFLAGS="-C target-cpu=native" \
  cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features figures --bench figures -- --windows "$PWD/$out/grch38.bin" > "$out/search.csv"
python3 tools/align-bench/plot_search.py "$out/search.csv" "$out"
```

The fetcher reads a pinned FASTA index and requests only the 16 windows from the Broad Institute's public GRCh38 assembly. It checks the SHA-256 of the uppercase bases in chromosome order before saving the 16 MiB file. Pass `--smoke` after the window file to use only the first 16,384 bases of each record. CI uses full windows. The `--windows` mode skips the separate WFA2 length sweep.

Plots label the compiled target: ARM64 NEON, x86-64 AVX-512 or x86-64 AVX2. On x86-64 without AVX2, use `--features figures,sassy/scalar` as CI does for a portable build. The workloads and measurements are the same as the Sassy and Sassy2 rows below.

## ARM64 and AVX-512 figures

This separate hardware benchmark compares Bitfront with both search engines in [sassy 0.3.1](https://crates.io/crates/sassy/0.3.1) and the pinned WFA2 fork. The `figures` feature enables Sassy and native WFA2 code generation only in this benchmark workspace.

Build and run **on each machine**, using Rust 1.99.1 and its native C toolchain. Pass the uncompressed GRCh38 no-alt analysis set FASTA with its `.fai` index alongside it. On a cluster, run the entire command on the allocated compute node, not the login node. The paired SVG expects NEON on ARM64 and AVX-512F and AVX-512BW on x86-64.

```sh
RAYON_NUM_THREADS=1 RUSTFLAGS="-C target-cpu=native" \
  cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features figures --bench figures -- /path/to/human_GRCh38_no_alt_analysis_set.fasta > arm64.csv
```

To rerun just the best-hit comparison, replace the FASTA path with `--sassy`. This produces only the Sassy rows; keep the other two comparisons when updating an existing CSV.

Use `avx512.csv` for the x86-64 run. Compare the input fingerprints printed to stderr. With both CSVs in the repository root, run the Python 3 renderer to generate `comparison.svg`:

```sh
python3 tools/align-bench/plot.py .
```

The CSVs contain all nine rounds in nanoseconds per record, scan or pair. For each workload the runner warms each engine for at least 200 ms, then doubles its sweep count until the sample takes at least 5 ms. It rotates engine order between rounds and excludes input generation, reusable panel construction, validation and file I/O. It times the libraries' native results without converting them to a common representation.

Each row also records `peak_heap_bytes`. A separate process on macOS or glibc Linux measures peak live heap across two sweeps of the same inputs, starting with a fresh engine. This includes pattern compilation, retained buffers and native results, but not input data, validation, stack space or allocator metadata. It is not process RSS. For each workload, the figure selects the method with the lowest median runtime in the library being compared with Bitfront. Both the time and heap ratios use that method. If Bitfront uses zero heap, the row shows bytes and a dash instead of a heap ratio.

- **Sassy:** Four seeds each generate one pattern and 64 independent 1,024 bp records. Half contain a copy with substitutions, insertions and deletions sampled at distinct sites. The edit count equals `k` except for the 128 bp rows, which share the same six-edit inputs. `infix_align_at_most` and both Sassy best-match calls must agree with unbounded rust-edlib after applying the cutoff.
- **Sassy2:** Take 1,048,576 bases from each of `chr1` through `chr16` at zero-based offset 10,000,000, moving to 40,000,000 if the first window is all `N`. Draw 128 fixed-seed 23 bp patterns from these windows in chromosome order, cycling through the windows. Each smaller panel is a prefix of this list. Time one pass through all 16 uppercase records, one record at a time, with Bitfront `search_prepared` and Sassy2 `search_encoded_patterns`. Both search both strands with IUPAC matching and `k = 3`. The multiset of pattern, strand, end and cost must match for every record. Bitfront returns owned matches; Sassy2 lends its result buffer.
- **WFA2-lib:** Use the [global affine path comparison](#affine-searches) at 1% planted edits. Four fixed-seed pairs per length are shared by all three aligners.

Every panel replays the paths before timing. Tied alignments can use different starts or edit operations.

## Local alignment

```sh
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --bench local
```

The panel times Bitfront's `score`, `locate` and `align` separately. **SW score** is a scalar, rolling-row Smith–Waterman baseline for `score` only, using the selected scoring scheme (default +2 match, −1 mismatch, −2 per gap byte). Before timing, the runner checks the three similarities against Smith–Waterman, verifies the located spans and replays each path. On exact cores with incompatible padding, matching every core byte attains the score ceiling, so validation does not need a quadratic search. Times are median ns/pair over nine rotating rounds. A separate process measures peak live heap in bytes, including owned results but excluding inputs and stack storage.

`Template bp` is the unedited core. Four fixed-seed pairs share the same template and planted edit sites when only the flanks change. `Q clip` and `T clip` are incompatible bytes added **per end** of the query and target. Additional core bytes may also be clipped by the optimum. `Penalty` is the observed range of combined input lengths minus maximum similarity, including all clips and three units per internal edit.

To run one case, pass `--case TEMPLATE_BP RATE_BP QUERY_CLIP TARGET_CLIP`. For example, plant 1% edits in a 1,000 bp core and add 32 bytes on each of the four ends:

```sh
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --bench local -- --case 1000 100 32 32
```

Use `--affine MATCH MISMATCH OPEN EXTEND` for single-piece scoring, or `--two-piece MATCH MISMATCH OPEN1 EXTEND1 OPEN2 EXTEND2` for two pieces. Pass the scoring option before `--case` or `--panel`. The second example charges `min(4 + 2n, 24 + n)` for each complete gap of length `n`:

```sh
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --bench local -- --affine 2 6 5 3
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --bench local -- --two-piece 2 6 4 2 24 1
```

`Penalty` for these models is `MATCH × (query length + target length) − 2 × similarity`, halved for even match rewards. Each Bitfront task reuses its own aligner. The scalar reference scores gaps in the original similarity units. A replayed optimal path certifies the located spans if the ranges agree; a different tied location is checked with a global reference on just those spans.

### Local CSV panels

Run a comma-separated list of distinct panel names or `--panel all`. Repeating a name is an error. For example, on macOS or glibc Linux:

```sh
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --bench local -- --two-piece 2 6 4 2 24 1 --panel rate,clip > dual.csv
RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --bench local -- --affine 2 6 5 3 --panel length,extra,held --bitfront-only > affine.csv
```

| Panel | Four seeded pairs per workload |
|---|---|
| `rate` | 1,000 bp, at 0, 10, 20, 30, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 2500, 3000, 6000 and 10000 edits per 10,000 bases. |
| `length` | 32, 64, 128, 256, 512, 1,000, 2,048, 4,096 and 10,000 bp at 5% planted edits. |
| `clip` | Exact 1,000 bp core with 0, 8, 16, 32, 64, 128 or 256 incompatible bytes at each of the four ends. |
| `extra` | Edited cores with incompatible or independent DNA flanks, exact 288 and 768 bp cores with asymmetric DNA padding, a 128 bp core in an 8,192 bp target, contiguous gaps, unrelated and repetitive DNA, misleading shared ends and minimum-score searches. |
| `held` | Different seeds, lengths, rates and flanks, including the reverse imbalance. Reserve these cases for evaluating changes after tuning. |
| `offset` | Six more held-out cases for byte-score overflow and unequal lengths. Both orientations, 157–553 bp cores with DNA flanks, including highly divergent pairs. |
| `validation` | Repeat `held` and `offset` with template lengths scaled by 9/8 (rounded down) and 10,000 added to the seed indices. Keeps the original panel labels, rates and flanks. |
| `short` | A separate seed stream at 32, 48, 64, 80, 96, 128, 160, 192 and 256 bp with 1%, 5%, 10%, 25% and 100% planted edits. |

`short-gap` inserts three bytes into the query, `long-gap` inserts 96 into the target and `mixed-gaps` does both at different sites. These gaps are in addition to `rate_bp`. `shared-ends` preserves the outer sixteenth on each side of an otherwise unrelated pair. `tight`, `loose` and `miss` use the same inputs with an inclusive minimum of each pair's optimum, half that optimum (rounded down) and one above it. Only Bitfront runs these bounded searches.

The CSV has one row per workload, task and engine. `--version baseline|initial|previous|final` labels the code you built (default `final`); it does not switch revisions. `model` is `fixed`, `affine` or `dual`. The last six columns give the scoring parameters, repeating a single gap piece. The models normally solve different objectives. For a like-for-like single-piece control, compare `--two-piece 2 6 5 3 5 3` with `--affine 2 6 5 3` on the same panel.

`median_ns` is per pair, after calibrating sweeps and rotating engine order. New CSVs include the first timed sweep after validation (`first_ns`, not a cold-cache measurement) separately from the nine calibrated samples (`round_1_ns` through `round_9_ns`). Only those nine enter the median. The runner prints a fingerprint of each workload's pairs and verified scores to stderr. `peak_bytes` includes cold growth, retained workspace and owned results across two sweeps from a fresh engine per row. `live_first` and `live_second` are bytes still live after each sweep, with results dropped but the engine still alive. The runner joins these measurements from the separate heap process by workload and operation.

`--bitfront-only` skips timing and heap sampling for other implementations, including scalar SW. It still runs independent validation. This is useful for long sequences. The optional native features below apply to the unbounded `rate` and `clip` CSV panels and the original Markdown runs, never to `--two-piece`. Compare like tasks: `score` to score and `align` to path. No native engine supplies a `locate` row.

Keep the identical-piece control separate from the other two-piece runs: both schemes have the same model label. Compare rows by model, panel, length, rate, padding, case and task. Use `--panel validation --bitfront-only` for the scaled holdouts or `--panel short --bitfront-only` for the separate short-input stream. The 288 and 768 bp `dna-ends` rows in `extra` measure exact containment with shared-alphabet flanks, not the incompatible padding used in `clip`.

`plot_local.py` renders score, path, model timing, heap, length, clipping and speedup comparisons. For the full set, combine the `baseline`, `initial` and `final` rows with the unbounded affine results from other implementations in `local.csv`. Keep one header. Labels assume fixed `+2/−1/2k`, affine `+2/−6/(5+3k)` and two-piece `+2/−6/min(4+2k,24+k)`. The renderer uses the fastest Parasail median per operation and workload, including that kernel's own heap figure. Zero edits are in the CSV but not on the log-rate axis. With Python 3 and Pillow 9.1 or newer:

```sh
python3 tools/align-bench/plot_local.py local.csv tools/align-bench/target/local-plots
```

### Local affine on ARM64 and AVX-512

The [1,000 bp comparison](../../docs/benchmarks.md#local-affine-alignment) uses the same pairs at each rate on both hosts (48 in current runs, four in the recorded results below). CI labels its plots with `--platform ubuntu-24.04` or `--platform ubuntu-24.04-arm`. The `arm64` and `avx512` labels below are for the Apple M5 Pro and AMD EPYC 9654P respectively. The log axis starts at 0.1%; the CSV also includes exact pairs. Parasail shows the fastest of its three kernels for each task and rate. lBiWFA has no score-only operation.

The optional `seqan3` and `ssw` features need a C++23 compiler. Build [Parasail](#parasail-simd-comparison) and check out [lWFA](#local-wavefront-comparison) as below, then run on each host with Rust 1.99.1. Set `SEQAN3_INCLUDE_DIR` or `SSW_SRC_DIR` to use other source locations.

Build on the CPU you will measure. On x86-64, `-C target-cpu=native` enables Bitfront's striped affine score kernel when the build CPU supports AVX2 or AVX-512BW. A generic x86-64 build uses the portable search instead.

```sh
dir=tools/align-bench/target
git clone --depth 1 --branch 3.4.2 https://github.com/seqan/seqan3.git "$dir/seqan3"
git clone https://github.com/mengyao/Complete-Striped-Smith-Waterman-Library.git "$dir/ssw"
git -C "$dir/ssw" checkout --detach a66636b79ef36ac178122437053be0d8ef345271
platform=arm64  # avx512 on the EPYC
cpu=-mcpu=native
if [ "$platform" = avx512 ]; then cpu=-march=native; fi
out=tools/align-bench/target/local-plots/$platform
mkdir -p "$out"
RAYON_NUM_THREADS=1 RUSTFLAGS="-C target-cpu=native" CFLAGS="$cpu" CXXFLAGS="$cpu" \
  cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
  --features lwfa,parasail,seqan3,ssw --bench local -- --affine 2 6 5 3 --panel rate > "$out/local.csv"
python3 tools/align-bench/plot_local.py "$out/local.csv" "$out" --platform "$platform"
```

Once both platform directories are on the same machine, assemble the four-panel figure without rescaling or overwriting the individual plots:

```sh
dir=tools/align-bench/target/local-plots
python3 tools/align-bench/plot_local.py --combine "$dir" "$dir/local-affine-1kb.png"
```

[SeqAn3 3.4.2](https://github.com/seqan/seqan3/releases/tag/3.4.2) uses `align_pairwise` on one pair at a time, not SIMD across a batch. It requests just the score or also both spans and the gapped alignment. [SSW](https://github.com/mengyao/Complete-Striped-Smith-Waterman-Library/tree/a66636b79ef36ac178122437053be0d8ef345271) uses a 16-bit striped profile, SSE2 on x86-64 and the bundled SSE-to-NEON port on ARM64. It charges 8 for the first gap byte and 3 thereafter, equivalent to SeqAn3's −5 opening and −3 extension. Flag 0 skips traceback; flag 1 requests a packed CIGAR. Both timings include input encoding, SSW profile construction when applicable, native result construction and destruction. Path validation replays each result on the original bytes outside timing and allows optimal ties.

### Parasail SIMD comparison

The optional `parasail` benchmark feature adds [Parasail 2.6.2](https://github.com/jeffdaily/parasail/releases/tag/v2.6.2) striped, prefix-scan and diagonal Smith–Waterman to the same local panel. Build the static library once in the benchmark target directory, or set `PARASAIL_LIB_DIR` to the absolute directory containing `libparasail.a`.

```sh
dir=tools/align-bench/target
git clone --depth 1 --branch v2.6.2 https://github.com/jeffdaily/parasail.git "$dir/parasail-2.6.2"
cmake -S "$dir/parasail-2.6.2" -B "$dir/parasail-build" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_FLAGS=-fno-strict-aliasing \
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
  -DBUILD_SHARED_LIBS=OFF -DWITH_OPENMP=OFF
cmake --build "$dir/parasail-build" --target parasail --parallel
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --features parasail --bench local
```

Use position-independent objects for Linux's default PIE executables. With GCC 14.3 at `-O3`, Parasail 2.6.2's diagonal reduction can return −32,759 even for one matching base. `-fno-strict-aliasing` fixes the SIMD lane reads without lowering the optimization level. To check an existing build, append `-- --affine 2 6 5 3 --case 1 0 0 0`; every kernel must score 2.

Append the same `-- --case` arguments for a single workload. Use nonempty inputs up to 16,382 bytes each. The runner checks that the 16-bit dispatchers return SIMD results without saturation. The default matrix scores matches +2 and mismatches −1, including distinct `X` and `Y` flank symbols.

For affine local alignment, pass `--affine MATCH MISMATCH OPEN EXTEND` before the optional `--case`. For example, to use the paper's scoring:

```sh
cargo bench --locked --manifest-path tools/align-bench/Cargo.toml --features parasail --bench local -- --affine 2 6 5 3
```

Bitfront charges `OPEN + n * EXTEND` per gap. Parasail charges opening **instead of** extension for the first byte, so this example passes Parasail `open=8, extend=3`. Omit `--features parasail` to run the same panel without the native library.

Compare `score` with the three Parasail score columns, and `align` with the three path columns. Parasail score calls also report ends, not starting positions. Path calls include native traceback and owned packed CIGAR extraction. All paths are replayed before timing, allowing different optimal spans. Matrix construction is outside timing and heap sampling; query profile creation, result allocation and destruction are included per pair.

### Local wavefront comparison

The `lwfa` feature adds the [authors’ C++ lWFA and lBiWFA kernels](https://github.com/ljw20180420/wavefront_local/tree/c9a1b4c5740ffe8005f588c7cc02c864ea44454e/cpp/src) to the same panel. It selects `--affine 2 6 5 3` by default and rejects other single-piece costs. Omit the feature for fixed scores. Use a C++23 compiler and either set `LWFA_INCLUDE_DIR` to the checkout's `cpp/src` or run:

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

To reproduce the CI comparison with **both WFA2-lib and KSW2**, run the following on AArch64 or SSE4.1+ x86-64. Repeat with `--two-piece` after `--` for the second gap model.

```sh
python3 tools/align-bench/ksw2/run.py fetch
for task in score path; do
  RUSTFLAGS="-C target-cpu=native" cargo bench --locked --manifest-path tools/align-bench/Cargo.toml \
    --features ksw2 --bench affine -- --task "$task" --case global 10000 100
done
```

KSW2 uses `extz2` for single-piece gaps and `extd2` for two pieces. Both use zero match reward, so the fixed-end score is the negative of Bitfront's cost. The comparison disables banding and Z-drop, checks the final cell rather than the extension maximum, and replays `M` columns against the original bases. Timing includes conversion from ASCII to nt4. Peak heap includes that buffer, the kalloc arena and the reusable packed CIGAR. Score-only calls skip CIGAR construction.

The `ksw2` feature enables native WFA2 and adds KSW2 only to global cases. Each pair must have two nonempty canonical DNA sequences, at most 1,000,000 bases combined, at most 110 million cells and at most 224 MiB of estimated trace storage for paths. For larger comparisons use WFA2 alone:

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

### Global matrix

Run the CI matrix from the repository root on a native [KSW2 host](#ksw2-and-minimap2).

```sh
b=tools/align-bench
out=$(mktemp -d)
python3 "$b/ksw2/run.py" fetch
RUSTFLAGS='-C target-cpu=native' RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  cargo bench --locked --manifest-path "$b/Cargo.toml" --features ksw2 --bench affine \
  -- --panel matrix > "$out/matrix.csv"
python3 "$b/affine_report.py" "$out" --platform "$(uname -m)" > "$out/affine-report.md"
```

For a smaller run, add `--smoke` to `--panel matrix` and to `affine_report.py`. This keeps every length and rate but uses only the first seed. The [report guide](../../docs/benchmarks.md#reading-the-length-matrix) explains the ratios. The report checks the full set of measurements before publishing results.

The matrix uses the unbounded one- and two-piece [global comparisons](#affine-searches) for score and traceback. `matrix.csv` reports nanoseconds per pair over a sweep, with peak bytes across the sweep. The target length identifies the template; query lengths vary with indels. Above 500 planted edits we omit Singletrack entirely, including validation, and retain BiWFA. Each measurement validates results, rotates engine order over nine calibrated rounds and measures heap separately from a fresh engine across two sweeps.

## Compare with a previous Bitfront commit

Pass `--compare REV` first to add the specified revision to both the timing and memory tables for **score rows only**. Older revisions need not provide a path interface. `REV` is a commit, tag, or branch in this local Git repository. For example, compare the current working tree (including uncommitted changes) with the initial release:

```sh
RUSTUP_TOOLCHAIN=1.99.1 sh tools/align-bench/run.sh --compare 23f3d9c639a6a9950eabef29853dcdb2288c2180
```

Append `--smoke` or a custom `--case` (including `--flank` and `--swap` for global cases) to use a smaller panel. For example, `sh tools/align-bench/run.sh --compare HEAD --samples 50 --case suffix 256 1250 31` measures a bounded suffix miss. The `previous / Bitfront` column compares median time in the timing table and peak heap in the memory table; above 1× favors the working tree in both. Both versions score the same byte slices in the same release binary. The runner checks each result against the unbounded rust-edlib score for the same search mode before timing. Criterion warms up and measures one engine at a time.

This option requires Python 3 and Git. It resolves `REV` to a full commit ID and loads that source through a local Git dependency, without switching branches or modifying either tracked lockfile. Cargo resolves both versions together in a temporary project seeded with the benchmark lockfile; the chosen commit must have compatible dependencies and expose `distance`, `prefix_distance`, `suffix_distance`, and their `_at_most` variants. Revisions without `infix_distance` and `infix_distance_at_most` omit infix rows from the standard and smoke panels and reject an explicit `--case infix`.
