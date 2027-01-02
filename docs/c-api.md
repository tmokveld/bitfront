# Bitfront from C, C++ and other languages

Use the [C99 header](../bitfront-c/include/bitfront.h) and the SDK for your machine. A C or C++ compiler and the platform runtime are enough to use a prebuilt SDK. You do not need Cargo, Rust, Python or the Bitfront CLI.

## Install a release and run an alignment

Download `SHA256SUMS` and **one** `bitfront-c-<version>-<target>.tar.gz` from the same [release](https://github.com/tmokveld/bitfront/releases/latest). `<version>` omits the tag's `v`. The similarly named standalone executables are the CLI, not the SDK.

| Platform | Target | Shared library to deploy |
| --- | --- | --- |
| Linux x86-64, glibc | `x86_64-unknown-linux-gnu` | `lib/libbitfront.so.1` |
| Linux ARM64, glibc | `aarch64-unknown-linux-gnu` | `lib/libbitfront.so.1` |
| macOS Apple silicon | `aarch64-apple-darwin` | `lib/libbitfront.1.dylib` |
| Windows x64, MSVC | `x86_64-pc-windows-msvc` | `bin/bitfront_1.dll` |

The Linux x86-64 SDK also has an AVX2 build in `lib/glibc-hwcaps/x86-64-v3/`. With glibc 2.33 or newer, the loader uses it on processors that support it, provided you deploy that directory beside `libbitfront.so.1`. Without it, or on older systems, programs use the baseline library. The static libraries and the Windows DLL are baseline builds. To make faster ones, build the SDK from source with `RUSTFLAGS="-C target-cpu=x86-64-v3"`.

On Linux or macOS, substitute the downloaded name below. Keep the symlinks when extracting. This example uses only files from the archive:

```sh
archive=bitfront-c-0.8.0-aarch64-apple-darwin.tar.gz
# Use sha256sum instead of shasum -a 256 on Linux if needed.
grep -F "  $archive" SHA256SUMS | shasum -a 256 -c - && tar -xzf "$archive"
sdk="$PWD/${archive%.tar.gz}"
cc -std=c99 -I"$sdk/include" "$sdk/share/bitfront/examples/alignment.c" \
   -L"$sdk/lib" -lbitfront -Wl,-rpath,"$sdk/lib" -o alignment
./alignment
```

On Windows, use a Visual Studio x64 Developer PowerShell. Compare the SHA-256 hash to the entry in `SHA256SUMS` before extraction:

```powershell
$archive = 'bitfront-c-0.8.0-x86_64-pc-windows-msvc.tar.gz'
Get-FileHash $archive -Algorithm SHA256
Select-String -SimpleMatch $archive SHA256SUMS
tar -xzf $archive
$sdk = (Resolve-Path ($archive -replace '\.tar\.gz$','')).Path
cl /std:c11 /I"$sdk\include" "$sdk\share\bitfront\examples\alignment.c" "$sdk\lib\bitfront.lib"
Copy-Item "$sdk\bin\bitfront_1.dll" .
.\alignment.exe
```

Expected output: `score=1 target=[2,9) cigar=3=1D3=`. The example aligns `ACGTAC` inside `TTACGATACGG`. Substitute [distance.c](../bitfront-c/examples/distance.c) or [search.c](../bitfront-c/examples/search.c) for [alignment.c](../bitfront-c/examples/alignment.c) to run the other examples.

For deployment, keep the versioned library name. On Windows put the DLL beside the executable. On Linux and macOS, instead of embedding the SDK's absolute path, you can package a `lib` directory next to `bin` and set the executable's run path to `'$ORIGIN/../lib'` or `'@loader_path/../lib'` respectively. Restart the application after replacing the library.

**Keep the shared library loaded until process exit after calling a batch or search operation.** Even `bitfront_search` and `bitfront_contains` on a single record can initialize a persistent worker pool. Workers may still execute library code after every call returns and every handle is freed. Do not call `dlclose` or `FreeLibrary` on the last reference. In plugin hosts and managed runtimes, retain a process-lifetime reference rather than unloading the library with the plugin.

## CMake and pkg-config

Pass the extracted directory as `-DCMAKE_PREFIX_PATH="/path/to/sdk"` at configure time. In your `CMakeLists.txt`:

```cmake
cmake_minimum_required(VERSION 3.20)
project(example LANGUAGES C)
find_package(bitfront CONFIG REQUIRED)
add_executable(example alignment.c)
target_link_libraries(example PRIVATE bitfront::bitfront)
```

For static linking, use `bitfront::bitfront_static` instead. It supplies the archive and required system libraries. On Windows `lib/bitfront.lib` is the DLL import library; `lib-static/bitfront_1.lib` is the static library. Use the default dynamic MSVC runtime. On Unix the static archive is `lib-static/libbitfront_static.a`. Keep `lib-static` separate from `lib` so tools such as cgo can use the shared library without processing the archive. Static applications must relink to pick up updates.

For a shared build with pkg-config, use a prefix without spaces for shell word splitting:

```sh
export PKG_CONFIG_PATH="$sdk/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
cc -std=c99 "$sdk/share/bitfront/examples/distance.c" \
   $(pkg-config --cflags --libs bitfront) -Wl,-rpath,"$sdk/lib" -o distance
./distance
```

Use `pkg-config --cflags --libs bitfront-static` to select the archive and its system dependencies instead, omitting `-Wl,-rpath,...`. The two libraries have distinct linker names so `-lbitfront` always selects the shared library. `pkg-config --variable=staticlib bitfront` gives the archive path.

### Go example

The [Go 1.20+ example](../bitfront-c/examples/distance.go) uses cgo and the same pkg-config file. With `PKG_CONFIG_PATH` set as above, a prefix without spaces and a C compiler on `PATH`:

```sh
CGO_ENABLED=1 go run -ldflags="-extldflags=-Wl,-rpath,$sdk/lib" "$sdk/share/bitfront/examples/distance.go"
# 1
```

Other FFIs should use the platform C calling convention, natural alignment, unsigned pointer-sized `size_t`, and the exact integer widths from the header. Pass a `bitfront_bytes` descriptor **by value**, options and outputs by pointer. Pin managed buffers through the whole call, including any parallel work. No callback or foreign allocator is required.

## Choose an operation

Pairwise calls compare literal bytes, query first. `bitfront_bytes` contains a `const uint8_t *` and a length, not a C string. Include embedded NULs in the length; exclude a string literal's trailing terminator unless it is part of the sequence. `{NULL, 0}` is empty.

| Call | Successful output |
| --- | --- |
| `bitfront_score` | `uint64_t` edit distance, affine cost or local similarity; no traceback |
| `bitfront_locate` | Score and both ranges; no traceback |
| `bitfront_align` | One result, index 0, including an extended CIGAR |
| `bitfront_score_many` | One caller-provided `bitfront_score_result` per target, in order |
| `bitfront_align_many` | One results slot per target, including misses |
| `bitfront_contains` | `uint32_t` 0 or 1 without collecting hits |
| `bitfront_search`, `bitfront_search_many` | All reported hits, possibly zero |

Pass `NULL` options for unbounded global edit distance. To change a setting, initialize the complete options object before writing fields:

```c
bitfront_options o;
bitfront_status s = bitfront_options_init(&o, sizeof o);
if (s != BITFRONT_OK) return 1;
o.mode = BITFRONT_INFIX;
o.has_cutoff = 1;
o.cutoff = 1;
uint64_t edits;
s = bitfront_score(query, target, &o, &edits);
```

- `GLOBAL`, `PREFIX`, `SUFFIX` and `INFIX` consume the whole query and respectively all, a prefix, a suffix or a substring of the target. The allowed target span can be empty. Constants use the `BITFRONT_` prefix.
- `UNIT` minimizes edits. `AFFINE` minimizes cost, with a positive `mismatch` and gaps priced as `gap_open + n * gap_extend`, **including the first extension**. `TWO_PIECE` uses the cheaper formula per whole gap, adding `second_gap_open` and `second_gap_extend` as the alternative. Extensions are positive; opens may be zero. With either affine model, `ENDS_FREE` accepts four separate [free-end limits](../README.md#aligning-an-overlap).
- `LOCAL` maximizes similarity between substrings. `UNIT` uses +2 per match, −1 per mismatch and −2 per gap byte. With affine scoring, set positive `reward`, mismatch and gap penalties. When nothing matches, zero and two empty ranges at the origin are optimal.
- With `has_cutoff = 1`, the bound is an **inclusive maximum** except for `LOCAL`, where it is an **inclusive minimum**. Zero is a valid bound. Tied pairwise placements and paths are not canonical. Compare scores, not byte-identical CIGARs across versions, bounds or operations.

All ranges are zero-based, half-open byte intervals in the original inputs. The CIGAR excludes clipped ends. `=` and `X` consume both inputs, `I` only query bytes and `D` only target bytes. For a reverse hit the CIGAR follows the forward target; the query coordinates still refer to the original pattern.

### Prepare a graph and align independent queries

The [installed graph example](../bitfront-c/examples/graph.c) shows
construction, an ordered batch with a miss and cleanup. Build the SDK
from this checkout if the installed header lacks `bitfront_graph`.
An older ABI 1 binary can load the new library. A caller using new graph
symbols needs a library exporting them.

- Use `bitfront_graph_read(data, &graph)` with a complete, uncompressed
  [forward GFA1 file or BFG snapshot](graph-formats.md). Results use the
  stable byte IDs. The C API exposes placements, without segment metadata,
  GAF output or progressive mutation.
- Alternatively pass arrays of `bitfront_graph_node` and
  `bitfront_graph_edge` to `bitfront_graph_new`. Give every literal byte
  a unique `size_t` ID. Include explicit edges from `BITFRONT_GRAPH_SOURCE`
  (0) and into `BITFRONT_GRAPH_SINK` (`SIZE_MAX`). An edge directly between
  the two admits the empty path. Do not label the endpoints. See
  [explicit endpoints](graph.md#supply-explicit-ids-and-endpoints).
- A successful call owns its prepared graph and copies all input it needs.
  Share the immutable handle across calls and threads. After the last call
  and after freeing all dependent support tables, use `bitfront_graph_free`. Each batch reuses workers within that call.
  The public handle holds no mutable alignment scratch.

`bitfront_graph_score` skips traceback and writes a `uint64_t`.
`bitfront_graph_align` returns an owned `bitfront_graph_results` with
one entry at index 0 on success. Both report a threshold miss directly.
Pass `NULL` options for **global unit cost**. Use `bitfront_options_init`
and set `scoring = BITFRONT_AFFINE`, `mismatch = 2`, `gap_open = 5` and
`gap_extend = 1` to match the graph CLI's default costs.

Use `BITFRONT_GLOBAL`, `BITFRONT_PREFIX`, `BITFRONT_INFIX`,
`BITFRONT_LOCAL` or `BITFRONT_ENDS_FREE`. The same scoring and inclusive
cutoff conventions as pairs apply. `SUFFIX` is unsupported. `ENDS_FREE`
requires affine or two-piece costs. Its `target_prefix` and `target_suffix`
bound free graph bytes and can exceed the longest path. Each query
allowance must fit that query. See [graph endpoints and ties](graph.md).

`bitfront_graph_score_many` and `bitfront_graph_align_many` take the
prepared target, an array of `bitfront_bytes` queries, count, options,
optional bounds and an output. Submit one bounded slice at a time. Calls
join before returning. Keep graph, inputs and arrays live throughout.
Use `NULL` bounds to share the options cutoff. Alternatively clear
`options.has_cutoff` and pass one `bitfront_graph_bound` per query.
Set `reserved` to zero, `has_cutoff` to 0 for unbounded or 1 to apply
`cutoff`. An inclusive `UINT64_MAX` cost limit can still give a miss
where an unbounded call reports overflow.

Check the batch status first. A malformed descriptor, invalid shared
configuration or invalid bound flag fails the call. Discard all outputs
on such a failure. On `BITFRONT_OK` there is one slot per query, including
misses and errors. Read each `bitfront_score_result.status` for scores,
or call `bitfront_graph_results_get` for paths. `BITFRONT_INVALID_OPTIONS`
can identify a query with excessive free ends. `BITFRONT_OVERFLOW` can
identify an unrepresentable cost or similarity. Later entries remain
accessible. A zero count succeeds and permits null arrays.

The score operation fills your result array without traceback. For
paths, budget for **every** hit in the submitted slice. The handle owns
all walks, edit runs and CIGAR strings independently of the graph and
queries. A global walk includes every deleted byte and can be much
longer than the query. To bound this storage, submit smaller slices and
free each completed handle before the next call. See [pending walk
storage](graph.md#predict-pending-walk-storage) for an example.

`bitfront_graph_results_count` counts slots. A successful
`bitfront_graph_results_get` gives the charged query interval, stable
`start_cut` and `end_cut` IDs, score, walk length, run count and a borrowed
extended CIGAR. Its length excludes the final NUL. Use
`bitfront_graph_results_vertex` for the ID at each walk position and
`bitfront_graph_results_run` for each `(len, op)` pair. `op` is an ASCII
code. Deletions consume a vertex and insertions consume a query byte.
Both accessors check the row and element indices. A miss or error has
no path. The result and CIGAR can be shared for reading until
`bitfront_graph_results_free`. Free that handle exactly once, even when
only some rows succeeded. Both graph destructors accept `NULL`. As with
pair batches, keep the shared library loaded for the process lifetime.

### Select the graph query strand

The four `_stranded` functions take a `uint32_t` policy immediately
before the output pointer. The other arguments match the corresponding
graph calls above. Use `BITFRONT_STRANDS_FORWARD` for arbitrary supplied
bytes, `BITFRONT_STRANDS_REVERSE` for the DNA reverse complement, or
`BITFRONT_STRANDS_BOTH` for the best of the two. `BITFRONT_STRANDS_AUTO`
is invalid here. The graph stays forward. Forward wins a tie on minimum
cost or maximum local similarity. Reverse and both require DNA IUPAC
letters throughout the query, excluding U. Comparisons remain literal
and case sensitive. Query allowances apply in original read order.

| Operation | Reading the result |
| --- | --- |
| `bitfront_graph_score_stranded` | Check the returned status before reading the `bitfront_graph_score_result`. |
| `bitfront_graph_score_many_stranded` | Provide one such record per query. Check each `status` after a successful call. A missing or failed slot has zero `score` and `strand`. |
| `bitfront_graph_align_stranded` | On success, use index 0 in the owned graph results. |
| `bitfront_graph_align_many_stranded` | Use the original query index for every accessor, including after a failed row. |

A successful score record gives `score` and `strand`. For paths,
`bitfront_graph_results_strand(results, i, &strand)` writes an `int32_t`
and returns the same row status as `bitfront_graph_results_get`.
Winners are `BITFRONT_FORWARD` (+1) or `BITFRONT_REVERSE` (−1).
Legacy path results always report forward. On reverse, complement and
reverse the original `[query_start, query_end)` slice for replay. Keep
the walk and runs in stored order, including `I` for query insertions.

`BITFRONT_INVALID_DNA` identifies a bad query. A failure on either
requested strand fails the query. The new score array has its own
element type. The old options, score and hit layouts, ABI major and
ownership rules are unchanged. Release the path handle once with
`bitfront_graph_results_free`. See the installed
[C score batch](../bitfront-c/examples/graph_strands.c) and
[C++ local alignment](../bitfront-c/examples/graph_strands.cpp).

### Compare strands and alternative walks

The [installed C example](../bitfront-c/examples/graph_evidence.c) scores
without a path. The [C++ example](../bitfront-c/examples/graph_evidence.cpp)
finds a different exact walk on the winning strand. Both use new ABI 1
symbols and the existing options and policy values. Use a build of this
checkout if the header lacks `bitfront_graph_report`.

For the cheapest orientation comparison, call
`bitfront_graph_score_evidence` or `bitfront_graph_score_many_evidence`.
Supply one `bitfront_graph_strand_evidence` per input. Each has a
`winner` with the same fields as a stranded score, plus independent
`forward_status`, `forward_score`, `reverse_status` and `reverse_score`.
Only `BITFRONT_GRAPH_HIT` supplies an exact score. The other possibilities
are `BITFRONT_GRAPH_MISS` and `BITFRONT_GRAPH_NOT_REQUESTED`.

For placements, call `bitfront_graph_align_report` or
`bitfront_graph_align_many_report`. Pass a nonempty combination of flags.

| Flag | Read with | Work |
| --- | --- | --- |
| `BITFRONT_GRAPH_STRAND_EVIDENCE` | `bitfront_graph_report_strands` | Save the ordinary strand outcomes |
| `BITFRONT_GRAPH_ALTERNATIVE` | `bitfront_graph_report_walk` | An extra exact search across all requested strands for a different charged ID list |

The flags work independently. Combine them with bitwise OR to keep both.
The walk comparison has its own `winner`, `alternative_status`,
`alternative_score` and `alternative_strand`. A `BITFRONT_GRAPH_HIT`
can be on the winning strand. `BITFRONT_GRAPH_NO_HIT` means no primary
qualified. `BITFRONT_GRAPH_MISS` rules out a competitor within the bound.
`BITFRONT_GRAPH_ABSENT` means an unbounded search proved that no other
legal walk exists. A unique walk may admit several optimal scripts.
See [walk identity and local competitors](graph.md#is-there-an-equally-good-way-through-the-graph).

Both comparisons use `tied` (1, 0 or `BITFRONT_TIE_UNAVAILABLE`).
A strand comparison requires two requested strands and a winner.
A walk comparison requires a winner. A hit beating a miss wins outright.
Only read `margin` when `has_margin` is 1. It gives extra cost or lost
similarity for two exact scores. No field estimates a probability.

**Check the function result, then the row.** Scalar evidence calls return
`BITFRONT_OK` even on a completed miss, so read `winner.status` before
using its score or strand. Errors fail a scalar call. Batches preserve
the usual per-index errors and later slots. A negative score slot status
invalidates the rest of that slot. Report accessors return the query
error directly, or `BITFRONT_INVALID_OPTIONS` for a disabled comparison.

Use `bitfront_graph_report_winners` and
`bitfront_graph_report_alternatives` for the two **borrowed** results
views. The second is null without the alternative flag. Use the normal
`bitfront_graph_results_*` read accessors on either view. A missing path
reports `BITFRONT_MISS`. The report owns the paths and CIGARs even
after the graph is freed. Release only the report, once, with
`bitfront_graph_report_free`. Never free either view. Stream by submitting
bounded slices and releasing each report after use. Budget for every
returned path in the slice, plus the [delivery window](graph.md#predict-pending-walk-storage)
and worker scratch.

### Count independent reads on the same graph

Create `bitfront_graph_support` with `bitfront_graph_support_new`.
**Free the table before the graph.** Use `bitfront_graph_support_free`.
The table borrows the exact graph instance and owns one set of counters.
Give a writer exclusive access to the table. Parallel readers may share
a table while no writer is active. Separate tables may share a graph.

| Filter | Evidence required for an existing placement |
| --- | --- |
| `BITFRONT_SUPPORT_CANONICAL` | Ordinary result or report |
| `BITFRONT_SUPPORT_EXCLUDE_STRAND_TIES` | Strand evidence and both strands |
| `BITFRONT_SUPPORT_EXCLUDE_WALK_TIES` | Alternative search on the requested strands |
| `BITFRONT_SUPPORT_EXCLUDE_TIES` | Both flags and both strands |

- For direct counting, use `bitfront_graph_support_align` or
  `bitfront_graph_support_align_many`. Only the filter's comparisons
  are computed. A miss counts as a processed read. Invalid options or
  descriptors fail the whole batch before any update. After a successful
  batch call, inspect `bitfront_graph_progress.status`. A negative value
  identifies a query failure at index `processed`. Earlier counts remain
  available. On full success `processed` equals the submitted count.
- To reuse placements without solving again, use
  `bitfront_graph_support_observe` with the original query, result and
  slot. Pass a null result and index 0 for a scalar miss. For a report,
  use `bitfront_graph_support_observe_report`, including on misses.
  Missing comparisons, incompatible policies and failed structural replay
  give `BITFRONT_INVALID_EVIDENCE`. Each update checks the supplied paths
  before writing any counter. Replay cannot prove optimality or that an
  ordinary result came from the stated policy. Keep the inputs paired.
- `bitfront_graph_support_totals` copies the disjoint counts of
  misses, unpaired hits, excluded paired hits and accepted reads, plus
  visit and traversal totals. The optional tie diagnostics can overlap.
  Iterate `bitfront_graph_support_vertex` up to `vertex_count` and
  `bitfront_graph_support_edge` up to `edge_count`, starting at zero.
  These are sorted indices, independent of the stable IDs in the output.
  See [counting and tie bias](graph.md#count-support-on-a-fixed-graph).
- Use `bitfront_graph_support_merge` to add a disjoint set counted on
  the same graph handle with the same policies. Overflow or incompatibility
  leaves the destination unchanged. `bitfront_graph_support_clear`
  resets all counters and reuses storage.

### Compile and reuse a panel

Call `bitfront_search_options_init(&o, sizeof o)` on a `bitfront_search_options` or pass `NULL` for defaults. `bitfront_searcher_new` compiles one or more patterns, preserving duplicates and indices. `max_distance` must be smaller than every pattern length. The defaults are exact matching with case-insensitive IUPAC ambiguity, both strands and a maximum `N` fraction of 0.2 per matched target span. For arbitrary binary patterns set `alphabet = BITFRONT_LITERAL`; automatic strand selection then uses only the forward pattern. `BITFRONT_DNA` requires A/C/G/T patterns.

Reuse the searcher with `bitfront_contains`, `bitfront_search` or `bitfront_search_many`. Records never join. Hits are ordered by record, pattern, forward before reverse, then end. The [selection modes](search.md#choosing-which-hits-to-report) are `MINIMA`, `BEST`, `ALL` and `ALIGNMENTS`. The last can generate exponentially many paths. Search with no hits returns `BITFRONT_OK` and a results count of zero, not a cutoff miss.

## Errors, memory and threads

`bitfront_status` is a signed 32-bit integer. `BITFRONT_OK` (0) means success. `BITFRONT_MISS` (1) means the optimum was excluded. For batches, check the call first, then each score's `status` or the return from `bitfront_results_get`. A miss does not shift later indices. Negative values indicate errors: invalid arguments (−1), invalid options (−2), overflow or storage limits (−3), invalid panel or cutoff (−4), bad index (−5), a caught panic (−6), invalid graph data or topology (−7), invalid graph query DNA (−8), or incompatible evidence (−9). Use `bitfront_status_message(s)` for display, never for control flow. No thread-local last-error state is needed.

- Keep each input and array readable, contiguous, initialized and unchanged through return. Counts are elements; lengths are bytes. `NULL` is valid for zero-length buffers and zero-count arrays. Positive lengths must fit `PTRDIFF_MAX` in bytes. Even valid sizes can exceed algorithm limits; for example, local alignment requires a combined length below `INT32_MAX`.
- Output pointers must be writable, naturally aligned and disjoint from inputs and each other. Handle outputs require fresh slots and become `NULL` when the function returns `BITFRONT_MISS` or an error. Do not read other outputs unless the call succeeded. Discard the entire batch on error.
- The library checks nulls, alignment, size arithmetic and configuration values. It cannot detect forged or expired pointers, incorrect allocation sizes, races, or double frees. These violate the interface. Panics are caught at the boundary; fatal process failures such as allocator aborts are not recoverable statuses.
- You may release the original patterns immediately after compilation. Results survive input changes and destruction of the searcher. Use `bitfront_results_count`, then `bitfront_results_get` for zero-based indices. Each copied `bitfront_hit` borrows its immutable NUL-terminated `cigar` **only until `bitfront_results_free`**. Its `cigar_len` excludes the terminator. Copy the bytes before freeing if needed later.
- Free each owned handle exactly once with its matching destructor from the same loaded library. All accept `NULL`. Never call `free` on handles, CIGARs, status messages or version strings. Status and version strings remain valid while the library is loaded.
- Independent calls can run concurrently. Immutable searchers and results can be shared across threads. Synchronize destruction with every call and borrowed view. Batch tasks finish before the call returns, but the worker threads stay available. Set `RAYON_NUM_THREADS` before starting the process to limit the worker pool.

## Binary compatibility

`bitfront_abi_version()` returns the ABI major (`BITFRONT_ABI_VERSION`, currently 1). `bitfront_version()` returns the package version as a NUL-terminated string. They are independent. On the same supported OS, architecture, C ABI and compatible system runtime, a **binary linked against ABI 1 keeps working with later ABI 1 shared libraries without recompilation or relinking**.

- The ELF SONAME `libbitfront.so.1`, Mach-O install name `@rpath/libbitfront.1.dylib` and Windows import name `bitfront_1.dll` stay fixed. Breaking changes require another ABI major and loader name.
- Existing symbols, calling conventions, types, numeric constants, field offsets, alignment, array strides, defaults, ownership and operation semantics are preserved. The byte descriptor and output structures never grow. Handles stay opaque. New operations can use new symbols. Exact error wording, dispatch strategy and the choice among tied optima are not fixed.
- Only the two options structures can grow. Always pass the caller's `sizeof` to the initializer. It writes the largest complete supported prefix that fits and records its size in `struct_size`. Never overwrite this field or rely on zero initialization. New libraries accept every previously published size and preserve the defaults for absent fields. Old libraries ignore unknown tails. Check the initialized size before using new fields and check symbol availability before using new operations.
- Each extension must have a strictly larger `sizeof` and keep the same alignment. Freeze every published prefix, including padding. Start new fields at or beyond the previous `sizeof` and explicitly reserve and zero any trailing padding. For example, adding a 32-bit field to the 104-byte pair options requires four reserved bytes to bring the size to 112. The next extension starts at offset 112, never 108. Otherwise two revisions would advertise the same size.
- The frozen [v1 client](../bitfront-c/tests/v1.c) does not include the current header. The test suite checks signatures, layouts, constants and exported names. With a previous SDK it links the client once, runs it, replaces only the shared library and runs the same executable again.

## Building and testing from source

Only SDK developers need Rust 1.91.1 or newer. Use a native toolchain matching the target table and CMake 3.20+ (3.22+ for the tests). The C compiler must target the Rust host architecture. On macOS use native `arm64`, not an Intel or universal build. From the repository root:

```sh
sdk="$PWD/bitfront-c/target/sdk"
cmake -S bitfront-c -B bitfront-c/target/build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$sdk"
cmake --build bitfront-c/target/build --config Release
cmake --install bitfront-c/target/build --config Release
cargo test --locked --manifest-path bitfront-c/Cargo.toml --lib
cmake -S bitfront-c/tests -B bitfront-c/target/consumers -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$sdk"
cmake --build bitfront-c/target/consumers --config Release
ctest --test-dir bitfront-c/target/consumers -C Release --output-on-failure
```

For the consumer configure step add `-DBITFRONT_BASELINE_PREFIX=/path/to/previous/sdk` to test binary replacement and `-DBITFRONT_SANITIZE=ON` for ASan and UBSan with a supported Clang or GCC toolchain. To reproduce the ABI 1 release test, point the baseline at the extracted [v0.2.0 SDK](https://github.com/tmokveld/bitfront/releases/tag/v0.2.0) for the same target, not a second copy of the new build. `ctest --test-dir bitfront-c/target/consumers -C Release -V -R abi_v1` shows both library paths.

On x86-64 Linux add `-DBITFRONT_HWCAPS=ON` to the SDK configure step to include the AVX2 build, as the released SDK does.

A standalone `cargo build --locked --release --manifest-path bitfront-c/Cargo.toml` produces raw library files; use the CMake install for the matching loader names, import library and metadata.

To measure the installed shared call against direct Rust on Linux or macOS, build both with the same toolchain and use an SDK path without spaces:

```sh
RUSTFLAGS="-Lnative=$sdk/lib -Clink-arg=-Wl,-rpath,$sdk/lib" \
  cargo bench --locked --manifest-path bitfront-c/Cargo.toml --bench overhead
```

The benchmark checks equal scores, then times global `bitfront_score` with default settings and direct `bitfront::distance` on the same preallocated DNA pairs. It alternates order over nine rounds and reports median nanoseconds per call. Small differences on long inputs can be timing noise. This measures the C ABI and shared call, not a particular language runtime's marshalling.
