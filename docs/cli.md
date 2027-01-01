# Command-line alignment and search

## Installation

Install with `cargo install bitfront` (Rust 1.91.1 or newer), or download a binary and `SHA256SUMS` from [GitHub Releases](https://github.com/tmokveld/bitfront/releases/latest). The binaries are not archives.

| Platform | File |
|---|---|
| macOS, Apple silicon | `bitfront-aarch64-apple-darwin` |
| Linux, ARM64 with glibc | `bitfront-aarch64-unknown-linux-gnu` |
| Linux, x86-64 with glibc | `bitfront-x86_64-unknown-linux-gnu` |
| Linux, x86-64 with glibc and AVX2 | `bitfront-x86_64-v3-unknown-linux-gnu` |
| Windows, x86-64 | `bitfront-x86_64-pc-windows-msvc.exe` |
| Windows, x86-64 with AVX2 | `bitfront-x86_64-v3-pc-windows-msvc.exe` |

The `x86_64-v3` files are faster for local and affine alignment. They need AVX2, FMA and BMI2, found in most Intel processors since 2013 and AMD processors since 2015, and crash on older ones. Both give the same scores. If unsure, use the plain `x86_64` file.

On macOS or Linux, compare the output of `shasum -a 256 FILE` or `sha256sum FILE` with the matching entry in `SHA256SUMS`. Then run `install -m 755 FILE ~/.local/bin/bitfront` if `~/.local/bin` exists and is on your `PATH`. On Windows, use `Get-FileHash FILE -Algorithm SHA256` in PowerShell, then rename the download to `bitfront.exe` and put it on your `PATH`. Check the installation with `bitfront --version`.

From a source checkout, use `cargo install --locked --path .` in the repository root or run `cargo run --release --locked --` in place of `bitfront`. Cargo builds for the oldest x86-64 processors by default. For a build tuned to your own machine, set `RUSTFLAGS="-C target-cpu=native"` before `cargo install`. The same setting speeds up programs that use the Rust library. For its API, see [Searching records in Rust](search.md).

## Formats and command discovery

`bitfront --help` lists common tasks. Use `bitfront search --help`, `bitfront align --help` or `bitfront distance --help` for examples and options specific to each command.

Use `--input-format` for record decoding and `--output-format` for result encoding. When migrating a script that uses `--format`, replace it with `--input-format` on `search`, `grep` and `filter`, or `--output-format` on `align` and `distance`. For example, `bitfront search -p log --input-format text --output-format jsonl app.log` reads plain text and emits JSON Lines. `agrep` always reads and writes text lines.

`bitfront schema` prints a JSON description of the installed CLI. `bitfront schema search` restricts `commands` to the `search` entry. `bitfront schema graph` lists the nested graph actions in `commands.graph.commands`. Use `bitfront schema graph align` for just one action. All forms include `schema_version` (currently `1`), the executable's `name` and `version`, `exit_codes` and root `options`. Options marked `global` also apply to each subcommand.

Each command describes its `options` by canonical spelling, ordered `positionals`, `conflicts` and argument `groups`. An argument's `arity` is `[minimum, maximum]` values per occurrence (`null` maximum means unbounded). `kind`, `choices`, `required`, `repeatable`, `aliases`, `default` and `help` describe how to build the command. Value defaults are strings, flag defaults are booleans. In `bitfront schema consensus`, `requires_value` maps a prerequisite option to its required value. A weight's default applies only with `--method weighted`. Check `help` for conditional rules such as which formats apply to batches. The schema describes arguments, not result rows.

## Aligning two strings

Pass the query first and the target second. Both are literal, case-sensitive strings, not file names. Bitfront compares UTF-8 bytes, with no case folding, reverse complement or ambiguity matching. Use `--` before strings that start with `-`.

```sh
bitfront align --mode infix ACGTAC TTACGATACGG
```

```text
score=1  query=0..6  target=2..9  cigar=3=1D3=

query   ACG-TAC
        ||| |||
target  ACGATAC
```

Ranges are zero-based and end-exclusive in the original inputs. `|` marks a match, `.` a substitution and `-` a gap. Free flanks are omitted. The extended CIGAR uses `=`, `X`, `I` (query only) and `D` (target only).

Pretty output highlights matches in green, substitutions in yellow, query-only bytes in red and target-only bytes in cyan. `--color auto` (default) uses color only on a terminal without `NO_COLOR`. Override with `--color always` or `--color never`. Other output formats never include color codes.

`bitfront distance QUERY TARGET` prints one number without computing a path. `bitfront align --score-only` and `--output-format score` do the same. For a path, `align --output-format` accepts `pretty` (default), `cigar`, `tsv` or `json`. TSV includes a header. TSV and JSON share the fields `score`, `query_start`, `query_end`, `target_start`, `target_end` and `cigar`. An empty path has an empty CIGAR.

### Modes and scoring

- `--mode global` (default) compares both full strings. `prefix`, `suffix` and `infix` compare the full query with the start, end or any substring of the target. The score is the minimum cost, by default one per edit. `-k N` or `--max-cost N` sets an inclusive maximum.
- `--mode local` compares two substrings. The score is **maximum similarity**, even with `distance`. Defaults are +2 per match, −1 per mismatch and −2 per gap byte. `--match N` sets the reward. Use `--min-score N` for an inclusive minimum. With no shared bytes, the best score is zero.
- `--affine M,O,E` sets the mismatch penalty to `M` and the cost of a gap of length `n` to `O + n * E`. `--two-piece M,O1,E1,O2,E2` takes the cheaper of the two costs for each whole gap. Only opening penalties may be zero. Both options also work in local mode.
- For affine overlaps, use `--free-ends QPRE,QPOST,TPRE,TPOST` **instead of** `--mode`. These are the maximum free prefix and suffix lengths in each string. See [overlap alignment](../README.md#aligning-an-overlap).

```sh
bitfront distance --affine 2,3,1 ACGTAC ACGATAC              # 4
bitfront align --mode local --min-score 14 GATTACA TTGATTACAGG
bitfront align --affine 2,3,1 --free-ends 2,0,0,2 TTACGT ACGTAA
bitfront align --two-piece 4,1,3,4,1 --output-format json ABC AXYZBC
```

For two literal strings, a cutoff miss writes nothing and exits with status 1. The default output is unchanged. To add [path statistics](#path-statistics) to a result, use `align --output-format tsv --stats` or `align --output-format json --stats`. Neither pairwise command prints a search histogram.

## Aligning batches

Choose one input option with `align` (paths) or `distance` (scores). Use the same [modes and scoring](#modes-and-scoring) as for two strings. The default is global Levenshtein distance. For example, to align two FASTA files record by record:

```sh
printf '>q1\nACGT\n>q2\nTTA\n' > queries.fa
printf '>t1\nACCT\n>t2\nGGA\n' > targets.fa
bitfront align --pairs queries.fa targets.fa -k 1
```

```text
pair_index	query_id	target_id	query_length	target_length	status	score	query_start	query_end	target_start	target_end	cigar
0	q1	t1	4	4	ok	1	0	4	0	4	2=1X1=
1	q2	t2	3	3	miss	.	.	.	.	.	.
```

To compare every read with one reference, run this from the repository root using the [example reads](../examples/globin-reads.fq):

```sh
printf '>HbA\nCCATGGTGCATCTGACTCCTGAGGAGAAGTCTGG\n' > reference.fa
bitfront align --reference reference.fa examples/globin-reads.fq \
    --mode infix --output-format jsonl --stats -j 4
bitfront align --reference reference.fa examples/globin-reads.fq \
    --mode infix --output-format paf > reads.paf
```

Or pipe raw pairs to `distance`:

```sh
printf 'ACGT\tACGT\nq\tA\tt\tT\n' | bitfront distance --pairs-tsv - -k 0 --output-format jsonl
```

```jsonl
{"pair_index":0,"query_id":"query0","target_id":"target0","query_length":4,"target_length":4,"status":"ok","score":0}
{"pair_index":1,"query_id":"q","target_id":"t","query_length":1,"target_length":1,"status":"miss","score":null}
```

### Pairing rules

- `--pairs QUERIES TARGETS` pairs records in file order, regardless of name. Both files must have the same record count; two empty files are valid. When feeding two pipes, open the query pipe first, then the target pipe. Write each complete query record before its target. For FASTA, a record ends at the next header or EOF.
- `--reference REF QUERIES...` requires **exactly one** target record in `REF`. Bitfront loads it once, then reads one or more query files in argument order. It does not index the reference.
- `--reference-string TARGET QUERIES...` reuses the literal UTF-8 bytes of `TARGET` for every query. The target ID is `1`, as for a single text record. No file detection or line splitting applies to the literal. Use `--reference-string=-word` for a leading hyphen. A literal `-` is data, so stdin remains available for queries.
- `--pairs-tsv FILE...` reads one pair per line from one or more files. Use either two fields (`query`, `target`) or four (`query_id`, `query`, `target_id`, `target`), separated by literal tabs. Both layouts can appear in one file. There is no header, comment syntax, quoting, trimming or escape decoding. Sequences can be empty: a single tab represents two empty sequences. A blank line or any other field count is an error. Each absent or empty ID becomes `queryN` or `targetN`, where `N` is the zero-based pair index across all files.

Use `-` once for stdin, including in place of a reference. Bitfront detects gzip by its signature, including on stdin, and accepts concatenated gzip members. LF and CRLF terminate lines. A final line need not end in LF.

For `--pairs`, `--reference` and `--reference-string`, `--input-format auto` (default) examines each decompressed file separately: a first byte of `>` selects FASTA, `@` selects FASTQ, otherwise each text line is one record. Override detection for **all** files with `--input-format fasta`, `fastq` or `text`. For instance, use `text` if the first sequence starts with `@`. Text IDs are one-based line numbers, restarting in each file. FASTA and FASTQ require a nonempty ID: the first token after the marker, delimited by ASCII whitespace. Wrapped sequences are joined. FASTQ qualities must span at least one line and match the sequence length in bytes; they do not affect alignment.

All batch modes compare **literal bytes**. Input files can contain non-UTF-8 bytes and NUL in sequences. The file format still reserves its delimiters, such as tab and line endings for TSV. There is no case folding, reverse complement, IUPAC matching or special treatment of `N`. IDs must be UTF-8; invalid IDs are errors, not lossy replacements. Duplicate names are allowed, including generated names that coincide with supplied ones. No file name prefix is added. Use `pair_index` to identify each input pair.

### TSV and JSON Lines

The default batch format (`--output-format tsv`) has one header, even for empty input. `--output-format jsonl` produces one JSON object per line, without a header. Both emit one row for every pair in input order, including every cutoff miss. The fields, in order, are:

| Fields | Meaning |
| --- | --- |
| `pair_index`, `query_id`, `target_id` | Zero-based index across files, then the two record names. |
| `query_length`, `target_length` | Original sequence lengths in bytes. |
| `status`, `score` | `ok` with a numeric score, or `miss` with a missing score. |
| `query_start`, `query_end`, `target_start`, `target_end`, `cigar` | Paths only: zero-based, half-open byte ranges and extended CIGAR. |
| [Statistics](#path-statistics) | Only when requested with `--stats`. |
| `query`, `target` | Only with `--include-sequences`: both full input sequences, including on misses. |

`distance` and `align --score-only` omit path fields and never compute a path. On a miss, the score, path and statistics are missing: `.` in TSV and `null` in JSON. A literal `.` in an ID or sequence field is data. A successful empty path has numeric endpoints and an empty CIGAR (an empty TSV field or `""` in JSON), not a missing value. Keep trailing tabs when parsing TSV.

TSV escapes ASCII control bytes (including tab, CR, LF and DEL) and backslashes in IDs and sequences as `\xHH`, with two lowercase hexadecimal digits. Other bytes pass through unchanged. JSON uses JSON string escaping, including `\"`, `\\` and `\uHHHH` for controls. Diagnostics go to stderr.

`--include-sequences` works with all batch inputs in TSV or JSONL, not with two positional strings or PAF. It returns the bytes compared, preserving case and clipped flanks but omitting headers, wrapping and qualities. An empty sequence is an empty string. In JSONL, a non-UTF-8 sequence becomes `null` with a lowercase hexadecimal sibling, for example `"query":null,"query_hex":"ff00"`. Each side is encoded independently. With either reference option, `query` is the input record and `target` is the shared reference. The reference is repeated on every row, so leave the flag off when you only need scores or coordinates.

For example, to list distinct UTF-8 words one or two edits from `color` in sorted order, use `jq` to select the original query strings:

```sh
bitfront distance --input-format text --reference-string color words.txt -k 2 \
  --output-format jsonl --include-sequences |
  jq -nc '[inputs | select(.status == "ok" and .score > 0) | .query] | unique'
```

### Path statistics

`align --stats` appends these fields in order to structured path output: TSV or JSON for two strings, TSV or JSONL for batches.

| Fields | Meaning |
| --- | --- |
| `matches`, `mismatches`, `insertions`, `deletions` | Byte counts for `=`, `X`, `I` (query only) and `D` (target only). |
| `edits`, `aligned_columns` | `mismatches + insertions + deletions`, then `matches + edits`. |
| `gap_opens`, `insertion_runs`, `deletion_runs` | Total contiguous gaps, then the counts by direction. An insertion immediately followed by a deletion opens two gaps. |
| `identity`, `query_coverage`, `target_coverage` | Matches divided by aligned columns, then each aligned span divided by its original sequence length. |

Fractions range from 0 to 1. A zero denominator gives `.` or `null`, so an empty path has undefined identity but zero coverage of a nonempty input. Clipped flanks count toward original lengths only. `edits` describes the reported path, not the affine cost or local similarity. If several optima tie, the chosen spans, path and statistics can differ.

### PAF

`align --output-format paf` accepts batch input and writes headerless [Pairwise mApping Format](https://github.com/lh3/miniasm/blob/master/PAF.md). PAF exchanges the exact alignments of the supplied pairs; Bitfront does not find candidate mappings or estimate confidence.

The 12 tab-separated fields are query name, length, start, end, strand (`+`), target name, length, start, end, matching bytes, aligned columns including gaps, and mapping quality (`255`, unavailable). Coordinates are zero-based and end-exclusive on the original sequences. To keep names single printable ASCII tokens, Bitfront percent-encodes UTF-8 bytes outside `!` through `~`, and also `%` and `*`, as `%HH`. Missing and invalid IDs follow the same input rules as TSV and JSONL.

[Optional tags](https://github.com/lh3/minimap2/blob/master/minimap2.1#L794-L817) include `cg:Z:` with the extended CIGAR (query insertions are `I`, deletions relative to the target are `D`) and `NM:i:` with the edit count, not the score. `NM` is omitted above 4,294,967,295 edits, the largest nonnegative value portable to [BAM integer tags](https://samtools.github.io/hts-specs/SAMv1.pdf). `pi:Z:` carries the decimal pair index as a string so it can exceed that range.

PAF omits cutoff misses and paths with no aligned byte pair, including empty paths, pure gaps and opposing gaps without matches or mismatches. Use TSV or JSONL when every input needs a row.

### Batching, ordering and errors

`-j N` or `--threads N` selects the worker count (default: available CPUs). With `-j 1`, alignment is serial. Bitfront reads one chunk, computes independent pairs, then writes and flushes the results in input order before processing more. A slow output consumer therefore slows input. To see a result as soon as each pair is ready, use `--batch-size 1`.

```sh
bitfront distance --pairs queries.fa targets.fa -j 2 --batch-size 256 --batch-bytes 524288
```

Both limits must be positive. A chunk ends at `--batch-size` pairs (default 1,024), when decoded record and ID buffers reach `--batch-bytes` (default 1,048,576), or at a file boundary. The byte target includes retained buffer capacities and raw TSV lines. It is checked **after** reading a whole pair, so one unusually large pair can exceed it. This is not a process memory cap. Allow separately for the shared reference, parser and output buffers, per-pair metadata, retained worker scratch space and, for paths, the chunk's edit runs.

Invalid scoring options fail even on an empty stream. A bad record, unequal counts, input failure or computation error stops the batch with status 2. Diagnostics for individual failures identify the zero-based pair index. For example, a free-end limit larger than a particular input length fails at that pair. Completed earlier rows are flushed, including the valid prefix of the current chunk; no later results are emitted. Output failures can leave a partial row. A completed stream exits 0 even if it was empty or every pair missed.

## Estimating a template

```sh
printf 'AA\nAB\nBC\nCC\n' | bitfront estimate --output-format json
# {"reads":4,"sequence":"AC"}
```

`bitfront estimate [FILE]` infers one byte string from ordered copies.
It builds a temporary graph and returns the [draft](graph.md#estimate-a-template)
before final projection. The result can be absent from every read
and every complete graph path. It carries no support or confidence
score. Repeats and errors shared by several reads can mislead it.
Use `consensus` for a walk, alignment rows, paths or a saved graph.

Input defaults to stdin, with the same record formats, gzip detection
and `--affine M,O,E` construction prices as `consensus`. M is the mismatch
cost and a gap of length n costs O + n times E. The default is `2,5,1`.
Both commands accept `--order input` (default) or `--order diverse`
for [graph construction](graph.md#choose-a-batch-order).
Use `--input-format text` for literal lines starting with `>` or `@`.
A line cannot carry a literal LF. End lines with CRLF to preserve a
preceding CR. Gzip the input if the first bytes resemble a gzip header.

The default output is FASTA with ID `estimate`. A leading `>` or any CR or
LF in the result requires `--output-format json`. JSON gives the number
of reads and a UTF-8 `sequence`. For invalid UTF-8, `sequence` is null
and `sequence_hex` holds the bytes. No walk or side-file options apply.

Supply 1 to 512 reads, up to 18,432 bytes per read and 131,072 total
sequence bytes. Empty records and duplicates count. The decoded file,
including headers, separators and quality, must fit in 4 MiB.
[Graph and draft limits](graph.md#work-and-limits) apply. A failed
estimate exits with status 2.

Use `bitfront estimate -j 4 reads.txt` or
`bitfront consensus -j 4 --method robust reads.txt` to fit observations
with up to four workers. Both default to one and use at most eight.
Workers require extra temporary memory. Starting them can slow small
jobs. If you run several commands concurrently, start with one worker per
command to avoid competing for CPU time. `-j` has no effect on graph
construction or other consensus methods.

## Building a consensus

`bitfront consensus` reads one file in order. Omit it or use `-` for
stdin. Use [record formats](#formats-and-command-discovery) including
gzip. An empty file is an error. An empty record is a valid read.
By default the first read seeds the graph. Each later read aligns globally with
`--affine M,O,E` (default `2,5,1`) and updates the graph once. The read
order can affect the outcome. `-j` has no effect on additions. FASTQ
quality lengths are checked but quality values do not affect scoring.
With `--error-format json`, a failed read or input-order addition
reports `file` and zero-based `read_index`. Errors after collecting
a batch apply to the file.

```sh
printf 'AAC\nABCC\nCABC\n' | bitfront consensus --order diverse --affine 2,2,1 --method robust
```

`--order diverse` collects a batch with the same read and decoded
input limits as `estimate`. It seeds the graph at the lower median
length and adds the most distant reads first. An outlier can steer the
graph away from the intended sequence. Read IDs, MSA rows and paths
stay in input order. You can choose `--affine` and `--method` separately.

Use `--method` to change only the final [selection](graph.md#choose-a-consensus).
The default `incoming` prefers the largest incoming count at each
destination, then the greater accumulated prefix support and smaller
predecessor ID. `heaviest_path` maximizes total edge support, which can
favor long insertions. `weighted` maximizes the sum of edge count times
`--edge-weight` (default 1) plus destination byte support times
`--node-weight` (default 0). These signed 64-bit settings and
`--min-edge-support` (unsigned pointer-sized integer, default 0) require `--method weighted`.
Both endpoint edges count and must pass the minimum. The sink adds no
node term. Equal additive totals prefer smaller predecessor IDs backwards
from the sink. An overflowing signed 128-bit score or no qualifying walk
is an error. JSON always reports the original counts. Use Rust or Python
for custom functions.

For noisy observations of a single word, `--method robust` uses the
original read paths to estimate the word and select a supported walk.
The estimate can be wrong when several reads share the same error.
The method takes no scoring options. It accepts up to 512 reads and
131,072 input bytes, with [other limits on lengths and graph size](graph.md#work-and-limits).
A refused selection fails before any side files are published.

```sh
printf 'AAA\nAA\nAAAA\n' | bitfront consensus --method robust  # AAA
printf 'A\nA\nA\nBCD\nBCD\n' | bitfront consensus --method heaviest_path  # BCD
printf 'A\nA\nA\nBCD\nBCD\n' | bitfront consensus --method weighted --min-edge-support 3  # A
```

From the repository root, with a binary built from this checkout on `PATH`,
try the shared files.

```sh
out=$(mktemp -d)
bitfront consensus tests/fixtures/graph/reads.fq --msa-out "$out/msa.fa" \
  --paths-out "$out/paths.jsonl" --graph-out "$out/reads.bfg" > "$out/consensus.fa"
bitfront graph align "$out/reads.bfg" tests/fixtures/graph/frozen.fa -j 4
bitfront consensus tests/fixtures/graph/reads.fq --output-format json
```

The default stdout is FASTA with ID `consensus`. The last command prints

```json
{"reads":3,"columns":3,"sequence":"AC","walk":[1,2],"edge_support":[3,2,3],"total_support":8}
```

`walk` contains stable byte IDs. `edge_support` includes both endpoint
transitions. These are traversal counts with no confidence calibration.
See [the selection rule](graph.md#grow-the-graph). Non-UTF-8 data give
`sequence: null` with an additional lowercase `sequence_hex` string.

| Side file | Contents |
| --- | --- |
| `--msa-out FILE` | Aligned FASTA, one row per input, with `>index:id` headers and `-` gaps. Indexing starts at zero. Header IDs use TSV escaping. The example gives `A-C`, `AGC` and `A-C`. |
| `--msa-out FILE --msa-format jsonl` | One object per read with `read_index`, `read_id` and `row`. Each cell is a byte value or `null` for a gap. A dash is 45. |
| `--paths-out FILE` | JSON Lines with `read_index`, `read_id` and `path`. This is the stored path of the added read, including inserted bytes. For the second read, the old alignment walked `[1,2]` and the new read follows `[1,3,2]`. |
| `--graph-out FILE` | A [frozen target](graph-formats.md#bfg-snapshot-version-1) by default. Use `--graph-format gfa` for a representable graph with one named path per input index. |

Keep the MSA and paths to retain the individual reads. A frozen target
has no POA votes or column order. The graph holds the stored paths in
memory. The writer streams MSA cells from the graph. A literal dash in
aligned FASTA is ambiguous, so use JSONL for those rows. For any FASTA
output, a leading `>` in a sequence or a CR or LF byte requires structured
output as well.

Choose distinct **new** side files in existing directories. `-` is reserved
for stdin. Files are staged on each destination filesystem and flushed
before the final names appear. Parse and encoding failures discard staged
data. A closed stdout pipe also stops the command before publication.
Each final name is created with a hard link, so the filesystem must
support them. A concurrent creator cannot be overwritten. Publishing
several names is not atomic as a group. A crash or a race during this
last step can leave a subset of complete files. Shell redirection of
stdout is separate and may truncate a file before Bitfront starts.

## Aligning against a fixed graph

Use `graph score` to skip traceback, `graph align` for placements,
`graph support` for counts across all reads and
`graph convert` to save a graph in a different format. If your binary lacks
these commands, build this checkout as described under [installation](#installation).
Run this example at the repository root in a shell with `bitfront` on `PATH`.

```sh
ref=tests/fixtures/graph/branch.gfa
queries=tests/fixtures/graph/queries.fa
bitfront graph score "$ref" "$queries" --mode infix -k 0 -j 4
bitfront graph align "$ref" "$queries" --mode infix -k 0 --output-format gaf -j 4
bitfront graph align "$ref" "$queries" --mode local --min-score 6 --output-format jsonl
bitfront graph convert "$ref" --output-format snapshot |
  bitfront graph align - "$queries" --mode infix -k 0
```

The first two queries match `ACT` and `AGT` through different segments.
The last one, `ZZZ`, misses the zero cost limit. GAF emits only the two hits.

```text
same	3	0	3	+	>left>c>right	7	2	5	3	3	255	cg:Z:3=	NM:i:0
same	3	0	3	+	>left>g>right	7	2	5	3	3	255	cg:Z:3=	NM:i:0
```

The graph is prepared once. Supply a [forward GFA1 or BFG snapshot](graph-formats.md).
`--graph-format auto` treats an initial byte `0x89` as a snapshot. Force
`gfa` or `snapshot` to override it. `graph convert` requires
`--output-format gfa` or `--output-format snapshot`. Redirect the binary
stream to a new file or pipe it to another command. A snapshot preserves
sparse IDs, segment metadata and all native bytes and edges. It cannot
resume a progressive alignment.

Give one or more query files after the graph, with `--input-format auto`
(default per file), `fasta`, `fastq` or `text`. Use `-` once, for the graph
or queries. All inputs accept gzip, including concatenated members on stdin.
The graph must reach EOF before queries begin. Comparisons use literal
bytes in the selected orientation. FASTQ quality lengths are checked and scores ignore
quality values.

- `--mode global` (default), `prefix` and `infix` align the whole query
  against a complete graph path, its prefix or an internal interval.
- `--free-ends QPRE,QPOST,GPRE,GPOST` selects overlap. `--mode overlap`
  is optional with these four allowances. Bound the free query and graph
  flanks in bytes. Each query allowance must fit every query.
  See [graph objectives](graph.md) for the anchor conditions.
- These four objectives minimize cost. Default penalties are `--affine 2,5,1`.
  Set an inclusive maximum with `-k N` or `--max-cost N`.
- `--mode local` maximizes similarity over query and path intervals.
  Defaults are `--match 2 --affine 1,0,2`. Use `--min-score N` for
  an inclusive minimum. Zero is a successful similarity.
- All five take `--affine M,O,E` or `--two-piece M,O1,E1,O2,E2`.
  Each mismatch costs `M`. A gap of length `n` costs `O + n * E`,
  taking the cheaper price for that entire gap with two lines. Only
  opening penalties may be zero.

### Choose a query strand

Omitting `--strand` keeps forward byte comparison and, unless you request
extra fields, the original output columns. An explicit `--strand forward` accepts the same bytes and adds
a `strand` field immediately after `score` in TSV and JSONL. The same
field appears for `--strand reverse` and `--strand both`, for scores
as well as paths. A hit has `+` or `-` for the actual winner. A miss
has `.` in TSV or `null` in JSON.

```sh
printf '>minus\nGTCC\n' |
  bitfront graph align tests/fixtures/graph/branch.gfa - \
    --mode infix --strand both -k 0 --output-format gaf
bitfront graph score tests/fixtures/graph/reads.bfg tests/fixtures/graph/strands.fa \
  --mode local --min-score 4 --strand both --output-format jsonl
printf '>clipped\nGTCCAA\n' |
  bitfront graph align tests/fixtures/graph/ggac.gfa - \
    --strand reverse --free-ends 0,2,0,0 -k 0
```

`reverse` uses the reverse complement of the original query. `both`
minimizes cost or maximizes local similarity. Forward wins equal scores
even across different paths. Either option requires DNA IUPAC letters
in the whole query, excluding U. Complementation preserves case. Even
in FASTA and FASTQ, `N` matches only `N`. The graph stays forward.
Query allowances and output coordinates always refer to the original
read. Replay a `-` hit against the reverse complement of the reported
query slice. A strand gives no confidence estimate. See the
[worked GAF row](graph-formats.md#gaf-placements).

### Graph output and errors

`--output-format tsv` (default, with header) and `jsonl` preserve one row
per query in input order. `query_index` starts at zero across files.
`query_id` is the first UTF-8 header token or the one-based text line
number within that file. Duplicates keep their indices. TSV escapes ASCII
controls and backslash as `\xhh`. `query_length` counts bytes. `objective`
names the mode, `status` is `ok` or `miss` and `score` is cost or similarity.

`graph align` adds `query_start` and `query_end` (half-open byte range),
`start_cut` and `end_cut` (stable IDs), `walk` (a JSON array of charged
IDs even in TSV) and `cigar` (extended, query insertions use `I`).
A cut identifies the preceding vertex, with 0 for the source. Subtracting
IDs does not give a length. Misses have `.` in TSV or `null` in JSON
for score and path fields. An empty walk is `[]` and can have insertions.
An empty script has an empty CIGAR. `--output-format gaf` requires
`graph align`. It omits misses and alignments without a paired column.
See [GAF placements](graph-formats.md#gaf-placements) for coordinate,
escaping and edit count rules.

Use `-j N` for independent query workers. The default uses available
parallelism. `-j 1` runs serially. Small jobs can use fewer workers.
The caller reads whole records until `--batch-size` (1,024) or
`--batch-bytes` (1,048,576) is reached. The byte target counts each record's
allocated storage, including reused ID, sequence, raw input and range
buffers. The last record can exceed it. Use `--batch-size 1` for the
least read-ahead on a pipe.

A short read can produce a long walk when most graph bytes are deleted.
`graph align` drains [bounded groups of placements](graph.md#predict-pending-walk-storage)
within the input batch. With 8,192 graph bytes on a 64-bit host, expect
at most 32 pending paths at `-j 1` or 128 at `-j 4`. With `--strand both`,
each active worker can also hold a second path while comparing the two.
The graph, input buffers, worker scratch and buffered output also need
memory. Choose `graph score` to avoid walks and edit runs altogether.

The CLI writes rows in order and flushes before reading the next input
batch. A late malformed record leaves the valid prefix available.
An earlier query or output error takes precedence. With
`--error-format json`, query failures include `file` and `query_index`.
An invalid DNA byte has code `invalid_data` and includes the original
zero-based `query_offset` and numeric `byte`. A failed flush can report
an output error without a query index.
Malformed graph diagnostics include `file` and, when available, `line`
and `field` or `section` and `record`. A complete all-miss batch succeeds.

### Compare strands or walks

These options add fields in TSV and JSONL, including the winning
`strand` even when you omit `--strand` (forward). GAF cannot carry
these fields. Combining either option with GAF is an error.

```sh
ref=tests/fixtures/graph/branch.gfa
reads=tests/fixtures/graph/evidence.fa
bitfront graph score "$ref" "$reads" --mode infix --strand both --strand-evidence
bitfront graph align "$ref" "$reads" --mode infix --strand both -k 0 \
  --alternative --strand-evidence --output-format jsonl
```

* Use **`--strand-evidence`** on `score` or `align` for the two orientation
  outcomes. This records the existing comparison. A score needs no
  traceback. Each of `forward_status` and `reverse_status` is `hit`,
  `miss` (outside the bound), or `not_requested`. Only a hit has a
  `forward_score` or `reverse_score`. With both strands and a winner,
  `strand_tied` is true for equal scores and false otherwise, including
  one miss. With two hits, `strand_margin` is the extra cost or lost local
  similarity. For example, `GTCC` wins in reverse by 4. At `-k 0` it still
  wins outright, but the margin is unknown.
* Use **`--alternative`** on `align` for an additional exact search over
  [different walks](graph.md#is-there-an-equally-good-way-through-the-graph)
  on every requested strand. `alternative_status` is `no_hit` without
  a primary, `miss` without another qualifying walk under the bound,
  `absent` without another legal walk on an unbounded search, or `hit`.
  A hit adds the same score, strand, query range, cuts, walk and CIGAR
  fields prefixed with `alternative_`. Read `walk_tied` whenever there
  is a primary and `walk_margin` only with two hits. A walk tie can
  occur on the same strand. Equal ID lists count as one walk even if
  edits, cuts or orientation differ.

Unavailable comparisons, scores and witnesses use `.` in TSV and `null`
in JSONL. No margin estimates a mapping probability. The two-witness
window budgets half as many IDs per path, with space for at least one
read. A very long pair of paths can still make progress.

### Count reads on the fixed graph

```sh
bitfront graph support tests/fixtures/graph/branch.gfa tests/fixtures/graph/evidence.fa \
  --mode infix --strand both -k 0 --filter exclude-strand-ties --output-format jsonl
```

`graph support` uses the same inputs, scoring, strand and batch settings.
It writes a complete report after reading all queries. An input or
alignment error produces no partial counts. Choose a `--filter`.

| Filter | Counted paired hits | Additional work |
| --- | --- | --- |
| `canonical` (default) | All winners, including ties | Count one placement per read |
| `exclude-strand-ties` | One winning orientation | Record both scores or misses, requires `--strand both` |
| `exclude-walk-ties` | One winning walk across requested orientations | Find a different walk |
| `exclude-ties` | Both requirements above | Both comparisons, requires `--strand both` |

Canonical tie-breaking can favor forward and specific IDs. In the
example, canonical counts include three reads with 11 visits and eight
traversals. Removing the tied `ACT` leaves two reads, eight visits and
six traversals. Both runs have one miss.

The first row has `type=summary`, `strand_policy`, `filter` and totals.
`reads` is the sum of `misses`, `unpaired` (hits without a paired column),
`excluded` and `accepted`. A paired read tied both ways contributes one
exclusion. Diagnostics `strand_ties` and `walk_ties` include unpaired hits
and are available only for ties tested by the filter. `visits` counts
charged vertices, `traversals` the edges between consecutive visits.

Rows with `type=vertex` give each stable byte `id` and its `matches`,
`mismatches` and `deletions`. Rows with `type=edge` give `from`, `to` and
`traversals`. Both groups include zeros in ascending ID or ID-pair order.
An insertion skips no edge. A deletion visits a vertex without observing
a base. See the [counting rules](graph.md#count-support-on-a-fixed-graph).
TSV fills unrelated columns with `.`. JSONL omits unrelated fields and
uses `null` for unavailable diagnostics.

## Choosing a search command

The [worked examples](examples.md) include input files and expected output for the four record-search commands.

```sh
# Write the best forward match per record as TSV.
bitfront search -p ACGTAC -k 1 --best --no-rc reference.fa

# Inspect matches with eight flanking bases and save both hits and matching records.
bitfront grep -f patterns.fa -k 2 -C 8 --matches hits.tsv -o selected.fq reads.fq.gz

# Keep records that match none of the patterns, including their quality lines.
bitfront filter -l patterns.txt -k 1 -v -o remaining.fq reads.fq.gz

# Search plain text, ignoring ASCII case.
printf 'alignment\nassignment\n' | bitfront agrep aligment 1 -i
```

`search` writes one TSV row per hit to stdout. `grep` shows hits in context on stderr. `filter` copies selected records to stdout. `agrep PATTERN K` filters plain text lines, even if they start with `>` or `@`.

## Patterns and input files

For `search`, `grep` and `filter`, choose one pattern source:

| Option | Pattern source |
| --- | --- |
| `-p PATTERN` | An inline pattern. Repeat `-p` for more than one. |
| `-f FILE` | Named patterns in FASTA format. |
| `-l FILE` | One pattern per line. |

`-k` sets the inclusive edit limit (default `0` for exact matches). It must be smaller than every pattern's byte length so an empty substring cannot qualify.

Pass one or more input files, or omit the input or use `-` for stdin. If you use stdin for patterns, supply the records in a file. Bitfront detects gzip by its signature. A leading `>` selects FASTA, `@` selects FASTQ and other input is searched line by line. Use `--input-format text` to override detection. Bitfront joins wrapped FASTA and FASTQ lines. Matches never cross records or text lines.

## Matching rules

FASTA and FASTQ searches ignore ASCII case and check both strands. Use `--no-rc` to search forward only. Bitfront searches self-reverse-complementary patterns once.

- `-a iupac` (default) matches codes whose base sets overlap on either side. `R` matches `A` or `G`, `N` matches any base and `U` matches `T`. `--max-n-frac` limits the fraction of `N` bases in the matched target span (default `0.2`, use `1` to allow any fraction).
- `-a dna` requires ACGT patterns and compares bases literally.
- `-a literal` compares bytes literally, including `N`, without the fraction filter.

Text searches always compare bytes literally, run forward and are case-sensitive unless you pass `-i`.

### Selecting hits

| Option | Hits per pattern and record |
| --- | --- |
| Default | Rightmost end of each local minimum in edit distance, separately for each strand. |
| `--best` | One lowest-cost hit. Ties favor the forward strand, then the earliest end. |
| `--all` | Every qualifying end, including overlaps. |
| `--all-alignments` | Distinct paths within the cutoff. The number of rows can grow exponentially. |

`--overhang COST` allows the pattern to extend past either record edge. Each side adds `floor(COST × clipped bytes)` to the score, independently. For example, clipping three bytes at cost `0.5` adds one edit. `COST` must be between `0` and `1`. `--max-overhang N` limits clipping per side. At least one pattern and one target byte must remain. Right clips count as successive ends for `--all` and minimum selection, even though their reported target end is the record length.

## Counts, summaries and previews

```sh
bitfront search -p PATTERN -k 1 --count hits input.txt
bitfront search -p PATTERN -k 1 --count records input.txt
bitfront search -p PATTERN -k 1 --summary --output-format json input.txt
bitfront search -p PATTERN -k 1 --limit 5 --output-format jsonl input.txt
```

`--count hits` counts the rows an unlimited search would report with the same [hit selection](#selecting-hits). `--count records` counts each matching input record once, even if several patterns, strands or paths match. Repeated record IDs still count separately. Both print one decimal integer. Use `--output-format json` for a single object with the key `hits` or `matched_records`, respectively.

`--count hits-per-record` streams one row for each text line, FASTA record or FASTQ read, in input order. It counts selected hits across all patterns and strands, including a zero for a record with no hits. Duplicate IDs remain separate. The default TSV header is `text_id` followed by `hits`. JSONL uses a string ID and an integer count. IDs follow the [hit field rules](#hit-fields), including file prefixes for multiple inputs.

```sh
printf 'aaaa\nx\naa\n' | bitfront search --input-format text -p aa --all \
  --count hits-per-record --output-format jsonl
```

```jsonl
{"text_id":"1","hits":3}
{"text_id":"2","hits":0}
{"text_id":"3","hits":1}
```

`--summary` prints `records` (including misses), `matched_records`, `hits` and `hits_by_cost` as labeled lines. With `--output-format json` it prints one object. For example, searching the lines `PATTERN`, `PATXERN` and `other` for `PATTERN` with `-k 1 --summary --output-format json` gives:

```json
{"records":3,"matched_records":2,"hits":2,"hits_by_cost":[1,1]}
```

Index `d` of `hits_by_cost` counts reported hits at cost `d`, from zero through `-k` inclusive. Totals and summaries cover all files and produce no result on an input error. Per-record counts can leave earlier rows on an error. With no hits, counts still report zeros and exit 1; an empty input has no per-record rows. All count modes and summaries omit the stderr histogram and cannot be combined with hit or record output. They request only presence or endpoints; span filtering and alternative enumeration can still require paths.

`--limit N` stops after the first N hits for `search` and `grep`, or N selected records for `filter` and `agrep`. N must be positive. The cap spans input files and excludes headers. The histogram covers only the processed prefix. Later input may not be read or validated. A preview cannot be combined with a count, a summary or simultaneous hit and record output. Use `grep --matches FILE` to save the same hits you inspect.

## Output

`--matches FILE` writes hits in TSV (default) or JSON Lines (`--output-format jsonl`). On `search` the default destination is stdout. On `grep` and `filter` the format applies to `--matches` only. `-o FILE` (or `--output FILE`) copies each selected record once, preserving wrapping and qualities. Use both on `grep`, `search` or `filter` to produce both outputs in one pass. Files must be new. Use `-` for stdout on only one output.

If an input ends without a newline, Bitfront inserts a line ending only when another selected record follows. This keeps records from different files separate without changing the last record.

`-v` selects records that match no pattern, without changing the hits or statistics. With `search` or `grep`, use `-o` to specify where to write those records.

`grep` shows 20 flanking bytes on each side by default. Change this with `-C N`. Terminals show the target and query with green matches, yellow substitutions, red query-only bases and cyan target-only bases. `--color auto` respects `NO_COLOR`; `always` and `never` override detection.

Except for counts and summaries, all four search commands print a hit count by distance to stderr, including zero counts. Use `--no-stats` to suppress it.

### Hit fields

TSV includes a header and the columns below in order. JSON Lines has no header and emits one object per hit with the same keys. `cost` and the four offsets are integers. Identifiers, strand, CIGAR and regions are strings. If a region isn't valid UTF-8, its value is `null` and the object includes `match_region_hex` or `pattern_match_region_hex` with the exact bytes in lowercase hexadecimal.

| Columns | Meaning |
| --- | --- |
| `pat_id`, `text_id` | Pattern and record identifiers. With multiple inputs, the file name prefixes each record ID. |
| `cost`, `strand` | Edit cost and pattern orientation (`+` or `-`). |
| `start`, `end` | Zero-based, end-exclusive coordinates on the forward target. |
| `match_region`, `cigar` | Matched target sequence and extended CIGAR. On reverse hits these follow the pattern by default. Use `--sam` to keep them in forward target order. |
| `pattern_start`, `pattern_end`, `pattern_match_region` | Aligned slice in the original pattern direction. Clipped bytes are omitted from the CIGAR. |

Bitfront escapes ASCII control bytes and backslashes as `\xHH` in TSV fields, context displays and input diagnostics. Copied records retain the original bytes.

## Parallel search and ordering

Use `-j N` or `--threads N` to set the number of search workers (default: available CPUs). Workers split long records into overlapping chunks and search batches of short FASTA and FASTQ records in parallel. Each match is reported once even when it spans a chunk boundary. `-j 1` disables both parallel search and read-ahead.

For long FASTA records, `grep` and `search` can start searching before the entire sequence has been read. They keep enough overlap for alignments and context, even when a minimum spans several windows. To preserve hit order, they buffer output and spill large results to the system temporary directory until the record ends. Copying original records (`-o`), `--limit`, `--best`, `--overhang`, `--all-alignments` and unusually large patterns or flanks use whole records. A preview bounds the number of results, not the size of one record.

Bitfront automatically groups short patterns of the same length (up to 64 bytes) for batch search. You can mix lengths in the same file. Results stay in record and pattern order, with forward hits before reverse hits.

## Exit status

Use global `--error-format json` before or after the command to get a single JSON diagnostic on the last line of stderr for exit 2. The default is `text`. Argument errors have `kind: "usage"` and may include `argument`, `value`, `valid_values`, `suggestion`, `subcommand` or `conflicts_with`. Failures during execution have `kind: "runtime"`. Both include a machine-readable `code` (for example `unknown_argument`, `invalid_value`, `invalid_input`, `invalid_data` or `not_found`) and a `message` for humans. This setting does not change help, version output, context lines, histograms or misses.

- `0`: A literal pairwise result was reported, a pair or graph batch completed (even empty or all misses), a graph was converted, consensus was built, a template was estimated, or at least one record was selected by a search command (with `-v`, at least one record had no match).
- `1`: A literal pairwise cutoff was missed or a search command selected no records.
- `2`: Error. If input parsing fails, output may already contain partial results, including hits from a streamed record. A broken pipe (for example, piping into `head`) is treated as success.

