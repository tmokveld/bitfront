# Command-line alignment and search

## Installation

Install with `cargo install bitfront` (Rust 1.91.1 or newer), or download a binary and `SHA256SUMS` from [GitHub Releases](https://github.com/tmokveld/bitfront/releases/latest). The binaries are not archives.

| Platform | File |
|---|---|
| macOS, Apple silicon | `bitfront-aarch64-apple-darwin` |
| Linux, ARM64 with glibc | `bitfront-aarch64-unknown-linux-gnu` |
| Linux, x86-64 with glibc | `bitfront-x86_64-unknown-linux-gnu` |
| Windows, x86-64 | `bitfront-x86_64-pc-windows-msvc.exe` |

On macOS or Linux, compare the output of `shasum -a 256 FILE` or `sha256sum FILE` with the matching entry in `SHA256SUMS`. Then run `install -m 755 FILE ~/.local/bin/bitfront` if `~/.local/bin` exists and is on your `PATH`. On Windows, use `Get-FileHash FILE -Algorithm SHA256` in PowerShell, then rename the download to `bitfront.exe` and put it on your `PATH`. Check the installation with `bitfront --version`.

From a source checkout, use `cargo install --locked --path .` in the repository root or run `cargo run --release --locked --` in place of `bitfront`. For the Rust library, see [Searching records in Rust](search.md).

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

`bitfront distance QUERY TARGET` prints one number without computing a path. `bitfront align --score-only` and `--format score` do the same. For a path, `align --format` accepts `pretty` (default), `cigar`, `tsv` or `json`. TSV includes a header. TSV and JSON share the fields `score`, `query_start`, `query_end`, `target_start`, `target_end` and `cigar`. An empty path has an empty CIGAR.

### Modes and scoring

- `--mode global` (default) compares both full strings. `prefix`, `suffix` and `infix` compare the full query with the start, end or any substring of the target. The score is the minimum cost, by default one per edit. `-k N` or `--max-cost N` sets an inclusive maximum.
- `--mode local` compares two substrings. The score is **maximum similarity**, even with `distance`. Defaults are +2 per match, −1 per mismatch and −2 per gap byte. `--match N` sets the reward. Use `--min-score N` for an inclusive minimum. With no shared bytes, the best score is zero.
- `--affine M,O,E` sets the mismatch penalty to `M` and the cost of a gap of length `n` to `O + n * E`. `--two-piece M,O1,E1,O2,E2` takes the cheaper of the two costs for each whole gap. Only opening penalties may be zero. Both options also work in local mode.
- For affine overlaps, use `--free-ends QPRE,QPOST,TPRE,TPOST` **instead of** `--mode`. These are the maximum free prefix and suffix lengths in each string. See [overlap alignment](../README.md#aligning-an-overlap).

```sh
bitfront distance --affine 2,3,1 ACGTAC ACGATAC              # 4
bitfront align --mode local --min-score 14 GATTACA TTGATTACAGG
bitfront align --affine 2,3,1 --free-ends 2,0,0,2 TTACGT ACGTAA
bitfront align --two-piece 4,1,3,4,1 --format json ABC AXYZBC
```

A cutoff miss writes nothing and exits with status 1. Neither pairwise command prints search statistics.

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

Pass one or more input files, or omit the input or use `-` for stdin. If you use stdin for patterns, supply the records in a file. Bitfront detects gzip by its signature. A leading `>` selects FASTA, `@` selects FASTQ and other input is searched line by line. Use `--format text` to override detection. Bitfront joins wrapped FASTA and FASTQ lines. Matches never cross records or text lines.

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

## Output

`--matches FILE` writes TSV. `-o FILE` (or `--output FILE`) copies each selected record once, preserving wrapping and qualities. Use both on `grep`, `search` or `filter` to produce both outputs in one pass. Files must be new. Use `-` for stdout on only one output.

If an input ends without a newline, Bitfront inserts a line ending only when another selected record follows. This keeps records from different files separate without changing the last record.

`-v` selects records that match no pattern, without changing the hits or statistics. With `search` or `grep`, use `-o` to specify where to write those records.

`grep` shows 20 flanking bytes on each side by default. Change this with `-C N`. Terminals show the target and query with green matches, yellow substitutions, red query-only bases and cyan target-only bases. `--color auto` respects `NO_COLOR`; `always` and `never` override detection.

All four search commands print a hit count by distance to stderr, including zero counts. Use `--no-stats` to suppress it.

### TSV columns

The columns appear in this order:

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

For long FASTA records, `grep` and `search` can start searching before the entire sequence has been read. They keep enough overlap for alignments and context, even when a minimum spans several windows. To preserve hit order, they buffer output and spill large results to the system temporary directory until the record ends. Copying original records (`-o`), `--best`, `--overhang`, `--all-alignments` and unusually large patterns or flanks use whole records.

Bitfront automatically groups short patterns of the same length (up to 64 bytes) for batch search. You can mix lengths in the same file. Results stay in record and pattern order, with forward hits before reverse hits.

## Exit status

- `0`: A pairwise result was reported or at least one record was selected (with `-v`, at least one record had no match).
- `1`: The pairwise cutoff was missed or no records were selected.
- `2`: Error. If input parsing fails, output may already contain partial results, including hits from a streamed record. A broken pipe (for example, piping into `head`) is treated as success.

Run `bitfront --help` for the command list or `bitfront search --help` for search options.
