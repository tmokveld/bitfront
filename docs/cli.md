# Command-line search

Install Bitfront from the repository root with `cargo install --locked --path cli`. To run without installing, use `cargo run --release --locked -p bitfront-cli --` in place of `bitfront`. For the Rust library, see [Searching records in Rust](search.md).

The [worked examples](examples.md) include input files and expected output for all four commands.

## Choosing a command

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

All commands print a hit count by distance to stderr, including zero counts. Use `--no-stats` to suppress it.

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

Bitfront automatically groups short patterns of the same length (up to 64 bytes) for batch search. You can mix lengths in the same file. Results stay in record and pattern order, with forward hits before reverse hits.

## Exit status

- `0`: At least one record was selected (with `-v`, at least one record had no match).
- `1`: No records were selected.
- `2`: Error. If input parsing fails, output may already contain results for earlier records.

Run `bitfront --help` for the command list or `bitfront search --help` for search options.
