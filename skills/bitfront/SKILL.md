---
name: bitfront
description: Use Bitfront for Levenshtein edit distance, pairwise alignment, approximate search, literal occurrence positions and byte offsets (including overlaps), and counting or filtering text lines or FASTA/FASTQ records by one or more literals. Skip regex and semantic matching.
---

# Bitfront CLI

Run the matching command directly on the original inputs. Quote literals. Keep the returned scores, offsets and CIGARs. For a different shape or order, transform JSON with `jq` and return its result verbatim.

Choose search options before running:

- **Text case:** include `-i` to ignore ASCII case, even with pattern lists. Omit `-i` for case-sensitive matches.
- **Up to K edits:** use `-k K` (default 0). K must be less than each pattern's byte length.
- **Count once per line:** `--count records`. **Count occurrences including overlaps:** `--all --count hits`.
- **Every occurrence:** `--all`. **First N only:** add `--limit N` for previews, never for counts or summaries.
- **FASTA/FASTQ:** omit `--input-format text` for automatic detection.

| Requested result | Command |
| --- | --- |
| Count lines matching **any** listed literal, ignoring ASCII case | `bitfront search -l patterns.txt --input-format text -i --count records FILE` |
| Count occurrences including overlaps | `bitfront search --input-format text -p PATTERN --all --count hits FILE` |
| List every literal match with byte offsets, including overlaps | `bitfront search --input-format text -p PATTERN --all --output-format jsonl FILE` |
| Best substring per line within one edit | `bitfront search --input-format text -p PATTERN -k 1 --best --output-format jsonl FILE` |
| Totals and histogram of each line's best cost | `bitfront search --input-format text -p PATTERN -k 1 --best --summary --output-format json FILE` |
| First five occurrences | `bitfront search --input-format text -p PATTERN --all --limit 5 --output-format jsonl FILE` |
| Copy matching lines once | `bitfront filter --input-format text -p PATTERN FILE` |
| Edit distance between whole strings | `bitfront distance QUERY TARGET` |
| Place the **whole query** inside a target, with offsets and CIGAR | `bitfront align --mode infix --output-format json QUERY TARGET` |
| Compare corresponding lines by position | `bitfront distance --input-format text --pairs queries.txt targets.txt --output-format jsonl` |
| Score every TSV pair, preserving cutoff misses | `bitfront distance --pairs-tsv pairs.tsv -k 1 --output-format jsonl` |
| Compare each query to one target record | `bitfront distance --reference ref.fa queries.fq --output-format jsonl` |

## Search

For a JSON array of all `[line,start,end]` triples from **one text file**:
`bitfront search --input-format text -p PATTERN --all --output-format jsonl FILE | jq -sc 'map([(.text_id|tonumber),.start,.end])'`.

`text_id` is the one-based line number as a string. `start` and `end` are zero-based, end-exclusive byte offsets within each forward record, restarting on every line.

Search files or stdin. Repeat `-p` or use `-l` (one pattern per line) or `-f` (FASTA).

- `--best` selects one hit **per pattern per record** (lowest cost, then forward, then earliest end). With one pattern, `hits_by_cost[d]` in the summary counts records whose best cost is d.
- `--all` selects every qualifying end. Default selection keeps the rightmost end of each local minimum per strand.
- `--limit N` stops after N hits across files (N records for `filter` or `agrep`).

```console
$ printf '@Open\nopen closed\nother\n' | bitfront search --input-format text -i -p open -p closed --count records
2
$ printf 'aaa\naa\n' | bitfront search --input-format text -p aa --all --count hits
3
$ printf '>book book\nboox\npen\n' | bitfront search --input-format text -p book -k 1 --best --summary --output-format json
{"records":3,"matched_records":2,"hits":2,"hits_by_cost":[1,1]}
```

`--input-format text` keeps leading `@` and `>` literal.

FASTA/FASTQ search folds case, checks both strands and uses IUPAC with at most 20% `N` per hit. `-a literal` removes ambiguity and the `N` limit; `--no-rc` restricts to forward.

`bitfront agrep PATTERN 1 FILE` filters text lines directly. `filter -v` selects nonmatches. `grep` shows context on stderr. `--no-stats` silences the search histogram.

## Pairs

Positional strings are literals, even filenames. Pairwise comparisons always use case-sensitive bytes.
Use `distance` for scores, `align` for paths. Default: global edit distance, with optional inclusive cutoff `-k`.
`--mode prefix` or `--mode suffix` anchors the whole query at one end. `--mode local` allows clipping both inputs and **maximizes similarity** (`--min-score`).

```console
$ bitfront align --mode infix --output-format json ACGTAC TTACGATACGG
{"score":1,"query_start":0,"query_end":6,"target_start":2,"target_end":9,"cigar":"3=1D3="}
$ bitfront distance -k 0 color colour  # exit 1
```

Offsets are zero-based, end-exclusive bytes. CIGAR: `=` match, `X` substitution, `I` query only, `D` target only.

For distinct spelling variants within two edits, compare **whole lines** and sort the original UTF-8 words directly:
`printf '%s\n' WORD | bitfront distance --input-format text --reference - words.txt -k 2 --output-format jsonl --include-sequences | jq -nc '[inputs | select(.status == "ok" and .score > 0) | .query] | unique'`.
Drop the positive-score check to include exact matches.

`--pairs-tsv` takes headerless `query target` or `query_id query target_id target` separated by tabs. Empty strings are valid. Batch JSONL preserves order even for repeated IDs. Map zero-based `pair_index` to input rows. A `miss` has a null `score`.

`--include-sequences` appends full `query` and `target` even on misses. JSONL uses null plus `query_hex` or `target_hex` for invalid UTF-8. Omit it for scores alone, especially with a large shared reference.

## Exit and discovery

Exit 0 includes completed batches with misses. Exit 1 means no selection (including zero counts) or a literal pair missed its cutoff. Exit 2 means discard partial results; `--error-format json` puts the diagnostic on the last stderr line.

Only for CLI discovery or an unknown option, use `bitfront schema search` (substitute the command) or its `--help`. If the executable is missing, see [installation](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#installation).
