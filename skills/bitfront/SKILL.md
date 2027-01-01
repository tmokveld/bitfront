---
name: bitfront
description: Use Bitfront for Levenshtein edit distance, pairwise and graph alignment, approximate search, literal occurrence positions and byte offsets (including overlaps), and counting or filtering text lines or FASTA/FASTQ records by one or more literals. Skip regex and semantic matching.
---

# Bitfront CLI

Run the matching command directly on the original inputs. Quote literals. In JSON, `search` hits use `.cost`; `align` and `distance` rows use `.score`. Keep the returned values, offsets and CIGARs. For a different shape or order, transform JSON with `jq` and return its result verbatim.

Choose search options before running:

- **Text case:** include `-i` to ignore ASCII case, even with pattern lists. Omit `-i` for case-sensitive matches.
- **Up to K edits:** use `-k K` (default 0). K must be less than each pattern's byte length.
- **Count once per line:** `--count records`. **Count occurrences including overlaps:** `--all --count hits`.
- **Totals or histograms:** start with `--summary --output-format json`. Aggregate individual hits only if the summary lacks the requested breakdown.
- **Every occurrence:** `--all`. **First N only:** add `--limit N` for previews, never for counts or summaries.
- **FASTA/FASTQ:** omit `--input-format text` for automatic detection.

| Requested result | Command |
| --- | --- |
| Count lines matching **any** listed literal, ignoring ASCII case | `bitfront search -l patterns.txt --input-format text -i --count records FILE` |
| Count occurrences including overlaps | `bitfront search --input-format text -p PATTERN --all --count hits FILE` |
| Count overlapping occurrences **per line**, including zeros | `bitfront search --input-format text -p PATTERN --all --count hits-per-record --output-format jsonl FILE` |
| List every literal match with byte offsets, including overlaps | `bitfront search --input-format text -p PATTERN --all --output-format jsonl FILE` |
| Best substring per line within one edit | `bitfront search --input-format text -p PATTERN -k 1 --best --output-format jsonl FILE` |
| Total lines, matching lines and all occurrences including overlaps | `bitfront search --input-format text -p PATTERN --all --summary --output-format json FILE` |
| Histogram of best costs per pattern per line | `bitfront search --input-format text -p PATTERN -k 1 --best --summary --output-format json FILE` |
| First five occurrences | `bitfront search --input-format text -p PATTERN --all --limit 5 --output-format jsonl FILE` |
| Original line numbers of matching lines | `bitfront search --input-format text -p PATTERN --best --output-format jsonl FILE` |
| Copy matching line contents once | `bitfront filter --input-format text -p PATTERN FILE` |
| Edit distance between whole strings | `bitfront distance QUERY TARGET` |
| Place the **whole query** inside a target, with offsets and CIGAR | `bitfront align --mode infix --output-format json QUERY TARGET` |
| Compare corresponding lines by position | `bitfront distance --input-format text --pairs queries.txt targets.txt --output-format jsonl` |
| Score every TSV pair, preserving cutoff misses | `bitfront distance --pairs-tsv pairs.tsv -k 1 --output-format jsonl` |
| Compare each query to one target record | `bitfront distance --reference ref.fa queries.fq --output-format jsonl` |
| Compare every line to a literal target | `bitfront distance --input-format text --reference-string WORD FILE --output-format jsonl` |
| Align reads independently to a fixed graph, retaining misses | `bitfront graph align ref.gfa reads.fq --mode infix --output-format jsonl -j 4` |
| Choose the best DNA query strand on a fixed graph | `bitfront graph align ref.gfa reads.fq --mode infix --strand both --output-format jsonl` |
| Compare strand scores without a path | `bitfront graph score ref.gfa reads.fq --strand both --strand-evidence --output-format jsonl` |
| Find the best different list of charged vertex IDs | `bitfront graph align ref.gfa reads.fq --strand both --alternative --output-format jsonl` |
| Exclude strand and walk ties before counting | `bitfront graph support ref.gfa reads.fq --strand both --filter exclude-ties --output-format jsonl` |
| Report hits in original segment coordinates | `bitfront graph align ref.gfa reads.fq --mode infix --output-format gaf` |
| Score queries on a frozen graph | `bitfront graph score reads.bfg queries.fa --output-format jsonl` |

## Graphs

Recover one byte string from noisy copies with `bitfront estimate reads.txt --output-format json`. The sequence can leave the graph. For invalid UTF-8 read `sequence_hex`. Count empty reads and duplicates toward the 512-read limit. Supply at most 18,432 bytes per read, 131,072 sequence bytes and 4 MiB of decoded input. Graph size limits also apply. For a larger estimate or Robust selection, `-j 4` shares fitting across up to four workers and uses extra scratch space. Both operations default to one worker and use at most eight.

Build one consensus from ordered reads with `bitfront consensus reads.fq --msa-out alignment.fa --graph-out reads.bfg`. Use new side files. Read order matters. Quality values do not affect scoring. The snapshot accepts new queries. Keep `--paths-out` and the multiple alignment separately for read history.

For a complete batch, `consensus` and `estimate` accept `--order diverse` with the same input limits as `estimate`. The seed has lower median length. Distant reads come first after the seed, so outliers can distort the graph. Rows and paths stay in input order. Use `--affine 2,2,1` to lower the cost of opening a gap independently of the order.

`graph score` and `graph align` default to the supplied query bytes. Explicit `--strand forward`, `reverse` or `both` adds `strand` to TSV and JSONL. Reverse and both require DNA IUPAC letters without U. Preserve case and compare letters literally. Forward wins ties. For `-`, reverse-complement the original query interval for replay. Keep graph direction, walk and CIGAR unchanged.

Use `--strand-evidence` to retain the orientation comparison and `--alternative` for an extra exact search across the requested strands. Use TSV or JSONL for these fields. A cutoff miss leaves the exact margin unknown. Canonical support counts one paired winner per read, including ties. Only walk filters need the extra search. None of these measures is a probability.

Use forward GFA1 with explicit `0M` links or a BFG snapshot. `bitfront graph convert ref.gfa --output-format snapshot` writes binary stdout. Query indices start at zero. `start_cut` and `end_cut` are IDs. Read the charged graph length from `walk`. GAF omits misses and unpaired alignments. Graph costs default to `--affine 2,5,1`. Use `--max-cost` for costs and `--min-score` for local similarity.

## Search

For **one text file**, `search` returns the original one-based line number as a string in `.text_id`. Never number `filter` output: it omits nonmatching lines.

- Matching line numbers, once each, ignoring ASCII case: `bitfront search --input-format text -i -p PATTERN --best --output-format jsonl FILE | jq -sc 'map(.text_id|tonumber) | unique'`.
- Best `[line,distance]` pairs for one pattern: `bitfront search --input-format text -p PATTERN -k 1 --best --output-format jsonl FILE | jq -sc 'map([(.text_id|tonumber),.cost])'`.
- All `[line,start,end]` triples: `bitfront search --input-format text -p PATTERN --all --output-format jsonl FILE | jq -sc 'map([(.text_id|tonumber),.start,.end])'`.

`start` and `end` are zero-based, end-exclusive byte offsets within each forward record, restarting on every line.

Search files or stdin. Repeat `-p` or use `-l` (one pattern per line) or `-f` (FASTA).

- `--summary` returns `records`, `matched_records`, `hits` and `hits_by_cost`. Use `jq '.records - .matched_records'` for the number of records matching no pattern.
- `--best` selects one hit **per pattern per record** (lowest cost, then forward, then earliest end). With `--best --summary`, `hits_by_cost[d]` counts pattern-record pairs whose best cost is d. A record matching two patterns contributes twice to the histogram but once to `matched_records`.
- `--count hits-per-record` returns `text_id` and `hits` in input order. For a JSON array of counts: `bitfront search --input-format text -p PATTERN --all --count hits-per-record --output-format jsonl FILE | jq -s 'map(.hits)'`.
- `--all` selects every qualifying end. Default selection keeps the rightmost end of each local minimum per strand.
- `--limit N` stops after N hits across files (N records for `filter` or `agrep`).

```console
$ printf '@Open\nopen closed\nother\n' | bitfront search --input-format text -i -p open -p closed --count records
2
$ printf 'aaa\naa\n' | bitfront search --input-format text -p aa --all --count hits
3
$ printf 'aaa\nx\n' | bitfront search --input-format text -p aa --all --count hits-per-record --output-format jsonl
{"text_id":"1","hits":2}
{"text_id":"2","hits":0}
$ printf '>book book lamp\nboox\npen\n' | bitfront search --input-format text -p book -p lamp -k 1 --best --summary --output-format json
{"records":3,"matched_records":2,"hits":3,"hits_by_cost":[2,1]}
```

`--input-format text` keeps leading `@` and `>` literal.

FASTA/FASTQ search folds case, checks both strands and uses IUPAC with at most 20% `N` per hit. `-a literal` removes ambiguity and the `N` limit; `--no-rc` restricts to forward.

`bitfront agrep PATTERN 1 FILE` filters text lines directly. `filter -v` selects nonmatches. `grep` shows context on stderr. `--no-stats` silences the search histogram.

## Pairs

Positional strings are literals, even filenames. Pairwise comparisons always use case-sensitive bytes.
Use `distance` for scores, `align` for paths. `bitfront distance QUERY TARGET` prints a bare number and takes no output format flag. Default: global edit distance, with optional inclusive cutoff `-k`.
`--mode prefix` or `--mode suffix` anchors the whole query at one end. `--mode local` allows clipping both inputs and **maximizes similarity** (`--min-score`).

```console
$ bitfront align --mode infix --output-format json ACGTAC TTACGATACGG
{"score":1,"query_start":0,"query_end":6,"target_start":2,"target_end":9,"cigar":"3=1D3="}
$ printf 'colour\n' | bitfront distance --reference-string color --input-format text --include-sequences --output-format jsonl -
{"pair_index":0,"query_id":"1","target_id":"1","query_length":6,"target_length":5,"status":"ok","score":1,"query":"colour","target":"color"}
$ bitfront distance -k 0 color colour  # exit 1
```

Offsets are zero-based, end-exclusive bytes. CIGAR: `=` match, `X` substitution, `I` query only, `D` target only.

With `--reference-string` or `--reference`, each input record is `.query`; `.target` is the same reference on every row. For distinct spelling variants within two edits, compare **whole lines** and sort the original UTF-8 words directly:
`bitfront distance --input-format text --reference-string WORD words.txt -k 2 --output-format jsonl --include-sequences | jq -nc '[inputs | select(.status == "ok" and .score > 0) | .query] | unique'`.
Drop the positive-score check to include exact matches.

`--pairs-tsv` takes headerless `query target` or `query_id query target_id target` separated by tabs. Empty strings are valid. Batch JSONL preserves order even for repeated IDs. Map zero-based `pair_index` to input rows. A `miss` has a null `score`.

`--include-sequences` appends full `query` and `target` even on misses. JSONL uses null plus `query_hex` or `target_hex` for invalid UTF-8. Omit it for scores alone, especially with a large shared reference.

## Exit and discovery

Exit 0 includes completed batches with misses. Exit 1 means no selection (including zero counts) or a literal pair missed its cutoff. Exit 2 means discard partial results; `--error-format json` puts the diagnostic on the last stderr line.

Only for CLI discovery or an unknown option, use `bitfront schema search` (substitute the command) or its `--help`. If the executable is missing, see [installation](https://github.com/tmokveld/bitfront/blob/main/docs/cli.md#installation).
