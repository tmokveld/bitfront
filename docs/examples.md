# Bitfront by example

Run the shell examples from the repository root with [the CLI installed](cli.md#installation). To use the checkout directly, run `cargo build --release --locked` and then `export PATH="$PWD/target/release:$PATH"` in the same shell. The [example files](../examples/) include two short human reference sequences and five synthetic reads. No genome download is needed.

[Paired reads](#align-paired-records-or-reuse-a-reference) · [Consensus and snapshots](#from-reads-to-consensus-and-new-placements) · [Strands and walks](#compare-strands-and-walks) · [Sequence search](#compare-the-sickle-cell-sequence-with-grch38) · [Text search](#find-spelling-variants-in-text)

## Align paired records or reuse a reference

Bitfront pairs records by position. The first pair matches exactly even though the labels differ. The second pair differs at one position, so `-k 0` yields a `miss` row.

```sh
pairs=$(mktemp -d)
printf '>q1\nACT\n>q2\nCCC\n' > "$pairs/queries.fa"
printf '>t1\nACT\n>t2\nCAC\n' > "$pairs/targets.fa"
bitfront align --pairs "$pairs/queries.fa" "$pairs/targets.fa" -k 0 --output-format tsv
bitfront align --pairs "$pairs/queries.fa" "$pairs/targets.fa" --stats --output-format jsonl
```

The first record in `globin-reads.fq` is a 34-byte synthetic read. Use its sequence as the one target for all five reads. PAF uses the query as the read, the target as the reference and `+` for the strand. Pairwise alignment does **not** try the reverse complement.

```sh
ref=$(mktemp)
printf '>read1\nCCATGGTGCATCTGACTCCTGAGGAGAAGTCTGG\n' > "$ref"
bitfront align --reference "$ref" examples/globin-reads.fq --mode infix --output-format paf
gzip -c examples/globin-reads.fq | bitfront distance --reference "$ref" - -j 2 --batch-size 2
```

For explicit pairs, skip the file conversion and use tab separators. Here each row supplies both identifiers as well as the sequences. The first path has one target-only byte (`D`); the second has none.

```sh
printf 'q1\tACGTAC\tt1\tACGATAC\nq2\tACGT\tt2\tACGT\n' |
    bitfront align --pairs-tsv - --output-format jsonl --stats
```

To score one line at a time against a literal target, use `--reference-string`. The scores here are 1 and 0.

```sh
printf 'colour\ncolor\n' | bitfront distance --reference-string color --input-format text -
```

Use [Python iterators](python.md) to work with the same sequence pairs in memory. The [CLI guide](cli.md) describes byte escaping, empty paths, errors and the difference between a cutoff miss and an omitted PAF row.

## From reads to consensus and new placements

Start with three reads. Two spell `AC` and the third has an extra `G`. Use [`consensus`](cli.md#building-a-consensus) to build a graph, save each read's path and write the multiple alignment. The graph commands in this guide need Bitfront 0.8.0 or later.

```sh
work=$(mktemp -d)
printf '@r\nAC\n+\n!!\n@ins\nAGC\n+\n###\n@r\nAC\n+\nII\n' > "$work/reads.fq"
bitfront consensus "$work/reads.fq" --msa-out "$work/alignment.fa" \
  --paths-out "$work/paths.jsonl" --graph-out "$work/reads.bfg" > "$work/consensus.fa"
cat "$work/consensus.fa" "$work/alignment.fa"
```

```text
>consensus
AC
>0:r
A-C
>1:ins
AGC
>2:r
A-C
```

The two `r` records have distinct input indices. The consensus follows the more common branch. The saved graph retains both branches. Align new reads against that graph in the same shell.

```sh
printf '>a\nAC\n>b\nAGC\n>c\nTT\n' > "$work/queries.fa"
bitfront graph align "$work/reads.bfg" "$work/queries.fa" -k 0 -j 4 --output-format jsonl
```

With `-j 4`, up to four workers share the graph. The rows stay in input order. The zero cost limit allows only exact matches.

| Query | Status | Walk | CIGAR |
| --- | --- | --- | --- |
| `AC` | `ok` | `[1, 2]` | `2=` |
| `AGC` | `ok` | `[1, 3, 2]` | `3=` |
| `TT` | `miss` | `null` | `null` |

### Query a snapshot in Python

Build the same graph with the [Python binding](python.md#build-a-multiple-alignment). Score the three queries first, then ask for a second walk for a new read, `GCT`. Its reverse complement, `AGC`, fits the longer walk exactly. On the shorter walk an extra query base costs 6 with a gap opening cost of 5 and an extension cost of 1.

```python
import bitfront as bf

aligner = bf.GraphAligner(2, 5, 1)
graph = bf.PoaGraph.from_reads(["AC", "AGC", "AC"], aligner)
assert graph.consensus().sequence == b"AC"
assert graph.consensus_from_walk(max(graph.paths(), key=len)).sequence == b"AGC"

dag = bf.Dag.from_snapshot(graph.snapshot().to_snapshot())
scores = aligner.score_iter(["AC", "AGC", "TT"], dag, max_score=0)
assert list(scores) == [0, 0, None]

view = aligner.evidence(dag, strand="both")
result = view.alternatives("GCT")
assert result.winner is not None and result.alternative is not None
assert (result.winner.strand, result.winner.oriented_slice("GCT")) == ("-", b"AGC")
assert result.winner.walk == [1, 3, 2]
assert result.alternative.walk == [1, 2]
assert result.margin == 6
```

### Inspect the alignment in Rust

[`Graph::from_reads`](graph.md#grow-the-graph) adds each read once. Here `None` represents a gap in a row of the multiple alignment. The edge between `A` and `C` has support 2, while all three reads use the edges at the ends.

```rust
use bitfront::{graph::Aligner, poa::Graph};

fn main() -> Result<(), bitfront::graph::Error> {
    let mut aligner = Aligner::new(2, 5, 1)?;
    let reads = [b"AC".as_slice(), b"AGC", b"AC"];
    let graph = Graph::from_reads(reads, &mut aligner)?;
    let rows: Vec<Vec<_>> = graph.msa().map(Iterator::collect).collect();
    assert_eq!(rows[0], [Some(b'A'), None, Some(b'C')]);
    let path = graph.consensus()?;
    assert_eq!(path.sequence, b"AC");
    assert_eq!(path.edge_support, [3, 2, 3]);
    Ok(())
}
```

### Choose a supported path or estimate a template

The default [consensus rule](graph.md#choose-a-consensus) compares counts on incoming edges. To fit noisy copies and still return a supported path, try [robust consensus](graph.md#robust-consensus). Reuse the FASTQ file above.

```sh
bitfront consensus "$work/reads.fq" --order diverse --affine 2,2,1 --method robust
```

The `--order` option controls the [construction order](graph.md#choose-a-batch-order) independently of the consensus method. The default follows input order. With `--order diverse`, Bitfront starts near the median length and introduces distant reads early. Outliers can distort the graph.

If you only need a string, [`estimate`](cli.md#estimating-a-template) can return a sequence outside the graph. These four reads give `{"reads":4,"sequence":"AC"}`.

```sh
printf 'AA\nAB\nBC\nCC\n' | bitfront estimate --output-format json
```

In Python use `bf.estimate_template(["AA", "AB", "BC", "CC"])`. In Rust use `bitfront::estimate_template(["AA", "AB", "BC", "CC"])?` or reuse a graph with `graph.estimate_template()?`. See [worker settings](graph.md#fit-with-several-workers) and [work limits](graph.md#work-and-limits).

## Compare strands and walks

The [parallel branches](../tests/fixtures/graph/parallel.gfa) share the first and last vertex. Each branch has its own `C`. How much does the read `ACT` tell us about which branch it followed?

```sh
printf '>read\nACT\n' | bitfront graph align tests/fixtures/graph/parallel.gfa - \
  --strand both --strand-evidence --alternative --output-format jsonl
```

Forward wins by 2, but both forward walks have cost 0. The winner visits `[1, 2, 4]` and the alternative visits `[1, 3, 4]`. A tie between these walks matters when counting support for either `C`.

```sh
for policy in canonical exclude-strand-ties exclude-walk-ties exclude-ties; do
  printf '>read\nACT\n' | bitfront graph support tests/fixtures/graph/parallel.gfa - \
    --strand both --filter "$policy" --output-format jsonl | sed -n '1p'
done
```

The first line of each [support report](cli.md#count-reads-on-the-fixed-graph) is its summary. A `null` tie count means the filter did not request that evidence.

| Filter | Accepted | Excluded | Strand ties | Walk ties |
| --- | ---: | ---: | ---: | ---: |
| `canonical` | 1 | 0 | `null` | `null` |
| `exclude-strand-ties` | 1 | 0 | 0 | `null` |
| `exclude-walk-ties` | 0 | 1 | `null` | 1 |
| `exclude-ties` | 0 | 1 | 0 | 1 |

### Report the winning walk in GFA coordinates

Use [GAF](graph-formats.md) for the winning placement in the original segment coordinates. On this second graph, only the reverse complement `GGAC` matches exactly. The GAF strand is `-` and the path is `>left>c`.

```sh
printf '>minus\nGTCC\n' | bitfront graph align tests/fixtures/graph/branch.gfa - \
  --mode infix --strand both -k 0 --output-format gaf
```

Use TSV or JSONL for strand evidence and alternative walks. GAF carries only the winning placement.

## Compare the sickle-cell sequence with GRCh38

How close is the sickle-cell hemoglobin sequence (HbS) to the reference? Search for the first 30 coding bases, allowing two edits and showing six bases of context on either side.

```sh
bitfront grep -p ATGGTGCATCTGACTCCTGTGGAGAAGTCT -k 2 -C 6 examples/globin-grch38.fa
```

In a color terminal, `grep` displays both sequences on stderr. Here is the same output with the colors removed. When you redirect stderr or disable color, each hit takes a single line.

```text
HBB:12-42 - pattern cost=1 10=1X19=
  text  AACGGC[AGACTTCTCCTCAGGAGTCAGATGCACCAT]GGTGTC
  query       [AGACTTCTCCACAGGAGTCAGATGCACCAT]
HBD:12-42 - pattern cost=2 2=1X7=1X19=
  text  GACAGC[AGTCTTCTCCTCAGGAGTCAGATGCACCAT]GGTGTC
  query       [AGACTTCTCCACAGGAGTCAGATGCACCAT]

Statistics: total 2
dist: 0 1 2
cnt:  0 1 1
```

Neither hit is exact. The **HBB** reference differs at the [sickle-cell substitution](https://www.ensembl.org/Homo_sapiens/Variation/Explore?v=rs334): `GAG` in the coding sequence becomes `GTG` in HbS. The related **HBD** gene has one more difference. Lower `-k` to `1` to keep just HBB.

Both hits are on the reverse strand (`-`), so `grep` displays the reverse complement of the query. `10=1X19=` means ten matching bases, one substitution and nineteen matches. The interval `12-42` is zero-based and end-exclusive **within each excerpt**.

The FASTA records are forward-strand GRCh38 sequences from Ensembl: [HBB, chr11:5226980–5227033](https://rest.ensembl.org/sequence/region/human/11:5226980..5227033:1?content-type=text/plain) and [HBD, chr11:5234392–5234445](https://rest.ensembl.org/sequence/region/human/11:5234392..5234445:1?content-type=text/plain). Those source coordinates are one-based and inclusive. To search a whole assembly, replace the example FASTA with your reference `.fa` or `.fa.gz` and add `-a dna` to compare bases literally.

## Extract reads matching any of three sequences

[globin-patterns.fa](../examples/globin-patterns.fa) contains the same 30-base window with the HbA (`GAG`), HbS (`GTG`) or HbC (`AAG`) codon. Search [five synthetic reads](../examples/globin-reads.fq) for exact matches and save both the selected FASTQ records and a TSV of hits. Choose new output paths; Bitfront won't overwrite files.

```sh
bitfront filter -f examples/globin-patterns.fa -a dna --no-stats \
    -o selected.fq --matches hits.tsv examples/globin-reads.fq
cut -f1-6 hits.tsv
```

```text
pat_id	text_id	cost	strand	start	end
HbA	read1	0	+	2	32
HbS	read2	0	-	2	32
HbC	read3	0	+	2	32
```

`selected.fq` contains those three reads with their original sequences and qualities, including `read2` in its original orientation. With `-v` and a different output path, `filter` instead keeps `read4` and `read5`. The TSV still describes the hits.

## Allow a choice at just one base

To keep HbA and HbS but not HbC, use the IUPAC code `W` (A or T) at the middle base of the codon. Leave the edit limit at zero. `--max-n-frac 0` rejects spans containing an unknown target base (`N`).

```sh
bitfront filter -p ATGGTGCATCTGACTCCTGWGGAGAAGTCT --max-n-frac 0 --no-stats \
    examples/globin-reads.fq
```

```text
@read1
CCATGGTGCATCTGACTCCTGAGGAGAAGTCTGG
+
IIIIIIIIIIHHHHHHHHHHIIIIIIIIIIHHHH
@read2
GGAGACTTCTCCACAGGAGTCAGATGCACCATCC
+
HHHHHHHHHHIIIIIIIIIIHHHHHHHHHHIIII
```

Remove `--max-n-frac 0` and `read4` also passes: its `N` overlaps `W` under the default IUPAC rules.

## Tell substitutions from gaps

What changes if you allow one edit **anywhere** in the HbA pattern? Use `search` to report the best hit per read. `cut` selects the relevant TSV columns.

```sh
bitfront search -p ATGGTGCATCTGACTCCTGAGGAGAAGTCT -a dna -k 1 --best --no-stats \
    examples/globin-reads.fq | cut -f2-6,8
```

```text
text_id	cost	strand	start	end	cigar
read1	0	+	2	32	30=
read2	1	-	2	32	19=1X10=
read3	1	+	2	32	18=1X11=
read4	1	+	2	32	19=1X10=
read5	1	+	2	33	8=1D22=
```

All five reads now match. `X` marks a substitution, including the literal `N` in `read4`. The `D` in `read5` marks an extra base in the target, so the 30-base pattern spans 31 bases. Unlike `grep`, TSV CIGARs follow the pattern direction by default, even on reverse hits. Use `--sam` for reference order.

## Count overlapping telomeric repeats

This synthetic chromosome end contains five copies of `TTAGGG`. How many windows of three consecutive copies fit?

```sh
printf '>end\nTTAGGGTTAGGGTTAGGGTTAGGGTTAGGG\n' |
    bitfront search -p TTAGGGTTAGGGTTAGGG --all --no-stats | cut -f2,5,6
```

```text
text_id	start	end
end	0	18
end	6	24
end	12	30
```

Each window overlaps the next by 12 bases. `--all` reports every qualifying end. Use `--best` instead to keep just the first exact window per record.

## Find spelling variants in text

`agrep` searches plain text by line. Here `-i` ignores case and one edit allows the extra `a` in the British spelling.

```sh
printf 'Hemoglobin\nhaemoglobin\nmyoglobin\n' | bitfront agrep hemoglobin 1 -i --no-stats
```

```text
Hemoglobin
haemoglobin
```
