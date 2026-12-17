# Bitfront by example

Run these commands from the repository root with [the CLI installed](cli.md). The [example files](../examples/) include two short human reference sequences and five synthetic reads. No genome download is needed.

## Align paired records or reuse a reference

These files have the same number of records. Names are labels, not keys. The second pair differs at one position, so `-k 0` yields a `miss` row.

```sh
printf '>q1\nACT\n>q2\nCCC\n' > queries.fa
printf '>t1\nACT\n>t2\nCAC\n' > targets.fa
bitfront align --pairs queries.fa targets.fa -k 0 --output-format tsv
bitfront align --pairs queries.fa targets.fa --stats --output-format jsonl
```

The first record in `globin-reads.fq` is a 34-byte synthetic read. Use its sequence as the one target for all five reads. PAF uses the query as the read, the target as the reference and `+` for the strand. Pairwise alignment does **not** try the reverse complement.

```sh
printf '>read1\nCCATGGTGCATCTGACTCCTGAGGAGAAGTCTGG\n' > ref.fa
bitfront align --reference ref.fa examples/globin-reads.fq --mode infix --output-format paf
gzip -c examples/globin-reads.fq | bitfront distance --reference ref.fa - -j 2 --batch-size 2
```

For explicit pairs, skip the file conversion and use tab separators. Here each row supplies both identifiers as well as the sequences. The first path has one target-only byte (`D`); the second has none.

```sh
printf 'q1\tACGTAC\tt1\tACGATAC\nq2\tACGT\tt2\tACGT\n' |
    bitfront align --pairs-tsv - --output-format jsonl --stats
```

Use [Python iterators](python.md) to work with the same sequence pairs in memory. The [CLI guide](cli.md) describes byte escaping, empty paths, errors and the difference between a cutoff miss and an omitted PAF row.

## Compare the sickle-cell sequence with GRCh38

How close is the sickle-cell hemoglobin sequence (HbS) to the reference? Search for the first 30 coding bases, allowing two edits and showing six bases of context on either side.

```sh
bitfront grep -p ATGGTGCATCTGACTCCTGTGGAGAAGTCT -k 2 -C 6 examples/globin-grch38.fa
```

Terminal output, with colors removed:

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
