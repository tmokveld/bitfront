"""Fetch whole public human ONT reads and GRCh38 windows for the ksw2 benchmark."""

import argparse
import hashlib
import heapq
import math
from pathlib import Path
import re
from statistics import median
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1] / "target" / "ksw-data"
BAMS = {
    "hq": (
        "https://1000g-ont.s3.amazonaws.com/PROCESSED_DATA/ALIGNED_TO_HG38/"
        "MINIMAP2_ALIGNED_BAMS/GM19038-ONT-hg38-R10-LSK114-dorado081_sup_5mCG_5hmCG_v500.phased.bam",
        "31cd162d853ca8dfbbfc8614fea80a44-5593", "7af8814375f8263fe1e76739a828eefc-6",
    ),
    "ont": (
        "https://giab.s3.amazonaws.com/data/NA12878/Ultralong_OxfordNanopore/"
        "NA12878-minion-ul_GRCh38.bam",
        "c0f400c05a83ddbe277ceaab50495d24-1319", "968aa12deabca71a43a9f7e0485bcc0f-1",
    ),
}
REF = ("https://1000genomes.s3.amazonaws.com/technical/reference/GRCh38_reference_genome/"
       "GRCh38_full_analysis_set_plus_decoy_hla.fa")
CHROMS = [f"chr{i}" for i in (1, 4, 8, 12, 16, 20)]
START, STOP = 20_000_000, 20_050_000  # zero-based, half-open alignment starts
LEFT, RIGHT = START - 50_000, STOP + 50_000
PER_CHROM = 8
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
P_ERROR = [10 ** ((33 - i) / 10) for i in range(128)]


def fetch(url, etag, *options):
    return subprocess.check_output([
        "curl", "-fsS", "--max-time", "120", "--header", f'If-Match: "{etag}"', *options, url,
    ])


def reference():
    fai = fetch(REF + ".fai", "5ccc91e56dc4a05448dd5b9507ec6bc6")
    index = {row[0]: row[1:] for row in map(str.split, fai.decode().splitlines())}
    refs = {}
    for chrom in CHROMS:
        _, offset, width, stride = map(int, index[chrom])

        def pos(i):
            return offset + (i // width) * stride + i % width

        first, last = pos(LEFT), pos(RIGHT - 1)
        raw = fetch(REF, "bf746464afc4d1a6e9d5f8dc5f4773a3-4", "--range", f"{first}-{last}",
                    "--max-filesize", str(last - first + 1))
        bases = raw.replace(b"\n", b"").decode().upper()
        if len(bases) != RIGHT - LEFT:
            raise ValueError(f"Incomplete {chrom} window")
        refs[chrom] = bases
    return refs


def sample(label, bai):
    bam, bam_etag, bai_etag = BAMS[label]
    fetch(bam, bam_etag, "--head")
    fetch(bam + ".bai", bai_etag, "-o", bai)
    regions = [f"{chrom}:{START + 1}-{STOP}" for chrom in CHROMS]
    cmd = ["samtools", "view", "--keep-tag", "NM", "-F", "0xf04", "-M", "-X", bam, bai, *regions]
    candidates = {chrom: [] for chrom in CHROMS}
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as sam:
        for line in sam.stdout:
            row = line.rstrip("\n").split("\t")
            if not START <= int(row[3]) - 1 < STOP:
                continue
            # Keep soft-clipped ends. Hard clips would mean missing read bases.
            if "H" in row[5] or not 8_000 <= len(row[9]) <= 32_000:
                continue
            candidates[row[2]].append(row)
        if sam.wait():
            raise subprocess.CalledProcessError(sam.returncode, cmd)

    def rank(row):
        return hashlib.sha256(("ksw2-ont-v1:" + row[0]).encode()).digest(), row[0]

    for chrom, rows in candidates.items():
        print(label, chrom, len(rows), "eligible")
        if len(rows) < PER_CHROM:
            raise ValueError(f"Not enough eligible reads at {chrom}")
        yield from heapq.nsmallest(PER_CHROM, rows, key=rank)


def source_alignment(row, ref):
    # Check the deposited CIGAR and NM against the local reference, before
    # restoring read orientation. No realignment or accuracy-based selection.
    seq = row[9]
    i, j = 0, int(row[3]) - 1 - LEFT
    edits = columns = clips = 0
    for count, op in re.findall(r"(\d+)([A-Z=])", row[5]):
        n = int(count)
        if op in "M=X":
            edits += sum(seq[i + k] != ref[j + k] for k in range(n))
        elif op in "ID":
            edits += n
        elif op == "S":
            clips += n
        else:
            raise ValueError(f"Unexpected CIGAR operation {op}")
        if op != "D":
            i += n
        if op not in "IS":
            j += n
        if op != "S":
            columns += n
    if i != len(seq) or j > len(ref) or f"NM:i:{edits}" not in row[11:]:
        raise ValueError(f"Inconsistent source alignment for {row[0]}")
    return edits, columns, clips


def acquire(label, refs):
    dest = ROOT / label
    dest.mkdir(parents=True, exist_ok=True)
    lengths, qualities, rates = [], [], []
    edits = columns = clips = reverse = 0
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        reads = Path(tmp) / "reads.fa"
        reference_fa = Path(tmp) / "ref.fa"
        with reference_fa.open("w") as out:
            for chrom, bases in refs.items():
                out.write(f">{chrom}:{LEFT + 1}-{RIGHT}\n{bases}\n")
        with reads.open("w") as out:
            for row in sample(label, Path(tmp) / "source.bai"):
                seq, qual = row[9:11]
                if len(seq) != len(qual) or re.search("[^ACGTN]", seq):
                    raise ValueError(f"Unexpected SEQ or QUAL for {row[0]}")
                nm, span, soft = source_alignment(row, refs[row[2]])
                edits += nm
                columns += span
                clips += soft
                rates.append(nm / span)
                lengths.append(len(seq))
                qualities.append(-10 * math.log10(sum(P_ERROR[ord(c)] for c in qual) / len(qual)))
                if int(row[1]) & 16:
                    seq = seq.translate(COMPLEMENT)[::-1]
                    reverse += 1
                out.write(f">{row[0]}\n{seq}\n")
        for path in (reference_fa, reads):
            print(hashlib.sha256(path.read_bytes()).hexdigest(), label, path.name)
            path.replace(dest / path.name)
    print(f"{label}: {len(lengths)} reads, {sum(lengths)} bp; min/median/max "
          f"{min(lengths)}/{median(lengths)}/{max(lengths)}; {reverse} reverse; {clips} soft clipped bp")
    print(f"median read Q {median(qualities):.2f}; median NM/columns {median(rates):.4%}; "
          f"pooled {edits}/{columns} = {edits / columns:.4%}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label", nargs="?", choices=BAMS, help="default: fetch both")
    args = parser.parse_args()
    refs = reference()
    for label in ([args.label] if args.label else BAMS):
        acquire(label, refs)
