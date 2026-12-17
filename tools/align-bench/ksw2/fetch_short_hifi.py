"""Fetch full HG002 Illumina pairs and PacBio HiFi reads for the ksw2 comparison."""

import argparse
import hashlib
import re
import statistics
import subprocess
import tempfile
from pathlib import Path


OUTPUT = Path(__file__).resolve().parents[1] / 'target/ksw-data'
BASE = 'https://storage.googleapis.com/deepvariant/'
REF = BASE + 'case-study-testdata/GCA_000001405.15_GRCh38_no_alt_analysis_set.fa'
BAMS = {
    'sr': (BASE + 'case-study-testdata/HG002.novaseq.pcr-free.35x.dedup.grch38_no_alt.chr20.bam',
           1598679786489966, 1598679773388180),
    'hifi': (BASE + 'pacbio-case-study-testdata/HG002.pfda_challenge.grch38.phased.chr20.bam',
             1602123038443087, 1602123038807098),
}
# Zero-based starts; choose QNAME hashes before consulting qualities or edit counts.
STARTS = (10_000_000, 20_000_000, 40_000_000, 50_000_000)
WIDTH = 25_000
FLANK = 100_000
COMPLEMENT = bytes.maketrans(b'ACMGRSVTWYHKDBN', b'TGKCYSBAWRDMHVN')


def fetch(url, *options):
    return subprocess.check_output([
        'curl', '-fsS', '--max-time', '90', '--max-filesize', '1000000', *options, url,
    ])


def sha(data):
    return hashlib.sha256(data).hexdigest()


def reference():
    index = fetch(REF + '.fai?generation=1619142835186428')
    print('GRCh38 FAI', sha(index))
    row = next(line for line in index.splitlines() if line.startswith(b'chr20\t'))
    _, offset, width, stride = map(int, row.split()[1:])

    def position(bp):
        return offset + bp // width * stride + bp % width

    for start in STARTS:
        left, right = start - FLANK, start + WIDTH + FLANK
        span = f'{position(left)}-{position(right - 1)}'
        seq = fetch(REF + '?generation=1619142828754103', '--range', span).replace(b'\n', b'').upper()
        if len(seq) != right - left:
            raise ValueError(f'Incomplete reference span {span}')
        yield f'>chr20:{left + 1}-{right}\n'.encode() + seq + b'\n'


def sample(label, tmp):
    url, bam_generation, bai_generation = BAMS[label]
    index = tmp / (label + '.bai')
    data = fetch(f'{url}.bai?generation={bai_generation}')
    index.write_bytes(data)
    print(label, 'BAI', sha(data))
    regions = [f'chr20:{start + 1}-{start + WIDTH}' for start in STARTS]
    cmd = ['samtools', 'view', '-F', '0xf04', '-M', '-X',
           f'{url}?generation={bam_generation}', index, *regions]
    pools = {start: {} for start in STARTS}
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as process:
        for line in process.stdout:
            fields = line.rstrip(b'\n').split(b'\t')
            pos = int(fields[3]) - 1
            start = next((s for s in STARTS if s <= pos < s + WIDTH), None)
            if start is None or b'H' in fields[5] or fields[9] == b'*':
                continue
            end = int(fields[1]) & 0xc0
            group = pools[start].setdefault(fields[0], {})
            if end in group:
                raise ValueError(f'Duplicate primary record for {fields[0]!r}')
            group[end] = fields
    if process.returncode:
        raise subprocess.CalledProcessError(process.returncode, cmd)
    ends, count = ((64, 128), 256) if label == 'sr' else ((0,), 12)
    for start, pool in pools.items():
        eligible = [name for name, group in pool.items() if all(end in group for end in ends)]
        print(label, start, 'eligible', len(eligible), 'sampled', count)
        if len(eligible) < count:
            raise ValueError(f'Not enough eligible reads in chr20 window {start}')
        for name in sorted(eligible, key=sha)[:count]:
            for end in ends:
                yield pool[name][end]


def save(label, tmp, ref):
    out = OUTPUT / label
    out.mkdir(exist_ok=True)
    lengths = []
    reverse = soft = edits = qualities = qsum = 0
    files = ['ref.fa', 'reads.fa']
    (tmp / 'ref.fa').write_bytes(ref)
    with (tmp / 'reads.fa').open('wb') as reads, (tmp / 'mates.fa').open('wb') as mates:
        for fields in sample(label, tmp):
            flag, seq, qual = int(fields[1]), fields[9], fields[10]
            if flag & 16:
                seq = seq.translate(COMPLEMENT)[::-1]
                reverse += 1
            target = mates if flag & 128 else reads
            target.write(b'>' + fields[0] + b'\n' + seq + b'\n')
            lengths.append(len(seq))
            soft += sum(map(int, re.findall(rb'(\d+)S', fields[5])))
            if label == 'sr':
                edits += next(int(tag[5:]) for tag in fields[11:] if tag.startswith(b'NM:i:'))
            else:
                # The phased HiFi BAM uses extended CIGAR, without an NM tag.
                if b'M' in fields[5]:
                    raise ValueError('Expected explicit HiFi matches and mismatches')
                edits += sum(map(int, re.findall(rb'(\d+)[XID]', fields[5])))
            if qual != b'*':
                qualities += len(qual)
                qsum += sum(qual) - 33 * len(qual)
    bases = sum(lengths)
    print(label, len(lengths), 'reads,', bases, 'bp, min/median/max',
          min(lengths), statistics.median(lengths), max(lengths), 'reverse', reverse)
    print('soft clips', soft, 'bp, edits', edits, 'aligned query bp', bases - soft,
          'edits/aligned query bp', edits / (bases - soft))
    print('QUAL bases', qualities, 'mean Q', qsum / qualities if qualities else 'n/a')
    if label == 'sr':
        files.append('mates.fa')
    for filename in files:
        path = tmp / filename
        print(label, filename, sha(path.read_bytes()))
        path.replace(out / filename)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('label', nargs='?', choices=BAMS, help='default: both datasets')
    args = parser.parse_args()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUTPUT) as directory:
        ref = b''.join(reference())
        for label in ([args.label] if args.label else BAMS):
            save(label, Path(directory), ref)
