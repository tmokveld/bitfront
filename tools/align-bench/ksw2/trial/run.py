"""Map real reads with minimap2, replacing only its first-pass gap fills.

  sample LABEL     draw reads from public BAMs at random genome positions
  build REF.fa     build stock and patched mappers, then a k19w19 index of REF.fa
  compare LABEL    check every fill, then compare the output with stock
  time LABEL       alternate the solvers over blocks of reads in one process

Work stays under tools/align-bench/target/fill-trial. Build on the host under
test and leave it idle for `time`, which uses one mapping thread.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import os
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import random
import re
import shutil
from statistics import median
import subprocess as sp
import sys
import tempfile

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
WORK = BENCH / 'target/fill-trial'
SOLVERS = ('ksw', 'equal', 'bitfront')
PRESETS = {'hifi': 'map-hifi', 'hq': 'lr:hq'}
BLOCKS = 8
SITES = 20  # per block
READS = 10  # per site
WIDTH = 20_000
COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')
BAMS = {
    # HG002 Revio HiFi. Pass --bam for a local copy of this public run.
    'hifi': 'https://downloads.pacbcloud.com/public/revio/2022Q4/HG002-rep1/analysis/'
            'HG002.m84011_220902_175841_s1.GRCh38.bam',
    # GM19038 R10.4.1, Dorado 0.8.1 sup.
    'hq': 'https://1000g-ont.s3.amazonaws.com/PROCESSED_DATA/ALIGNED_TO_HG38/MINIMAP2_ALIGNED_BAMS/'
          'GM19038-ONT-hg38-R10-LSK114-dorado081_sup_5mCG_5hmCG_v500.phased.bam',
}


def sites(bam, bai):
    """Uniform positions over chr1-22 and X, in blocks spread over the genome."""
    header = sp.check_output(['samtools', 'view', '-H', bam], text=True, cwd=bai.parent)
    names = {f'chr{i}' for i in [*range(1, 23), 'X']}
    found = dict(re.findall(r'SN:(\S+)\tLN:(\d+)', header))
    chroms = [(c, int(n)) for c, n in found.items() if c in names]
    rng = random.Random('bitfront-fill-trial-1')
    total = sum(n for _, n in chroms)
    picks = []
    while len(picks) < BLOCKS * SITES:
        at = rng.randrange(total)
        for chrom, n in chroms:
            if at < n:
                break
            at -= n
        if at + WIDTH <= n:
            picks.append((chrom, at))
    return [picks[i::BLOCKS] for i in range(BLOCKS)]


def draw(bam, bai, picks):
    regions = [f'{c}:{at + 1}-{at + WIDTH}' for c, at in picks]
    # Primary records keep all bases. No filter on length, quality or edits.
    lines = sp.run(['samtools', 'view', '-F', '0x904', '-M', '-X', bam, bai, *regions],
                   stdout=sp.PIPE, text=True, check=True, cwd=bai.parent).stdout.splitlines()
    pools = {pick: {} for pick in picks}
    for line in lines:
        name, flag, chrom, pos, _, cigar, _, _, _, seq = line.split('\t', 10)[:10]
        if 'H' in cigar or seq == '*':
            raise SystemExit(f'incomplete primary record {name}')
        for c, at in picks:
            if c == chrom and at <= int(pos) - 1 < at + WIDTH:
                pools[c, at][name] = seq.translate(COMPLEMENT)[::-1] if int(flag) & 16 else seq
    out = []
    for pool in pools.values():
        out += sorted(pool.items(), key=lambda r: hashlib.sha256(r[0].encode()).digest())[:READS]
    return out


def sample(label, bam):
    dest = WORK / label
    dest.mkdir(parents=True, exist_ok=True)
    bam = bam or BAMS[label]
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        bai = Path(tmp) / 'reads.bai'
        if '://' in bam:
            sp.run(['curl', '-fsS', '--max-time', '120', '-o', bai, bam + '.bai'], check=True)
        else:
            shutil.copyfile(bam + '.bai', bai)
        with ThreadPoolExecutor(BLOCKS) as pool:
            blocks = list(pool.map(lambda picks: draw(bam, bai, picks), sites(bam, bai)))
    names, lengths = set(), []
    for i, block in enumerate(blocks):
        block = [r for r in block if r[0] not in names]
        names.update(name for name, _ in block)
        lengths += [len(seq) for _, seq in block]
        (dest / f'{i}.fa').write_text(''.join(f'>{name}\n{seq}\n' for name, seq in block))
    info = dict(source=bam, reads=len(lengths), bases=sum(lengths), median=median(lengths), longest=max(lengths),
                sha256={f'{i}.fa': digest(dest / f'{i}.fa') for i in range(BLOCKS)})
    (dest / 'sample.json').write_text(json.dumps(info, indent=2) + '\n')
    print({k: v for k, v in info.items() if k != 'sha256'})


def digest(path):
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def build(reference):
    spec = importlib.util.spec_from_file_location('capture', HERE.parent / 'capture/run.py')
    capture = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(capture)
    WORK.mkdir(parents=True, exist_ok=True)
    target = WORK / 'cargo'
    sp.run(['cargo', 'build', '--release', '--locked', '--manifest-path', HERE / 'fill/Cargo.toml'], check=True,
           env={**os.environ, 'RUSTFLAGS': '-C target-cpu=native', 'CARGO_TARGET_DIR': str(target)})
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        tmp = Path(tmp)
        make, info = capture.export(tmp)
        sp.run(make, cwd=tmp, check=True)
        shutil.copy2(tmp / 'minimap2', WORK / 'stock')
        for name in ('fill.c', 'fill.h'):
            shutil.copyfile(HERE / name, tmp / name)
        sp.run(['patch', '-s', '-p1', '-F0', '-i', HERE / 'minimap2.patch'], cwd=tmp, check=True)
        # Rebuild whatever the patch touched, even with coarse timestamps.
        for name in ('align.o', 'main.o', 'libminimap2.a', 'minimap2'):
            (tmp / name).unlink()
        libs = f'LIBS=fill.o {target / "release/libbf_fill.a"} -lm -lz -lpthread' + (
            '' if sys.platform == 'darwin' else ' -ldl')
        sp.run([*make[:-1], 'fill.o'], cwd=tmp, check=True)
        sp.run([*make, libs], cwd=tmp, check=True)
        shutil.copy2(tmp / 'minimap2', WORK / 'trial')
    git = ['git', '-C', str(BENCH)]
    info.update(bitfront=sp.check_output([*git, 'rev-parse', 'HEAD'], text=True).strip(),
                dirty=sp.check_output([*git, 'status', '--porcelain', '-uno'], text=True).splitlines(),
                rustc=sp.check_output(['rustc', '-V'], text=True).strip(), reference=str(reference),
                stock=digest(WORK / 'stock'), trial=digest(WORK / 'trial'))
    (WORK / 'build.json').write_text(json.dumps(info, indent=2) + '\n')
    index = WORK / 'ref.mmi'
    if not index.exists():
        # map-hifi and lr:hq use the same minimizers.
        part = index.with_suffix('.part')
        sp.run([WORK / 'stock', '-x', 'map-hifi', '-t', '6', '-d', part, reference], check=True, stderr=sp.DEVNULL)
        part.rename(index)


def run(binary, label, files, out, threads=1, solver='', stats=False):
    env = {k: v for k, v in os.environ.items() if not k.startswith('MM_FILL')}
    env.update({'MM_FILL': solver} if solver else {}, **({'MM_FILL_STATS': '1'} if stats else {}))
    with open(out, 'wb') as f:
        p = sp.run([WORK / binary, '-x', PRESETS[label], '-c', '-t', str(threads), WORK / 'ref.mmi', *files],
                   env=env, stdout=f, stderr=sp.PIPE, text=True)
    if p.returncode:
        raise SystemExit(p.stderr)
    marks = [float(t) for t in re.findall(r'worker_pipeline::([\d.]+)\*', p.stderr)]
    ready, = re.findall(r'mm_idx_stat::([\d.]+)\*', p.stderr)[-1:]
    line = re.search(r'FILL_STATS (.*)', p.stderr)
    counts = {k: int(v) for k, v in (kv.split('=') for kv in line[1].split())} if line else {}
    return [b - a for a, b in zip([float(ready), *marks], marks)], counts


def records(path):
    reads = {}
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        tags = {t[:2]: t[5:] for t in f[12:]}
        reads.setdefault(f[0], []).append(dict(
            line=line, place=(*f[2:6], *f[7:9]), mapq=int(f[11]), kind=tags['tp'], cigar=tags['cg'],
            score=int(tags['AS']), edits=int(tags['NM'])))
    return reads


def differ(stock, trial):
    """Name the first level at which two sets of records for a read part."""
    if [r['line'] for r in stock] == [r['line'] for r in trial]:
        return 'identical'
    main = [[r for r in rows if r['kind'] == 'P'] for rows in (stock, trial)]
    if len(main[0]) != len(main[1]):
        return 'primary pieces'
    for key in ('place', 'score', 'mapq', 'edits', 'cigar'):
        if [r[key] for r in main[0]] != [r[key] for r in main[1]]:
            return f'primary {key}'
    return 'secondary or other tags'


def compare(label, out):
    files = [WORK / label / f'{i}.fa' for i in range(BLOCKS)]
    # The counters are not shared between threads, so counted runs use one.
    jobs = {'stock': ('stock', 4, ''), 'ksw': ('trial', 4, 'ksw'), 'equal': ('trial', 4, 'equal'),
            'bitfront': ('trial', 4, 'bitfront'), 'counted': ('trial', 1, 'ksw'), 'checked': ('trial', 1, 'check')}
    paf = {name: out / f'{label}-{name}.paf' for name in jobs}

    def job(name):
        binary, threads, solver = jobs[name]
        return run(binary, label, files, paf[name], threads, solver, threads == 1)[1]
    # Three whole-genome indexes in memory at once.
    with ThreadPoolExecutor(3) as pool:
        counts = dict(zip(jobs, pool.map(job, jobs)))
    checked = counts['checked']
    for name, same in dict(ksw='stock', equal='stock', counted='stock', checked='bitfront').items():
        assert digest(paf[name]) == digest(paf[same]), f'{name} differs from {same}'
    assert checked['wrong'] == 0 and checked['taken'] > 0
    stock, trial = records(paf['stock']), records(paf['bitfront'])
    kinds = Counter(differ(stock.get(n, []), trial.get(n, [])) for n in stock.keys() | trial.keys())
    result = dict(label=label, mapped=len(stock), reads=dict(kinds), checked=checked, ksw=counts['counted'])
    (out / f'{label}-compare.json').write_text(json.dumps(result, indent=2) + '\n')
    for name in ('ksw', 'equal', 'counted', 'checked'):
        paf[name].unlink()
    print(json.dumps(result, indent=2))


def clock(label, out, rounds):
    files = [WORK / label / f'{i}.fa' for i in range(BLOCKS)]
    # Each block meets the solvers back to back, in a rotating order.
    plan = [(r, i, SOLVERS[(r + i + k) % 3]) for r in range(rounds) for i in range(BLOCKS) for k in range(3)]
    times, _ = run('trial', label, [files[0], *(files[i] for _, i, _ in plan)], out / 'time.paf',
                   solver=','.join(['ksw', *(s for _, _, s in plan)]))
    # The unpatched mapper needs its own process, after the others.
    stock = run('stock', label, [files[0], *files * rounds], out / 'time.paf')[0][1:]
    (out / 'time.paf').unlink()
    assert len(times) == len(plan) + 1, 'a block took more than one batch'
    with open(out / f'{label}-time.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['round', 'block', 'solver', 'seconds'])
        w.writerows([*job, f'{t:.3f}'] for job, t in zip(plan, times[1:]))
    seen = {}
    for (_, i, solver), t in zip(plan, times[1:]):
        seen.setdefault((solver, i), []).append(t)
    mid = {k: median(v) for k, v in seen.items()}
    base = sum(mid['ksw', i] for i in range(BLOCKS))
    for solver in SOLVERS:
        each = [mid['ksw', i] / mid[solver, i] for i in range(BLOCKS)]
        total = sum(mid[solver, i] for i in range(BLOCKS))
        noise = max((max(seen[solver, i]) - min(seen[solver, i])) / mid[solver, i] for i in range(BLOCKS))
        print(f'{label} {solver:8} {total:7.3f} s  {base / total:.3f}x  blocks {min(each):.3f}-{max(each):.3f}'
              f'  widest repeat {noise:.1%}')
    total = sum(median(stock[i::BLOCKS]) for i in range(BLOCKS))
    print(f'{label} stock    {total:7.3f} s  separate process, {base / total:.3f}x')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('command', choices=['sample', 'build', 'compare', 'time'])
    p.add_argument('what', help='LABEL (hifi or hq), or the reference FASTA for build')
    p.add_argument('--bam', help='sample: read this BAM instead of the public URL')
    p.add_argument('--out', type=Path, default=WORK / 'results')
    p.add_argument('--rounds', type=int, default=3)
    a = p.parse_args()
    if a.command == 'build':
        return build(Path(a.what).resolve())
    if a.what not in PRESETS:
        p.error(f'choose from {", ".join(PRESETS)}')
    a.out.mkdir(parents=True, exist_ok=True)
    if a.command == 'sample':
        sample(a.what, a.bam)
    elif a.command == 'compare':
        compare(a.what, a.out)
    else:
        clock(a.what, a.out, a.rounds)


if __name__ == '__main__':
    main()
