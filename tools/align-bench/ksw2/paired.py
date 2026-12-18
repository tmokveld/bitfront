"""Build per-request comparisons with the existing KSW2 panel and heap probe.

Copies the locked bench manifest and adds a renamed source-only dependency per
control. No benchmark feature, mutable switch or native code in the library.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess as sp
import sys
import tempfile

from run import BENCH, COHORTS, FLAGS, LENGTHS, MM, PIN, ROOT, TARGET, command

BASE = 'ff6cafc7842b7d21fd2f2d14b1241920ed20539c'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def describe(root):
    files = [root / 'Cargo.toml', *sorted((root / 'src').rglob('*.rs'))]
    return {str(p.relative_to(root)): sha(p) for p in files if not p.name.startswith('._')}


def project(directory, extras, controls):
    # Use the same source and dependency versions as the regular KSW2 build.
    # Match revisions.py: Cargo cannot lock two path packages of the same
    # name and version, so give each control a distinct package name.
    for name in ('build.rs', 'heap.c'):
        shutil.copyfile(BENCH / name, directory / name)
    (directory / 'src').symlink_to(BENCH / 'src', target_is_directory=True)
    (directory / 'target').mkdir()
    (directory / 'target' / MM.name).symlink_to(MM, target_is_directory=True)
    archive = directory / 'baseline.tar'
    sp.run(['git', '-C', ROOT, 'archive', '-o', archive, '--prefix=baseline/', BASE,
            'Cargo.toml', 'src'], check=True)
    sp.run(['tar', '-xf', archive, '-C', directory], check=True)
    sources = {'current': ROOT, 'release': directory / 'baseline'}
    if controls:
        from backends import generate
        sources.update(generate(ROOT, directory, controls))
    for arg in extras:
        key, path = arg.split('=', 1)
        if not re.fullmatch('[a-z][a-z0-9_]*', key) or key in sources:
            raise ValueError(f'Invalid or duplicate source label {key}')
        sources[key] = Path(path).resolve(strict=True)
    hashes = {k: describe(p) for k, p in sources.items()}
    manifest = (BENCH / 'Cargo.toml').read_text()
    manifest = manifest.replace('[package]', '[package]\nautolib = false')
    manifest = manifest[:manifest.index('[lib]')] + '''
[[bin]]
name = "paired"
path = "src/ksw2/paired.rs"
bench = false

''' + manifest[manifest.index('[features]'):]
    manifest = manifest.replace('path = "../.."', f'path = {json.dumps(str(ROOT))}')
    lock = (BENCH / 'Cargo.lock').read_text()
    section = lock.split('[[package]]\nname = "bitfront"\n', 1)[1].split('[[package]]', 1)[0]
    controls = ['current => bitfront']
    for label, path in sources.items():
        if label == 'current':
            continue
        package = f'bf_{label}'
        copy = directory / package
        copy.mkdir()
        (copy / 'src').symlink_to(path / 'src', target_is_directory=True)
        (copy / 'Cargo.toml').write_text((path / 'Cargo.toml').read_text().replace(
            'name = "bitfront"', f'name = "{package}"', 1))
        manifest = manifest.replace('[dependencies]\n',
            f'[dependencies]\n{package} = {{ path = "{package}", default-features = false }}\n')
        lock = lock.replace(' "bitfront",\n', f' "bitfront",\n "{package}",\n', 1)
        lock += f'\n[[package]]\nname = "{package}"\n{section}'
        controls.append(f'{label} => {package}')
    exclude = [f'bf_{k}' for k in sources if k != 'current']
    manifest = manifest.replace('[workspace]', f'[workspace]\nexclude = {json.dumps(exclude)}')
    (directory / 'Cargo.toml').write_text(manifest)
    (directory / 'Cargo.lock').write_text(lock)
    (directory / 'workers.rs').write_text('workers!(' + ', '.join(controls) + ');\n')
    return hashes


def build(out, extras, controls):
    if command('git', '-C', MM, 'rev-parse', 'HEAD') != PIN:
        raise SystemExit('run ksw2/run.py build with minimap2 v2.31 first')
    out.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory(dir=TARGET, prefix='paired-') as temp:
        directory = Path(temp)
        sources = project(directory, extras, controls)
        cmd = ['cargo', 'build', '--profile', 'bench', '--manifest-path', str(directory / 'Cargo.toml'), '--locked',
               '--features', 'ksw2', '--bin', 'paired',
               '--message-format=json-render-diagnostics']
        reports = command(*cmd)
        binary, = [Path(d['executable']) for d in map(json.loads, reports.splitlines())
                   if d.get('executable') and d['target']['name'] == 'paired']
        dest = out / 'paired'
        shutil.copy2(binary, dest)
        for name in ('Cargo.lock', 'Cargo.toml', 'workers.rs'):
            shutil.copyfile(directory / name, out / name)
    compiler = os.getenv('CC', 'cc')
    manifests = [BENCH / f for f in ('Cargo.toml','Cargo.lock','build.rs','heap.c')]
    implementations = [*sorted((BENCH / 'src').rglob('*.rs')), *sorted((BENCH / 'ksw2').glob('*.py'))]
    runner_sources = {str(p.relative_to(BENCH)): sha(p) for p in manifests+implementations if not p.name.startswith('._')}
    cpu = (command('sysctl', 'machdep.cpu.brand_string', 'hw.memsize', 'hw.ncpu')
           if sys.platform == 'darwin' else command('lscpu'))
    env = {k: os.getenv(k) for k in [*FLAGS, 'CC', 'CXX', 'CFLAGS', 'CXXFLAGS',
        'RUSTUP_TOOLCHAIN', 'SLURM_JOB_ID', 'SLURM_CPUS_PER_TASK', 'SLURM_MEM_PER_NODE']}
    meta = dict(platform=platform.platform(), node=platform.node(), cpu=cpu, command=cmd,
                flags=env, release=BASE, minimap2=PIN, args=sys.argv,
                git=command('git', '-C', ROOT, 'rev-parse', 'HEAD'),
                status=command('git', '-C', ROOT, 'status', '--short'),
                sources=sources, benchmark=runner_sources, python=sys.version, rustc=command('rustc', '-vV'), cargo=command('cargo', '-V'),
                cc=command(compiler, '--version'), cmake=command('cmake', '--version'),
                features=command('rustc', '--print', 'cfg', *os.environ['RUSTFLAGS'].split()),
                runner=str(dest), sha256=sha(dest), lock=sha(out / 'Cargo.lock'))
    (out / 'build.json').write_text(json.dumps(meta, indent=2) + '\n')


def run(args):
    runner = args.build.resolve() / 'paired'
    build_meta = json.loads((runner.parent / 'build.json').read_text())
    if sha(runner) != build_meta['sha256']:
        raise SystemExit('runner checksum mismatch')
    os.environ['RUSTFLAGS'] = build_meta['flags']['RUSTFLAGS']
    if args.measure == 'tail' and args.mode == 'replay':
        raise SystemExit('tail requires synth or panel')
    if args.mode != 'synth' and (args.rates or args.seeds):
        raise SystemExit('rates and seeds apply only to the synthetic sweep')
    if args.mode == 'panel' and not args.keys:
        raise SystemExit('pass at least one custom panel name')
    path = args.out.resolve()
    path.mkdir(parents=True, exist_ok=False)
    keys = args.keys or (COHORTS if args.mode == 'replay' else list(map(str, LENGTHS)))
    for key in keys:
        if not re.fullmatch(r'[a-zA-Z0-9_+-]+', key):
            raise ValueError(f'invalid panel name {key}')
        source = args.inputs.resolve() / f'{key}.tsv'
        cmd = [str(runner), args.mode, str(path), key, str(source), args.engines, args.tasks,
               str(args.us), args.order, args.measure, args.large, args.rates, args.seeds]
        meta = dict(command=cmd, binary=sha(runner), input=sha(source) if source.is_file() else None,
                    env={k: os.getenv(k) for k in FLAGS}, timeout=args.timeout)
        record = path / f'{key}.json'
        record.write_text(json.dumps(meta, indent=2) + '\n')
        print(key, flush=True)
        timer = ['-l'] if sys.platform == 'darwin' else ['-v']
        with (path / f'{key}.log').open('w') as log, sp.Popen(
                ['/usr/bin/time', *timer, *cmd], start_new_session=True, stderr=log) as p:
            try:
                meta['exit'] = p.wait(timeout=args.timeout)
            except sp.TimeoutExpired:
                import signal
                os.killpg(p.pid, signal.SIGKILL)
                p.wait()
                meta['exit'] = 'timeout'
        record.write_text(json.dumps(meta, indent=2) + '\n')
        if meta['exit']:
            raise SystemExit(f'{key}: {meta["exit"]} (see {log.name})')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='mode', required=True)
    b = commands.add_parser('build')
    b.add_argument('build', type=Path)
    b.add_argument('--variant', action='append', default=[], metavar='NAME=CHECKOUT')
    b.add_argument('--controls', choices=['force', 'diagnose'],
                   help='generate isolated wave and grid controls, optionally with instrumented copies')
    b.add_argument('--flags', default=FLAGS['RUSTFLAGS'])
    for mode in ['replay', 'synth', 'panel']:
        p = commands.add_parser(mode)
        p.add_argument('build', type=Path)
        p.add_argument('out', type=Path)
        p.add_argument('keys', nargs='*')
        p.add_argument('--inputs', type=Path, default=Path.cwd())
        p.add_argument('--engines', default='release,current,ksw,mapper,wfa')
        p.add_argument('--tasks', default='path' if mode == 'replay' else 'score,path')
        p.add_argument('--us', type=int, default=25 if mode == 'replay' else 100)
        p.add_argument('--timeout', type=int, default=600)
        p.add_argument('--order', choices=['forward', 'reverse'], default='forward')
        p.add_argument('--large', default='', metavar='ENGINES',
                       help='lift budgets for named engines including KSW paths (up to 3G cells, 64-bit, allow 24 GiB)')
        p.add_argument('--rates', default='', help='select synthetic rates in basis points, comma separated')
        p.add_argument('--seeds', default='', help='select synthetic seeds, comma separated')
        p.add_argument('--measure', choices=['time', 'heap', 'tail', 'fresh', 'check', 'profile'], default='time')
    args = parser.parse_args()
    os.environ.update({**FLAGS, 'CARGO_TARGET_DIR': os.getenv('CARGO_TARGET_DIR', str(TARGET))})
    if args.mode == 'build':
        os.environ['RUSTFLAGS'] = args.flags
        build(args.build.resolve(), args.variant, args.controls)
    else:
        run(args)


if __name__ == '__main__':
    main()
