"""Build on the host under test; run each length/cohort in a fresh process."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import signal
import subprocess as sp
import sys

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
ROOT = BENCH.parents[1]
TARGET = BENCH / 'target'
MM = TARGET / 'minimap2-2.31'
PIN = '3c28777e7e2dcc90f825de1b9f17a89cca7d4452'
BINARY = TARGET / 'ksw-runner'
LENGTHS = [16, 32, 64, 128, 256, 512, 1000, 2000, 5000, 10000, 20000, 50000]
COHORTS = ['sr', 'hifi', 'hq', 'ont']
FLAGS = dict(RUSTFLAGS='-C target-cpu=native -C force-frame-pointers=yes',
             CARGO_PROFILE_BENCH_DEBUG='1', RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1',
             OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', CARGO_TARGET_DIR=str(TARGET))


def command(*args):
    return sp.check_output(args, text=True).strip()


def fetch():
    if not MM.exists():
        sp.run(['git', 'clone', '--depth', '1', '--branch', 'v2.31',
                'https://github.com/lh3/minimap2.git', MM], check=True)
    if command('git', '-C', MM, 'rev-parse', 'HEAD') != PIN:
        raise SystemExit(f'Expected minimap2 {PIN} in {MM}')


def build():
    fetch()
    artifacts = command('cargo', 'bench', '--manifest-path', BENCH / 'Cargo.toml', '--locked',
                        '--features', 'ksw2', '--bench', 'ksw2', '--no-run', '--message-format=json-render-diagnostics')
    executable, = [Path(a['executable']) for a in map(json.loads, artifacts.splitlines())
                   if a.get('executable') and a['target']['name'] == 'ksw2']
    shutil.copy2(executable, BINARY)
    # The Python driver can itself run under Rosetta. Use the compiler target,
    # not the architecture of the process orchestrating the experiment.
    target = command(os.environ.get('CC','cc'), '-dumpmachine')
    arm = target.split('-')[0] in ('arm64', 'aarch64')
    cpu = command('sysctl', 'machdep.cpu.brand_string', 'hw.memsize', 'hw.ncpu') if sys.platform == 'darwin' else command('lscpu')
    lock = (BENCH / 'Cargo.lock').read_text()
    info = dict(driver_platform=platform.platform(), native_target=target, cpu=cpu,
                bitfront=command('git','-C',ROOT,'rev-parse','HEAD'),
                minimap2=PIN, rustc=command('rustc','-Vv'), cargo=command('cargo','-V'),
                cc=command(os.environ.get('CC','cc'),'--version'), cmake=command('cmake','--version'),
                python=sys.version, env={**FLAGS, **{k:os.getenv(k) for k in ('CC','CFLAGS','CXX','CXXFLAGS','MACOSX_DEPLOYMENT_TARGET')}},
                rust_features=command('rustc','--print','cfg','-Ctarget-cpu=native').splitlines(),
                ksw_cflags='-O3 -DHAVE_KALLOC ' + ('-mcpu=native -fsigned-char -DKSW_SSE2_ONLY -D__SSE2__ -Isse2neon' if arm else '-march=native -msse4.1'),
                wfa=sorted({line for line in lock.splitlines() if 'rust-wfa2?' in line}),
                lock_sha256=hashlib.sha256(lock.encode()).hexdigest(),
                runner_sha256=hashlib.sha256(BINARY.read_bytes()).hexdigest())
    BINARY.with_suffix('.json').write_text(json.dumps(info, indent=2)+'\n')


def run_case(mode, out, key):
    print(mode, key, flush=True)
    if mode == 'replay':
        sp.run([sys.executable, HERE/'capture/run.py',key,out], check=True, cwd=ROOT)
    with sp.Popen([BINARY, mode, out, str(key)], start_new_session=True) as p:
        try:
            rc = p.wait(timeout=180)
        except sp.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            p.wait()
            rc = 'timeout'
    status = out / 'raw' / f'{key}.json'
    status.write_text(json.dumps({'key':key, 'mode':mode, 'exit':rc})+'\n')
    if rc:
        raise SystemExit(f'{mode} {key}: {rc} (partial rows not suitable for analysis)')


def profile(out):
    for engine in ['bf','mapper']:
        for rate in [100,1500]:
            dest = out / f'{engine}-{rate}.txt'
            cmd = [BINARY, 'profile',engine,str(rate)]
            if sys.platform == 'darwin':
                with sp.Popen(cmd) as worker:
                    target = json.loads(BINARY.with_suffix('.json').read_text())['native_target']
                    arch = ['arch','-arm64'] if target.startswith(('arm64','aarch64')) else []
                    sp.run([*arch,'sample',str(worker.pid),'2','1','-file',dest],check=True)
                    if not dest.read_text().split('Call graph:')[1].split('Total number in stack')[0].strip():
                        raise RuntimeError('sample returned an empty call graph')
                    if worker.wait():
                        raise SystemExit('profile target failed')
            else:
                record = TARGET / 'ksw-perf.data'
                sp.run(['perf','record','-o',record,'-F','997','-g','--',*cmd],check=True)
                dest.write_text(command('perf','report','--stdio','-i',record))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=['fetch','build','synth','replay','profile'])
    parser.add_argument('output',nargs='?',type=Path)
    parser.add_argument('keys',nargs='*')
    args = parser.parse_args()
    if args.mode == 'fetch':
        fetch()
        return
    os.environ.update(FLAGS)
    if args.mode == 'build':
        build()
        return
    if not args.output or not BINARY.exists():
        parser.error('run build first, then specify an output directory')
    out = args.output.resolve()
    (out/'raw').mkdir(parents=True,exist_ok=True)
    meta = out/'environment.json'
    if meta.exists() and meta.read_bytes() != BINARY.with_suffix('.json').read_bytes():
        parser.error('different build; use a fresh output directory')
    shutil.copyfile(BINARY.with_suffix('.json'),meta)
    if args.mode == 'profile':
        profile(out)
        return
    choices = list(map(str,LENGTHS)) if args.mode == 'synth' else COHORTS
    for key in args.keys or choices:
        if key not in choices:
            parser.error(f'choose from {choices}')
        run_case(args.mode,out,key)


if __name__ == '__main__':
    main()
