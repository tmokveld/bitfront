"""Capture minimap2 calls once, then time six balanced rounds with tracing off.

Each CSV row has three fresh processes in the indicated order. baseline_ns is
untouched minimap2; map_only_process_ns and map_only_ns are whole-process and
mapping-region controls with no call instrumentation. process_ns and map_ns
are the corresponding times with per-call clocks enabled. The mapping region
spans mm_map_file[_frag], including read I/O and PAF generation but excluding
index construction/destruction, option updates and the final stdout flush.
All times are elapsed nanoseconds. PAF hashing is outside all measured regions.

pair_ns sums fill, retry, left, right and inversion (extd2/extz2). ksw_ns adds
splice, splice_sr and the three ll_* categories (each counts and times a
qinit + i16 pair). canonical_fill is an overlapping subset of fill: full
non-dropped flag-8 ACGT calls with a score and CIGAR, not retries or extensions.
The first pass still counts if followed by a retry. dropped counts extd2/extz2
only. ungapped and skipped are shortcuts and size-cap skips, not kernel calls.
"""

import argparse
import csv
import hashlib
import itertools
import os
import shlex
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
TARGET = HERE.parents[1] / "target"
UPSTREAM = TARGET / "minimap2-2.31"
COMMIT = "3c28777e7e2dcc90f825de1b9f17a89cca7d4452"
PRESETS = {"sr": "sr", "hifi": "map-hifi", "hq": "lr:hq", "ont": "map-ont"}
MODES = ("baseline", "map_only", "calls")


def export(work):
    """Unpack the pinned sources and return this host's make command."""
    git = ["git", "-C", UPSTREAM]
    head = subprocess.check_output(git + ["rev-parse", "HEAD"], text=True).strip()
    if head != COMMIT:
        raise SystemExit(f"Expected minimap2 v2.31 {COMMIT} at {UPSTREAM}, got {head}")
    archive = work / "source.tar"
    subprocess.run(git + ["archive", "-o", archive, COMMIT], check=True)
    subprocess.run(["tar", "-xf", archive], cwd=work, check=True)

    # Python can run under Rosetta even when make and cc target native ARM.
    cc = os.environ.get("CC", "cc")
    target = subprocess.check_output([*shlex.split(cc), "-dumpmachine"], text=True)
    machine = target.strip().split("-", 1)[0].lower()
    if machine in ("arm64", "aarch64"):
        # Command-line CFLAGS replace upstream's +=, so repeat its AArch64 flags.
        cpu, flags = "aarch64=1", "-mcpu=native -D_FILE_OFFSET_BITS=64 -fsigned-char"
    elif machine in ("x86_64", "amd64"):
        # The upstream non-dispatch rule compiles *_sse.c directly, without
        # KSW_SSE2_ONLY. __SSE4_1__ selects the SSE4.1 code in these sources.
        cpu, flags = "sse2only=1", "-march=native -msse4.1"
    else:
        raise SystemExit(f"Unsupported CPU: {machine}")
    cflags = f"-O3 -Wall {flags}"
    make = ["make", "-s", "-j4", cpu, f"CC={cc}", f"CFLAGS={cflags}", "minimap2"]
    compiler = subprocess.check_output([*shlex.split(cc), "--version"], text=True).splitlines()[0]
    return make, dict(commit=COMMIT, arch=machine, compiler=compiler, make_flags=f"{cpu} CFLAGS={cflags}")


def build(work):
    make, info = export(work)
    subprocess.run(make, cwd=work, check=True)
    (work / "minimap2").rename(work / "baseline")

    for name in ("capture.c", "capture.h"):
        shutil.copyfile(HERE / name, work / name)
    subprocess.run(["patch", "-s", "-p1", "-F0", "-i", HERE / "minimap2.patch"], cwd=work, check=True)
    # Keep the pristine mapping library for the region-only control. Force
    # changed objects to rebuild even on coarse-timestamp filesystems.
    (work / "main.o").unlink()
    subprocess.run(make + ["-o", "libminimap2.a"], cwd=work, check=True)
    (work / "minimap2").rename(work / "map_only")
    (work / "align.o").unlink()
    (work / "libminimap2.a").unlink()
    subprocess.run(make, cwd=work, check=True)
    (work / "minimap2").rename(work / "calls")
    return info


def invoke(work, mode, args, trace=None):
    env = os.environ.copy()
    env.pop("MM_BENCH_TSV", None)
    if trace is not None:
        env["MM_BENCH_TSV"] = str(trace)
    command = [work / mode, *args]
    with tempfile.TemporaryFile(dir=work) as paf, tempfile.TemporaryFile(dir=work) as log:
        start = time.perf_counter_ns()
        status = subprocess.run(command, env=env, stdout=paf, stderr=log)
        elapsed = time.perf_counter_ns() - start
        log.seek(0)
        stderr = log.read().decode(errors="replace")
        if status.returncode:
            raise SystemExit(f"{mode} exited {status.returncode}:\n{stderr}")
        paf.seek(0)
        digest = hashlib.sha256()
        while block := paf.read(1 << 20):
            digest.update(block)
    stats = {}
    if mode != "baseline":
        line, = (line for line in stderr.splitlines() if line.startswith("KSW_TIMES "))
        stats = {key: int(value) for key, value in (item.split("=") for item in line.split()[1:])}
    return elapsed, digest.hexdigest(), stats


def counts(stats):
    return {key: value for key, value in stats.items() if not key.endswith("_ns")}


def capture(label, outdir, reference, queries):
    preset = PRESETS[label]
    args = ["-x", preset, "-c", "-t1", reference, *queries]
    outdir.mkdir(parents=True, exist_ok=True)
    with (tempfile.TemporaryDirectory(dir=TARGET, prefix="ksw-capture-") as tmp,
          tempfile.TemporaryDirectory(dir=outdir) as staging):
        work = Path(tmp)
        build_info = build(work)
        trace = Path(staging) / f"{label}.tsv"
        timings = Path(staging) / f"{label}-times.csv"
        _, expected, observed = invoke(work, "calls", args, trace)
        expected_counts = counts(observed)
        rows = []
        # Run each executable once unmeasured, then all six permutations.
        for rep, order in enumerate(itertools.chain([MODES], itertools.permutations(MODES))):
            row = dict(label=label, preset=preset, rep=rep, order="/".join(order))
            for mode in order:
                elapsed, digest, stats = invoke(work, mode, args)
                if digest != expected:
                    raise SystemExit(f"PAF differs from capture: {label} {mode} round {rep}")
                if mode == "baseline":
                    row["baseline_ns"] = elapsed
                elif mode == "map_only":
                    if any(counts(stats).values()):
                        raise SystemExit("Call instrumentation present in region-only control")
                    row.update(map_only_process_ns=elapsed, map_only_ns=stats["map_ns"])
                else:
                    if counts(stats) != expected_counts:
                        raise SystemExit(f"Call counts differ from capture: {label} round {rep}")
                    row.update(process_ns=elapsed, **stats)
            if rep:
                rows.append(dict(row, paf_sha256=expected, **build_info))
        with timings.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        for path in (trace, timings):
            path.replace(outdir / path.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("label", choices=PRESETS)
    parser.add_argument("outdir", type=Path)
    args = parser.parse_args()
    data = TARGET / "ksw-data" / args.label
    queries = [data / "reads.fa"]
    if (data / "mates.fa").is_file():
        queries.append(data / "mates.fa")
    capture(args.label, args.outdir, data / "ref.fa", queries)


if __name__ == "__main__":
    main()
