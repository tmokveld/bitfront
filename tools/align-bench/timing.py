"""Time the working tree against any earlier revision, or compare their answers on random pairs."""

import argparse
import csv
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from math import exp, log, sqrt
from pathlib import Path
from statistics import median

BENCH = Path(__file__).resolve().parent
ROOT = BENCH.parents[1]
ROUNDS = 9
LEVELS = {"x86-64": "", "x86-64-v3": "avx2 fma bmi2", "x86-64-v4": "avx512f avx512bw avx512cd avx512dq avx512vl", "native": ""}


def git(*args):
    return subprocess.check_output(["git", "-C", ROOT, *args], text=True).strip()


def cpu():
    if sys.platform == "darwin":
        return subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip(), None
    # Virtual Arm machines often leave the model name out of /proc/cpuinfo.
    fields = dict(line.split(":", 1) for line in subprocess.check_output(["lscpu"], text=True).splitlines() if ":" in line)
    fields = {k.strip(): v.strip() for k, v in fields.items()}
    return fields.get("Model name", platform.machine()), set(fields.get("Flags", "").split())


def project(directory, base, swapped):
    """Export both revisions as crates `a` and `b`. `swapped` exchanges them.

    The crate name alone can change how the compiler inlines and lays out the
    same source, worth up to about 9%. Swapping the names cancels that.
    """
    files = ["Cargo.toml", "Cargo.lock", "src", "cli"]
    directory.mkdir()
    old, new = ("b", "a") if swapped else ("a", "b")
    # Fresh timestamps (tar -m, copyfile) make Cargo rebuild both crates. With
    # the originals it can reuse the build of another revision.
    archive = directory / "base.tar"
    subprocess.run(["git", "-C", ROOT, "archive", "-o", archive, f"--prefix={old}/", base, *files], check=True)
    subprocess.run(["tar", "-xmf", archive, "-C", directory], check=True)
    (directory / new).mkdir()
    for name in files:
        source, copy = ROOT / name, directory / new / name
        if source.is_dir():
            shutil.copytree(source, copy, copy_function=shutil.copyfile)
        else:
            shutil.copyfile(source, copy)
    for name in "ab":
        manifest = directory / name / "Cargo.toml"
        manifest.write_text(manifest.read_text().replace('name = "bitfront"', f'name = "bitfront-{name}"', 1))
    shutil.copyfile(BENCH / "Cargo.lock", directory / "Cargo.lock")
    shutil.copyfile(BENCH / "timing.rs", directory / "timing.rs")
    shutil.copyfile(BENCH / "src/workload.rs", directory / "workload.rs")
    (directory / "Cargo.toml").write_text('''[package]
name = "bitfront-timing"
version = "0.0.0"
edition = "2024"
publish = false

[workspace]
exclude = ["a", "b"]

[[bin]]
name = "timing"
path = "timing.rs"

[dependencies]
a_lib = { package = "bitfront-a", path = "a", default-features = false }
b_lib = { package = "bitfront-b", path = "b", default-features = false }

[profile.release]
lto = "thin"
codegen-units = 1
''')


def build(directory, level, target):
    env = dict(os.environ, RUSTFLAGS=f"-C target-cpu={level}")
    env["CARGO_TARGET_DIR"] = str(BENCH / "target/timing" / f"{level}-{directory.name}")
    command = ["cargo", "+1.91.1", "build", "--quiet", "--release", "--manifest-path", directory / "Cargo.toml"]
    if target:
        command += ["--target", target]
    subprocess.run(command, check=True, env=env)
    built = Path(env["CARGO_TARGET_DIR"], target or "", "release/timing")
    return shutil.copy(built, directory / f"timing-{level}")


def report(rows, levels):
    print("\n| Operation | Input |" + "".join(f" {level} base | new | new/base |" for level in levels))
    print("|---|---|" + "---:|---:|---:|" * len(levels))
    ratios, marks = defaultdict(list), 0
    for (op, label), found in rows.items():
        line = f"| {op} | {label} |"
        for level in levels:
            runs = found[level]
            sides = [median(new / base for side, base, new, _ in runs if side == s) for s in (0, 1)]
            ratio = sqrt(sides[0] * sides[1])
            ratios[level].append(ratio)
            slower, total = sum(run[3] for run in runs), ROUNDS * len(runs)
            mark = max(slower, total - slower) >= 0.9 * total and (min(sides) >= 1.03 or max(sides) <= 0.97)
            marks += mark
            text = f"**{ratio:.2f}**" if mark else f"{ratio:.2f}"
            if max(sides) / min(sides) >= 1.05:
                text += f" ({min(sides):.2f}–{max(sides):.2f})"
            line += f" {median(run[1] for run in runs):,.0f} | {median(run[2] for run in runs):,.0f} | {text} |"
        print(line)
    print("\nMedian ns per pair. Below 1 means the new code is faster. A range shows two builds that differ only in crate names.")
    print(f"{marks} changes (bold) are at least 3% in both builds and repeat in 90% of the rounds.")
    for level in levels:
        print(f"Geometric mean, {level}: {exp(sum(map(log, ratios[level])) / len(ratios[level])):.3f}")


def describe(directory, level, path):
    binary = Path(path)
    name = f"{binary.parent.name}-{level}"
    print(f"{name} sha256 {hashlib.sha256(binary.read_bytes()).hexdigest()}", flush=True)
    if sys.platform == "linux" and shutil.which("nm"):
        names = subprocess.check_output(["nm", "-n", "-S", "-C", binary], text=True).splitlines()
        (directory / f"{name}.symbols").write_text("".join(line + "\n" for line in names if "::grid::corridor::" in line))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", help="any commit, branch or tag with the 0.5 API or newer (default: newest release tag)")
    parser.add_argument("--cpu", action="append", choices=LEVELS, help="build for this CPU; repeat to compare several (default: native)")
    parser.add_argument("--target", help="Rust target to build and run, such as x86_64-apple-darwin")
    parser.add_argument("--pairs", type=int, default=12, help="pairs per input (default: %(default)s)")
    parser.add_argument("--launches", type=int, default=1, help="processes for each of the two builds per CPU, interleaved (default: %(default)s)")
    parser.add_argument("--only", default="", help='time only rows containing this text, such as "local score"')
    parser.add_argument("--check", type=int, metavar="SECONDS", help="compare answers on random pairs instead of timing")
    parser.add_argument("--seed", type=int, default=1, help="seed for --check (default: %(default)s)")
    parser.add_argument("--diagnostics", type=Path, help="keep launch samples and native same-source controls in this directory")
    args = parser.parse_args()
    if min(args.pairs, args.launches) < 1:
        parser.error("--pairs and --launches must be positive")
    base = args.base or git("tag", "--list", "v*", "--sort=-v:refname").split("\n")[0]
    if not base:
        parser.error("no release tag here; fetch the tags or pass --base")
    commit = git("rev-parse", "--verify", "--end-of-options", base + "^{commit}")
    model, flags = cpu()
    levels = []
    for level in args.cpu or ["native"]:
        missing = set(LEVELS[level].split()) - flags if flags is not None else ()
        if missing and not args.target:
            print(f"Skipped {level}: this CPU lacks {', '.join(sorted(missing))}.\n")
        else:
            levels.append(level)
    if not levels:
        raise SystemExit("No requested build runs on this CPU")
    dirty = " with uncommitted changes" if git("status", "--porcelain", "--untracked-files=no") else ""
    print(f"{git('rev-parse', '--short', 'HEAD')}{dirty} against {base} ({commit[:7]}) on {model}", flush=True)
    compiler = subprocess.check_output(["rustc", "+1.91.1", "--version"], text=True).strip()
    print(f"{compiler}, target {args.target or platform.machine()}, CPUs {', '.join(levels)}", flush=True)
    with tempfile.TemporaryDirectory(prefix="bitfront-timing-") as tmp:
        directories = [Path(tmp, name) for name in ("plain", "swapped")]
        if args.check is not None:
            directories.pop()
        for swapped, directory in enumerate(directories):
            project(directory, commit, swapped)
        keys = [(level, side) for level in levels for side in range(len(directories))]
        with ThreadPoolExecutor(2) as pool:
            builds = dict(zip(keys, pool.map(lambda key: build(directories[key[1]], key[0], args.target), keys)))
        if args.check is not None:
            for (level, _), binary in builds.items():
                print(f"\n{level}:", flush=True)
                subprocess.run([binary, "check", str(args.check), str(args.seed)], check=True)
            return
        samples = []
        if args.diagnostics:
            args.diagnostics.mkdir(parents=True, exist_ok=True)
            for level in levels:
                cfg = ["rustc", "+1.91.1", "-C", f"target-cpu={level}", "--print", "cfg"]
                features = subprocess.check_output(cfg, text=True).splitlines()
                print(level, " ".join(f for f in features if f.startswith("target_feature=")), flush=True)
            for (level, _), binary in builds.items():
                describe(args.diagnostics, level, binary)
            # Use fresh exports and build roots for both assignments of
            # the same production tree. Interleave these with the tag comparison.
            head = git("rev-parse", "HEAD")
            controls = [Path(tmp, name) for name in ("control-plain", "control-swapped")]
            for side, directory in enumerate(controls):
                project(directory, head, side)
            with ThreadPoolExecutor(2) as pool:
                for side, binary in enumerate(pool.map(lambda d: build(d, "native", args.target), controls)):
                    describe(args.diagnostics, "native", binary)
                    keys.append(("same-native", side))
                    builds["same-native", side] = binary
            levels.append("same-native")
        rows = defaultdict(lambda: defaultdict(list))
        for launch in range(args.launches):
            for level, side in keys if launch % 2 == 0 else keys[::-1]:
                out = subprocess.run([builds[level, side], "time", str(args.pairs), args.only, "ab"[side]],
                                     check=True, stdout=subprocess.PIPE, text=True, env=dict(os.environ, RAYON_NUM_THREADS="1")).stdout
                for row in csv.DictReader(out.splitlines(), delimiter="\t"):
                    if args.diagnostics:
                        samples.append(dict(launch=launch, cpu=level, baseline_crate="ab"[side], **row))
                    rows[row["operation"], row["input"]][level].append(
                        (side, float(row["base_ns"]), float(row["head_ns"]), int(row["slower_rounds"])))
        if not rows:
            raise SystemExit(f"No rows contain {args.only!r}")
        if args.diagnostics:
            with (args.diagnostics / "launches.tsv").open("w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=list(samples[0]), delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(samples)
        report(rows, levels)


if __name__ == "__main__":
    main()
