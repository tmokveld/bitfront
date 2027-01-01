"""Run every local check that a finished change needs, and report each one."""

import argparse
import os
import platform
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "target/check"
CARGO = ["cargo", "+1.91.1"]
LOCKED = ["--offline", "--locked"]


def steps(seconds, seed):
    machine, system = platform.machine(), platform.system()
    native = {"CC": "false", "CXX": "false"}
    x86 = {"Darwin": "x86_64-apple-darwin", "Linux": "x86_64-unknown-linux-gnu"}.get(system)
    # Rosetta runs AVX2 on Apple Silicon. Linux needs an x86 machine.
    runs_x86 = x86 and (machine == "x86_64" or system == "Darwin")
    timing = [sys.executable, "tools/align-bench/timing.py", "--check", str(seconds), "--seed", str(seed)]
    yield "proof inventory", [sys.executable, "tools/proofs.py", "check"], {}, None
    yield "proof checker fixtures", [sys.executable, "tools/test_proofs.py"], {}, None
    yield "release pins", [sys.executable, "tools/align-bench/revisions.py", "--check-pins"], {}, None
    yield "debug tests", [*CARGO, "test", *LOCKED], native, None
    yield "release tests", [*CARGO, "test", *LOCKED, "--release"], native, None
    yield "C library", [*CARGO, "test", *LOCKED, "--manifest-path", "bitfront-c/Cargo.toml", "--lib"], {}, None
    yield "WebAssembly build", [*CARGO, "check", *LOCKED, "--no-default-features", "--lib", "--target", "wasm32-wasip1"], {}, "wasm32-wasip1"
    if runs_x86:
        lib = [*CARGO, "test", *LOCKED, "--release", "--lib", "--target", x86]
        yield "AVX2 tests", lib, {"RUSTFLAGS": "-C target-cpu=x86-64-v3"}, x86
        yield "baseline x86 tests", lib, {"RUSTFLAGS": ""}, x86
    yield "graph benchmark", [sys.executable, "tools/align-bench/graph.py", "smoke", "--out", str(OUT / "graph")], {"CARGO_NET_OFFLINE": "true"}, None
    yield "random pairs, native", timing, {}, None
    if runs_x86:
        yield "random pairs, AVX2", [*timing, "--cpu", "x86-64-v3", "--target", x86], {}, x86


def run(step, installed):
    name, command, env, target = step
    if target and target not in installed:
        return name, "SKIPPED", 0, f"rustup target add --toolchain 1.91.1 {target}"
    slug = name.replace(",", "").replace(" ", "-").lower()
    log = OUT / f"{slug}.log"
    start = time.monotonic()
    with log.open("w") as file:
        code = subprocess.run(command, cwd=ROOT, stdout=file, stderr=subprocess.STDOUT,
                              env={**os.environ, "CARGO_TARGET_DIR": str(OUT / slug), **env}).returncode
    lines = log.read_text(errors="replace").splitlines()
    passed = sum(int(line.split("ok. ")[1].split()[0]) for line in lines if line.startswith("test result: ok. "))
    note = f"{passed} tests" if passed else next((line for line in lines if "score the same" in line or "cases passed" in line), "")
    if code == 0 and "tests" in name and not passed:
        code, note = 1, "no tests ran"
    return name, "FAILED" if code else "passed", time.monotonic() - start, note if not code else f"{note} see {log}".strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=3, help="checks to run at once (default: %(default)s)")
    parser.add_argument("--seconds", type=int, default=30, help="time for each random comparison with the last release (default: %(default)s)")
    parser.add_argument("--seed", type=int, default=int(time.time()) % 100_000, help="seed for the random comparison (default: from the clock)")
    parser.add_argument("--only", default="", help='run only checks whose name contains this text, such as "AVX2"')
    args = parser.parse_args()
    chosen = [step for step in steps(args.seconds, args.seed) if args.only.lower() in step[0].lower()]
    if not chosen:
        parser.error(f"no check contains {args.only!r}")
    OUT.mkdir(parents=True, exist_ok=True)
    installed = subprocess.check_output(["rustup", "target", "list", "--installed", "--toolchain", "1.91.1"], text=True).split()
    print(f"{len(chosen)} checks, seed {args.seed}", flush=True)
    bad = 0
    with ThreadPoolExecutor(args.jobs) as pool:
        for done in as_completed([pool.submit(run, step, installed) for step in chosen]):
            name, state, seconds, note = done.result()
            bad += state != "passed"
            print(f"{state:8} {name:22} {seconds:5.0f} s  {note}", flush=True)
    print("All checks passed." if not bad else f"{bad} of {len(chosen)} did not pass.")
    sys.exit(bool(bad))


if __name__ == "__main__":
    main()
