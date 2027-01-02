"""Compare a pinned Bitfront release and the working tree in one single-threaded binary."""

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict, namedtuple
from pathlib import Path
from statistics import median

BENCH = Path(__file__).resolve().parent
ROOT = BENCH.parents[1]
RELEASES = {
    "v0.1.0": "7941ef9a33e9f6eb80f834cae55cee0d73a6f3be",
    "v0.2.0": "b87b1e8162f512f025857a9b1430757475386e9b",
    "v0.3.0": "ff6cafc7842b7d21fd2f2d14b1241920ed20539c",
    "v0.4.0": "47e527d23a7dbab2d4cdc0ad7587a5b264923164",
    "v0.4.1": "a7b2daac3238d9d27f7c201f9fc2b7d05cf4643e",
    "v0.5.0": "97e900322fd3c6abd56c5b4fafd41d9f602d7b6d",
    "v0.6.0": "2d6e254e8d44b7292ee08e27b1079537a49220c1",
    "v0.6.1": "6c43130416c37fe3bebcfd91011694cac29f5995",
    "v0.6.2": "e43a66793043c1a5f47cf045e6d1ebf9f95b674c",
    "v0.6.3": "4759e8f597e280f1d542746cd4a36f63a7e6bf06",
    "v0.7.0": "0512329a94e59f64a57dc563ce80befee3fe9166",
}


def previous_release():
    import tomllib

    with (ROOT / "Cargo.toml").open("rb") as manifest:
        version = tomllib.load(manifest)["package"]["version"]
    current = tuple(map(int, re.split(r"[-+]", version, maxsplit=1)[0].split(".")))
    tags = subprocess.check_output(["git", "-C", ROOT, "tag", "--list", "v*"], text=True)
    # Include pins even in a shallow checkout: a missing tag must never make
    # the benchmark silently fall back to an older release.
    releases = RELEASES.keys() | {tag for tag in tags.splitlines() if re.fullmatch(r"v\d+\.\d+\.\d+", tag)}
    versions = {tuple(map(int, tag[1:].split("."))): tag for tag in releases}
    previous = max((v for v in versions if v < current), default=None)
    if previous is None:
        raise SystemExit(f"No release before {version}")
    tag = versions[previous]
    if tag not in RELEASES:
        raise SystemExit(f"Previous release {tag} is not pinned; verify its commit and add it to RELEASES")
    return tag


def check_pins():
    """Require a pin for every release except the current version, which tools/release.py pins at the next bump."""
    import tomllib

    with (ROOT / "Cargo.toml").open("rb") as manifest:
        current = "v" + tomllib.load(manifest)["package"]["version"]
    tags = subprocess.check_output(["git", "-C", ROOT, "tag", "--list", "v*"], text=True).splitlines()
    wrong = []
    for tag in tags:
        if not re.fullmatch(r"v\d+\.\d+\.\d+", tag) or (tag == current and tag not in RELEASES):
            continue
        commit = subprocess.check_output(["git", "-C", ROOT, "rev-parse", f"refs/tags/{tag}^{{commit}}"], text=True).strip()
        if RELEASES.get(tag) != commit:
            wrong.append(f'    "{tag}": "{commit}",')
    if wrong:
        raise SystemExit("After checking these commits, set them in RELEASES in revisions.py:\n" + "\n".join(wrong))
    print(f"{len(tags)} tags checked against RELEASES")


# The plotter and regression report compare exactly the same work, including
# the cutoffs, optima and number of calls. Rows need not be adjacent.
Workload = namedtuple("Workload", "case model mode length rate_bp patterns target_bp inputs "
                                  "bound cutoffs scores task phase calls")
Measurement = namedtuple("Measurement", "ns mad peak rounds")
ROUNDS = tuple(f"round_{i}_ns" for i in range(1, 10))


def load_pairs(source):
    pairs = defaultdict(dict)
    arches, baselines = set(), set()
    with source.open(newline="") as file:
        reader = csv.DictReader(file)
        fields = reader.fieldnames or ()
        if len(set(fields)) != len(fields) or {k for k in fields if k.startswith("round_")} != set(ROUNDS):
            raise ValueError("Expected unique CSV columns and nine timing rounds")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed CSV row {reader.line_num}")
            arches.add(row["arch"])
            version = row["revision"]
            if version != "working":
                baselines.add(version)
            for field in ("length", "patterns", "target_bp", "inputs", "calls"):
                row[field] = int(row[field])
            row["rate_bp"] = int(row["rate_bp"]) if row["rate_bp"] else None
            key = Workload(*(row[k] for k in Workload._fields))
            if (not all((key.case, key.model, key.mode, key.bound, key.scores, key.task, key.phase))
                    or min(key.length, key.patterns, key.target_bp, key.inputs) <= 0
                    or key.calls != (1 if key.phase == "compile" else key.inputs)
                    or (key.case == "mixed" and key.rate_bp is None)
                    or (key.bound == "unbounded") != (not key.cutoffs)):
                raise ValueError(f"Invalid workload at row {reader.line_num}")
            samples = tuple(int(row[k]) for k in ROUNDS)
            ns, mad, peak = int(row["median_ns"]), int(row["mad_ns"]), int(row["peak_bytes"])
            if (version in pairs[key] or min(samples) <= 0 or median(samples) != ns
                    or median(abs(n - ns) for n in samples) != mad or not 0 <= int(row["retained_bytes"]) <= peak):
                raise ValueError(f"Invalid or duplicate measurement at row {reader.line_num}: {version}")
            pairs[key][version] = Measurement(ns, mad, peak, samples)
    if not pairs:
        raise ValueError("No revision measurements")
    if len(baselines) != 1 or not baselines.issubset(RELEASES):
        raise ValueError("Expected one known release paired with the working tree")
    if len(arches) != 1 or not all(arches):
        raise ValueError("Expected one architecture")
    baseline = baselines.pop()
    for key, versions in pairs.items():
        if versions.keys() != {baseline, "working"}:
            missing = "working" if baseline in versions else baseline
            raise ValueError(f"Missing {missing} measurement for {key.case} {key.model} {key.mode} "
                             f"{key.length} bp {key.task} {key.phase}")
    return pairs, arches.pop(), baseline


def project(directory, baseline):
    git = ["git", "-C", ROOT]
    tag = "refs/tags/" + baseline
    release = RELEASES[baseline]
    revision = subprocess.run(git + ["rev-parse", "--verify", "--quiet", tag + "^{commit}"],
                              stdout=subprocess.PIPE, text=True)
    if revision.returncode:
        raise SystemExit(f"Missing {tag}; run git fetch origin tag {baseline}")
    if revision.stdout.strip() != release:
        raise SystemExit(f"{tag} does not point to the released commit {release}")
    archive = directory / "baseline.tar"
    subprocess.run(git + ["archive", "-o", archive, "--prefix=baseline/", release,
                          "Cargo.toml", "Cargo.lock", "src", "cli"], check=True)
    subprocess.run(["tar", "-xf", archive, "-C", directory], check=True)
    # Cargo cannot lock two path packages with the same name and version. Only
    # rename the exported package; the library sources are the tag's verbatim.
    manifest = directory / "baseline/Cargo.toml"
    manifest.write_text(manifest.read_text().replace('name = "bitfront"', 'name = "bitfront-release"', 1))
    # Use the existing heap probe and locked dependency versions without building
    # the other native libraries. Cargo updates only the temporary lockfile.
    for name in ("build.rs", "heap.c", "Cargo.lock"):
        shutil.copyfile(BENCH / name, directory / name)
    (directory / "Cargo.toml").write_text(f'''[package]
name = "bitfront-revisions"
version = "0.0.0"
edition = "2024"
publish = false

[workspace]
exclude = ["baseline"]

[[bin]]
name = "revisions"
path = {json.dumps(str(BENCH / "revisions.rs"), ensure_ascii=False)}

[features]
legacy = []
seqan3 = []
ssw = []
lwfa = []
parasail = []

[dependencies]
previous = {{ package = "bitfront-release", path = "baseline", default-features = false }}
bitfront = {{ path = {json.dumps(str(ROOT), ensure_ascii=False)}, default-features = false }}
libloading = "0.9"
rust-edlib = "0.13.2"

[build-dependencies]
cc = "1"

[profile.release]
lto = "thin"
codegen-units = 1
''')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", choices=[*RELEASES, "previous"], default="v0.1.0",
                        help="verified tag or the last stable release before Cargo.toml's version (default: %(default)s)")
    parser.add_argument("--smoke", action="store_true", help="fewer pairs and lengths, shorter rounds")
    parser.add_argument("--check-pins", action="store_true", help="only check that every release tag is pinned to its commit")
    args = parser.parse_args()
    if args.check_pins:
        return check_pins()
    baseline = previous_release() if args.baseline == "previous" else args.baseline
    with tempfile.TemporaryDirectory(prefix="bitfront-revisions-") as tmp:
        directory = Path(tmp)
        project(directory, baseline)
        env = dict(os.environ, BITFRONT_BASELINE=baseline, RAYON_NUM_THREADS="1", OMP_NUM_THREADS="1")
        env.setdefault("CARGO_TARGET_DIR", str(BENCH / "target/revisions"))
        command = ["cargo", "+1.91.1", "run", "--release", "--manifest-path", directory / "Cargo.toml"]
        if baseline in ("v0.1.0", "v0.2.0"):
            command += ["--features", "legacy"]
        if args.smoke:
            command += ["--", "--smoke"]
        subprocess.run(command, check=True, env=env)


if __name__ == "__main__":
    main()
