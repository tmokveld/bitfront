"""Compare a pinned Bitfront release and the working tree in one single-threaded binary."""

import argparse
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

BENCH = Path(__file__).resolve().parent
ROOT = BENCH.parents[1]
RELEASES = {
    "v0.1.0": "7941ef9a33e9f6eb80f834cae55cee0d73a6f3be",
    "v0.2.0": "b87b1e8162f512f025857a9b1430757475386e9b",
}


def project(directory, baseline):
    git = ["git", "-C", ROOT]
    tag = "refs/tags/" + baseline
    release = RELEASES[baseline]
    revision = subprocess.check_output(git + ["rev-parse", "--verify", tag + "^{commit}"], text=True)
    if revision.strip() != release:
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
    # the native competitor libraries. Cargo updates only the temporary lockfile.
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
seqan3 = []
ssw = []
lwfa = []
parasail = []

[dependencies]
previous = {{ package = "bitfront-release", path = "baseline", default-features = false }}
bitfront = {{ path = {json.dumps(str(ROOT), ensure_ascii=False)}, default-features = false }}
libloading = "0.9"
rust-edlib = "0.10.1"

[build-dependencies]
cc = "1"

[profile.release]
lto = "thin"
codegen-units = 1
''')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", choices=RELEASES, default="v0.1.0",
                        help="verified release tag (default: %(default)s)")
    parser.add_argument("--smoke", action="store_true", help="fewer pairs and lengths, shorter rounds")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="bitfront-revisions-") as tmp:
        directory = Path(tmp)
        project(directory, args.baseline)
        env = dict(os.environ, BITFRONT_BASELINE=args.baseline, RAYON_NUM_THREADS="1", OMP_NUM_THREADS="1")
        env.setdefault("CARGO_TARGET_DIR", str(BENCH / "target/revisions"))
        command = ["cargo", "+1.91.1", "run", "--release", "--manifest-path", directory / "Cargo.toml"]
        if args.smoke:
            command += ["--", "--smoke"]
        subprocess.run(command, check=True, env=env)


if __name__ == "__main__":
    main()
