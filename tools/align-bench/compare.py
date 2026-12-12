import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


BENCH = Path(__file__).resolve().parent
ROOT = BENCH.parents[1]
USAGE = (
    "Usage: run.sh --compare REV [--task score] [--samples N] "
    "[--smoke | --case NAME | --case MODE TEMPLATE_BP RATE_BP [CUTOFF] [--flank BP] [--swap]]\n"
    "  Named cases: mixed-below, mixed-at, sparse-loose, noisy-ends, infix-early, infix-late,\n"
    "    infix-repeat, infix-unbounded, infix-vacuous, infix-mixed-below, infix-mixed-at.\n"
    "  Modes: global, prefix, suffix, infix (if supported by REV).\n"
    "  --flank BP adds trailing target bases; --swap exchanges the generated query and target.\n"
    "  Both flags apply only to a custom global --case and can precede or follow it."
)


def main(args):
    if not args:
        print(USAGE, file=sys.stderr)
        return 2
    if args[0] in ("--help", "-h"):
        print(USAGE)
        return 0
    ref = subprocess.run(
        ["git", "-C", ROOT, "rev-parse", "--verify", "--end-of-options", args[0] + "^{commit}"],
        stdout=subprocess.PIPE, text=True,
    )
    if ref.returncode:
        return ref.returncode
    commit = ref.stdout.strip()
    # Older releases have no infix symbols. Both the original re-exports
    # and the native implementation expose these names in the crate root.
    lib = subprocess.check_output(["git", "-C", ROOT, "show", f"{commit}:src/lib.rs"])
    has_infix = b"infix_distance_at_most" in lib

    with tempfile.TemporaryDirectory(prefix="bitfront-compare-") as temp:
        project = Path(temp)
        # Distinct Cargo sources let the working tree and the Git revision keep
        # the same package name and version. Only the temporary lockfile changes.
        manifest = project / "Cargo.toml"
        manifest.write_text(f'''[package]
name = "bitfront-revision-bench"
version = "0.0.0"
edition = "2024"
publish = false

[workspace]

[features]
default = {json.dumps(["infix"] if has_infix else [])}
infix = []

[[bench]]
name = "bitfront-revision-bench"
path = {json.dumps(str(BENCH / "revision.rs"), ensure_ascii=False)}
harness = false

[dependencies]
bitfront-bench = {{ path = {json.dumps(str(BENCH), ensure_ascii=False)} }}
previous = {{ package = "bitfront", git = "{ROOT.as_uri()}", rev = "{commit}" }}

[profile.bench]
lto = "thin"
codegen-units = 1
''', encoding="utf-8")
        shutil.copyfile(BENCH / "Cargo.lock", project / "Cargo.lock")
        env = dict(os.environ, BITFRONT_PREVIOUS_COMMIT=commit)
        env.setdefault("CARGO_TARGET_DIR", str(BENCH / "target"))
        return subprocess.run(
            ["cargo", "bench", "--manifest-path", manifest, "--bench", "bitfront-revision-bench", "--", *args[1:]], env=env,
        ).returncode


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
