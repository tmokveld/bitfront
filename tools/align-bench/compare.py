import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


BENCH = Path(__file__).resolve().parent
ROOT = BENCH.parents[1]


def supports_infix(manifest, env):
    # Compile against the revision's public interface, including re-exports.
    # The benchmark and its native dependencies are dev-dependencies, so the
    # probe only needs the historical library and its own dependencies.
    probe = manifest.parent.resolve() / "src" / "lib.rs"
    probe.parent.mkdir()
    probe.write_text("""pub fn probe(q: &[u8], t: &[u8]) -> Option<usize> {
    let d: usize = previous::infix_distance(q, t).unwrap();
    previous::infix_distance_at_most(q, t, d).unwrap()
}
""", encoding="utf-8")
    check = subprocess.run(
        ["cargo", "check", "--quiet", "--manifest-path", manifest, "--lib", "--message-format=json"],
        env=env, capture_output=True, text=True,
    )
    probe.unlink()
    if not check.returncode:
        return True
    # Only diagnostics in the probe mean the interface isn't supported.
    # A broken dependency, compiler or Cargo invocation must fail the run.
    errors = [m for m in map(json.loads, check.stdout.splitlines())
              if m["reason"] == "compiler-message" and m["message"]["level"] == "error"]
    if errors and all(Path(m["target"]["src_path"]).resolve() == probe for m in errors):
        return False
    for error in errors:
        sys.stderr.write(error["message"]["rendered"])
    sys.stderr.write(check.stderr)
    raise SystemExit(check.returncode)


def main(args):
    if not args or args[0] in ("--help", "-h"):
        # Use the same case registry and usage text as the regular runner.
        help_run = subprocess.run(["sh", BENCH / "run.sh", "--help"], stdout=None if args else sys.stderr)
        return help_run.returncode if args else 2
    ref = subprocess.run(
        ["git", "-C", ROOT, "rev-parse", "--verify", "--end-of-options", args[0] + "^{commit}"],
        stdout=subprocess.PIPE, text=True,
    )
    if ref.returncode:
        return ref.returncode
    commit = ref.stdout.strip()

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
infix = []

[[bench]]
name = "bitfront-revision-bench"
path = {json.dumps(str(BENCH / "revision.rs"), ensure_ascii=False)}
harness = false

[dependencies]
previous = {{ package = "bitfront", git = "{ROOT.as_uri()}", rev = "{commit}", default-features = false }}

[dev-dependencies]
bitfront-bench = {{ path = {json.dumps(str(BENCH), ensure_ascii=False)} }}

[profile.bench]
lto = "thin"
codegen-units = 1
''', encoding="utf-8")
        shutil.copyfile(BENCH / "Cargo.lock", project / "Cargo.lock")
        env = dict(os.environ, BITFRONT_PREVIOUS_COMMIT=commit)
        env.setdefault("CARGO_TARGET_DIR", str(BENCH / "target"))
        features = ["--features", "infix"] if supports_infix(manifest, env) else []
        return subprocess.run(
            ["cargo", "bench", "--manifest-path", manifest, *features,
             "--bench", "bitfront-revision-bench", "--", *args[1:]], env=env,
        ).returncode


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
