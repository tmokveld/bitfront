"""Optional drift demonstrations with local Git history. No builds, fetches or working-tree writes."""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
from proof_inputs import CLAIMS, LEDGER, RETIRED, section
from test_proofs import put, run

ROOT = Path(__file__).resolve().parents[1]
ARTICLE = "docs/proofs/graph-alignment.md"
HEADING = "which-infix-starts-can-be-skipped"
WAVE = "src/graph/wave.rs"
LAYOUT = "src/graph/wave/layout.rs"
TEST = "src/graph/wave/tests.rs"
PRICES = "src/graph/scalar.rs"
RULE = "93e626c87851b373a3fa1204e27d5618d7ca7dde"
MATCH = "ee682a2a4001e118c89c50c0a9af9451bdfffa3d"


def blob(commit, path):
    got = subprocess.run(["git", "-C", ROOT, "show", f"{commit}:{path}"], capture_output=True,
                         env={**os.environ, "GIT_NO_LAZY_FETCH": "1"})
    if got.returncode:
        raise ValueError("demonstration needs local history for " + commit[:7])
    return got.stdout.decode()


def fixture(root, rev, both):
    # Focus on the changed branches. The records are retrospective.
    for path in (WAVE, TEST, LAYOUT, PRICES, "docs/graph.md"):
        put(root, path, blob(rev, path))
    put(root, "src/lib.rs", "mod graph;\n")
    put(root, "Cargo.toml", '[package]\nname = "fixture"\nversion = "0.0.0"\n')
    put(root, "README.md", "[Review](docs/proofs/coverage.md)")
    put(root, "docs/proofs/README.md", "[Review](coverage.md)")
    put(root, "docs/proofs/coverage.md", "[Overview](inventory.md)")
    proof = blob(rev, ARTICLE)
    starts = [WAVE + "#required", PRICES + "#complete", "Cargo.toml", "src/lib.rs"]
    starts.extend(LAYOUT + "#" + name for name in ("new", "position", "rank", "pack_chain",
                                                   "infix_starts", "unlikely_infix"))
    tests = [TEST + "#infix_starts_match_every_raw_suffix_through_four_bytes"]
    if both:
        starts.append(PRICES + "#gaps")
        tests.append(TEST + "#longest_affordable_launch_keeps_the_second_line_and_the_last_cut")
    # The expanded argument was published after the admission change.
    if both and rev == RULE:
        proof = blob(MATCH, ARTICLE)
    put(root, ARTICLE, section(proof, HEADING).decode())
    put(root, f"{CLAIMS}/wave.toml", f"""[wave-launch]
claim = "No affordable infix start is lost."
for_each = "{'One or two tariffs' if both else 'One tariff'} with positive extension."
boundary = "Retain equality at the capped price."
assumes = "Every usable suffix is bounded by its segment total."
case = "Two inserted bytes at 5+n require seven units."
code = {json.dumps(starts)}
contract = "docs/graph.md#read-the-result"
argument = ["{ARTICLE}#{HEADING}"]
compare = {json.dumps(tests)}
control = "Compare retained cuts with independently enumerated raw suffixes."
status = "partial"
open = "Larger branches require separate checks."
review = "Revisit the gap quotient and suffix bound."

[wave-clips]
claim = "Starting from retained cuts, free matching cannot cross the current segment."
for_each = "Every legal chain offset and query suffix."
boundary = "Stop at the first mismatch or shorter remainder."
assumes = "A borrowed chain has one node per rank after the source."
case = "An empty suffix consumes nothing."
code = ["{LAYOUT}#matches", "{LAYOUT}#first", "{LAYOUT}#exits"]
contract = "docs/graph.md#read-the-result"
tests = ["{TEST}#filtered_advances_cover_affordable_suffixes"]
requires = ["wave-launch"]
status = "partial"
open = "A complete departure also needs the clipped paid offers."
review = "Inspect both match loops and offsets."
""")


def review(root, report, why):
    if sorted(report["needs_review"]) != ["wave-clips", "wave-launch"] or not report["review_token"]:
        raise ValueError("unexpected review set " + str(report["errors"]))
    code, data = run(root, "review", *report["needs_review"], "--expect", report["review_token"],
                     "--because", why)
    if code or run(root, "render")[0] or run(root, "check")[0]:
        raise ValueError("disposition failed " + str(data["errors"]))


def demonstrate(commit, why):
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory).resolve()
        put(root, LEDGER, "[inputs]\n[reviews]\n")
        put(root, RETIRED, "")
        fixture(root, commit + "^", commit != RULE)
        review(root, run(root, "check")[1], "Baseline reconstructed from the preceding source, argument and tests.")
        path = WAVE if commit == RULE else LAYOUT
        put(root, path, blob(commit, path))
        code, report = run(root, "impact", path)
        if code != 1 or report["changed_inputs"] != [path]:
            raise ValueError("missed the source-only edit")
        print(commit[:7], path, "direct", report["direct"], "dependent", report["dependent"])
        if commit == RULE:
            fixture(root, commit, True)
            report = run(root, "check")[1]
        review(root, report, why)
        print("Reviewed and clean.", why)


if __name__ == "__main__":
    try:
        demonstrate(RULE, "Extend admission to both lines. Use the maximum affordable length and retain equality.")
        demonstrate(MATCH, "Refactor only. Skipping j real nodes starts at rank j+1 with the same comparison bound.")
    except (ValueError, OSError) as error:
        sys.exit(str(error) if isinstance(error, ValueError) else error.strerror)
