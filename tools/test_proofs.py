"""Offline regression cases. All writes and Git operations use a disposable checkout."""

import io
import json
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

sys.dont_write_bytecode = True
import proofs
from proof_inputs import CLAIMS, LEDGER, RETIRED, VIEW, digest, execute

SOURCE = """fn hit(price: usize, k: usize) -> bool { price <= k }
fn prefer(a: usize, b: usize) -> usize { a.min(b) }
#[test]
fn boundary() { assert!(hit(4, 4)); }
"""
HELPER = "pub fn add(a: usize, b: usize) -> usize { a.saturating_add(b) }\n"
CLAIMS_FILE = f"{CLAIMS}/cost.toml"
FIRST = """[cost-hit]
claim = "The optimal cost qualifies at the bound."
for_each = "Every complete result."
boundary = "The cutoff includes equality."
assumes = "The score is exact."
case = "A cost of four at a cutoff of four."
code = ["src/lib.rs#hit", "src/price.rs#add"]
contract = "README.md#cutoff"
argument = ["docs/proofs/bounds.md#cheap-enough"]
tests = ["src/lib.rs#boundary"]
status = "partial"
open = "The test covers a single price."
review = "Recheck arithmetic and inclusion before changing either helper."
"""
SECOND = """
[cost-tie]
claim = "Of the accepted ties the earliest position wins."
for_each = "Every pair of accepted candidates."
boundary = "Smaller position first."
assumes = "The candidates have equal cost."
case = "At zero prefer position one to two."
code = ["src/lib.rs#prefer"]
contract = "README.md#order"
requires = ["cost-hit"]
status = "gap"
open = "Check the ordering on permuted input."
review = "Look for a change to the secondary key."
"""
WHY = "Compared equal prices and both tie orders with the specified rule."


def put(root, path, text):
    file = root / path
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_text(text, encoding="utf-8")


def run(root, *args):
    out = io.StringIO()
    with redirect_stdout(out):
        status = proofs.main([*args, "--json"], root=root)
    return status, json.loads(out.getvalue())


def git(root, *args):
    return subprocess.check_output(["git", "-C", root, "-c", "user.name=Fixture",
                                    "-c", "user.email=fixture@example.invalid",
                                    "-c", "commit.gpgsign=false", "-c", "core.hooksPath=/dev/null",
                                    *args], text=True).strip()


def checkout(root):
    files = {
        "Cargo.toml": '[package]\nname = "example"\nversion = "0.1.0"\n',
        "src/lib.rs": SOURCE, "src/price.rs": HELPER,
        "README.md": "# Cutoff\nInclusive\n# Order\nFirst position\n[Review](docs/proofs/coverage.md)\n",
        "docs/proofs/README.md": "# Arguments\n[Review](coverage.md)\n",
        "docs/proofs/coverage.md": "# Guide\n[Overview](inventory.md)\n",
        "docs/proofs/bounds.md": "## Cheap enough?\nInclude equality\n## Another topic\nOther\n",
        CLAIMS_FILE: FIRST + SECOND, RETIRED: "", LEDGER: "[inputs]\n[reviews]\n",
    }
    # Require an explicit owner for the build definition.
    files[CLAIMS_FILE] = files[CLAIMS_FILE].replace('["src/lib.rs#hit"', '["Cargo.toml", "src/lib.rs#hit"')
    for path, value in files.items():
        put(root, path, value)


class InventoryTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        checkout(self.root)
        self.accept("cost-hit", "cost-tie")

    def call(self, *args, status=0):
        code, result = run(self.root, *args)
        self.assertEqual(code, status, result["errors"])
        self.assertNotIn(str(self.root), json.dumps(result))
        return result

    def edit(self, path, old, new):
        text = (self.root / path).read_text()
        self.assertIn(old, text)
        put(self.root, path, text.replace(old, new, 1))

    def accept(self, *ids):
        report = self.call("check", status=1)
        self.assertEqual(report["needs_review"], list(ids), report["errors"])
        self.assertIsNotNone(report["review_token"], report["errors"])
        self.call("review", *ids, "--because", WHY, "--expect", report["review_token"])
        self.call("render")
        return self.call("check")

    def broken(self, *wanted):
        result = self.call("check", status=1)
        self.assertIsNone(result["review_token"])
        for part in wanted:
            self.assertIn(part, "\n".join(result["errors"]))

    def snapshot(self):
        return {p.relative_to(self.root): (p.stat().st_mtime_ns, digest(p.read_bytes()))
                for p in self.root.rglob("*") if p.is_file()}

    def test_lookup_repeatable_and_read_only_without_git(self):
        before = self.snapshot()
        self.assertEqual(self.call("check"), self.call("check"))
        self.assertEqual(self.call("check")["summary"]["status"]["gap"], 1)
        hit = self.call("show", "cost-hit")["records"]["cost-hit"]
        self.assertEqual(hit["evidence"], ["written", "regression"])
        self.assertEqual(hit["used_by"], ["cost-tie"])
        self.assertIn("boundary", hit["commands"][0])
        self.assertEqual(self.call("impact", "src/price.rs")["dependent"], ["cost-tie"])
        self.assertEqual(self.call("impact", "docs/proofs/bounds.md")["direct"], ["cost-hit"])
        self.assertEqual(before, self.snapshot())

    def test_cutoff_and_tie_order_require_a_bound_review(self):
        self.edit("src/lib.rs", "<=", "<")
        first = self.call("impact", "src/lib.rs", status=1)
        self.assertIn("cost-hit", first["needs_review"])
        self.assertIn("rerun", first["errors"][0])
        self.edit("src/lib.rs", "a.min(b)", "a.max(b)")
        other = self.call("check", status=1)
        self.assertIn("cost-tie", other["needs_review"])
        self.assertNotEqual(first["review_token"], other["review_token"])
        before = self.snapshot()
        self.call("render", status=1)
        for ids, token, why in [
            (["cost-hit"], other["review_token"], WHY),
            (other["needs_review"], first["review_token"], WHY),
            (other["needs_review"], other["review_token"], "fine"),
        ]:
            self.call("review", *ids, "--expect", token, "--because", why, status=2)
        self.assertEqual(before, self.snapshot())

    def test_helper_and_dependency_changes_propagate(self):
        self.edit("src/price.rs", "saturating_add", "wrapping_add")
        report = self.call("impact", "src/price.rs", status=1)
        self.assertEqual(report["changed_inputs"], ["src/price.rs"])
        self.assertEqual(report["direct"], ["cost-hit"])
        self.assertEqual(report["dependent"], ["cost-tie"])
        self.assertEqual(report["needs_review"], ["cost-hit", "cost-tie"])
        self.edit("Cargo.toml", "0.1.0", "0.1.1")
        self.assertIn("Cargo.toml", self.call("check", status=1)["changed_inputs"])

    def test_whole_file_cost_and_unrelated_edit(self):
        put(self.root, "notes.md", "New prose\n")
        self.edit("docs/proofs/bounds.md", "Other", "Additional prose")
        self.call("check")
        self.edit("src/price.rs", "pub fn", "// comment only\npub fn")
        self.assertEqual(self.call("check", status=1)["needs_review"], ["cost-hit", "cost-tie"])

    def test_control_is_required_and_specific_to_a_comparison(self):
        self.edit(CLAIMS_FILE, "tests =", "compare =")
        self.broken("cost-hit", "control")
        self.edit(CLAIMS_FILE, "compare =", 'control = "Compare against a full table."\ncompare =')
        item = self.accept("cost-hit", "cost-tie")["records"]["cost-hit"]
        self.assertEqual(item["evidence"], ["written", "differential"])
        self.edit(CLAIMS_FILE, "compare =", "tests =")
        self.broken("remove control")

    def test_review_of_one_record_leaves_an_independent_review_intact(self):
        other = SECOND.replace("cost-tie", "cost-top").replace('requires = ["cost-hit"]', "")
        put(self.root, CLAIMS_FILE, (self.root / CLAIMS_FILE).read_text() + other)
        saved = self.accept("cost-top")["records"]["cost-top"]["reviewed"]
        self.edit("src/price.rs", "saturating_add", "wrapping_add")
        new = self.accept("cost-hit", "cost-tie")["records"]["cost-top"]["reviewed"]
        self.assertEqual(saved, new)

    def test_moved_or_deleted_implementation(self):
        put(self.root, "src/other.rs", HELPER)
        put(self.root, "src/price.rs", "")
        self.broken("cost-hit", "missing declaration", "src/other.rs", "unclassified")
        (self.root / "src/price.rs").unlink()
        self.broken("cost-hit", "missing file", "restore")

    def test_test_removal_and_invented_target(self):
        self.edit("src/lib.rs", "#[test]", "// #[test]")
        self.broken("cost-hit", "missing test")
        put(self.root, "tests/nested/suite.rs", SOURCE)
        self.edit(CLAIMS_FILE, "src/lib.rs#boundary", "tests/nested/suite.rs#boundary")
        self.broken("cost-hit", "missing test target")

    def test_duplicate_test_leaf_can_mask_a_removed_test(self):
        self.edit("src/price.rs", "pub fn", "#[test]\nfn boundary() {}\npub fn")
        self.broken("cost-hit", "ambiguous test")

    def test_dependent_build_inputs_and_new_locks(self):
        put(self.root, "Cargo.lock", "version = 3\n")
        self.broken("Cargo.lock", "unclassified")
        self.edit(CLAIMS_FILE, '["Cargo.toml"', '["Cargo.lock", "Cargo.toml"')
        self.accept("cost-hit", "cost-tie")
        self.edit("Cargo.lock", "3", "4")
        result = self.call("impact", "Cargo.lock", status=1)
        self.assertEqual(result["direct"], ["cost-hit", "cost-tie"])
        self.assertEqual(result["changed_inputs"], ["Cargo.lock"])

    def test_anchor_and_link_resolution(self):
        self.edit("docs/proofs/bounds.md", "Cheap enough?", "Too cheap?")
        self.broken("cost-hit", "missing heading")
        self.edit("docs/proofs/bounds.md", "Too cheap?", "Cheap enough?")
        put(self.root, "docs/proofs/README.md", "[Review](coverage.md)\n[Example](bounds.md#typo)")
        self.broken("broken link", "bounds.md#typo")

    def test_duplicate_or_incomplete_record_and_wrong_label(self):
        put(self.root, f"{CLAIMS}/z.toml", FIRST)
        self.broken("cost-hit", "duplicate ID")
        (self.root / f"{CLAIMS}/z.toml").unlink()
        self.edit(CLAIMS_FILE, 'assumes = "The score is exact."', 'assumes = " "')
        self.broken("cost-hit", "assumes")
        self.edit(CLAIMS_FILE, 'assumes = " "', 'assumes = "Exact score"')
        self.edit(CLAIMS_FILE, '"partial"', '"verified"')
        self.broken("choose a status", "cost-hit")

    def test_silent_evidence_loss_and_cycles(self):
        self.edit(CLAIMS_FILE, 'tests = ["src/lib.rs#boundary"]', "")
        self.broken("executable check")
        self.edit(CLAIMS_FILE, 'status = "partial"', 'status = "gap"\nrequires = ["cost-tie"]')
        self.broken("circular prerequisites")
        self.edit(CLAIMS_FILE, '["cost-tie"]', '["cost-unknown"]')
        self.broken("unknown prerequisite")

    def test_new_source_cannot_be_hidden_as_support(self):
        put(self.root, "src/shortcut.rs", "pub fn bypass() {}")
        self.broken("src/shortcut.rs", "unclassified")
        self.edit(CLAIMS_FILE, "tests =", 'support = ["src/shortcut.rs"]\ntests =')
        self.broken("src/shortcut.rs", "unclassified")
        self.edit(CLAIMS_FILE, "src/price.rs#add", "src/price.rs#add" + '", "src/shortcut.rs#bypass')
        self.accept("cost-hit", "cost-tie")

    def test_new_rust_c_and_python_operations_need_owners(self):
        self.edit("src/price.rs", "pub fn", "pub const fn faster() {}\npub fn")
        self.broken("src/price.rs#faster", "unclassified operation")
        put(self.root, "bitfront-c/src/lib.rs", 'pub unsafe extern "C" fn exported() {}\n')
        put(self.root, "bitfront-py/python/bitfront.pyi",
            "class Search:\n    @property\n    def best(self) -> int: ...\n")
        self.broken("bitfront-c/src/lib.rs#exported", "bitfront-py/python/bitfront.pyi#Search.best")
        self.edit(CLAIMS_FILE, 'code = [', 'code = ["src/price.rs#faster", "bitfront-c/src/lib.rs#exported", '
                  '"bitfront-py/python/bitfront.pyi#Search.best", ')
        result = self.accept("cost-hit", "cost-tie")
        self.assertEqual(result["summary"]["scope"]["operations"], 4)
        self.assertEqual(self.call("impact", "src/lib.rs#prefer")["direct"], ["cost-tie"])
        self.assertEqual(self.call("impact", "src/lib.rs#boundary")["direct"], ["cost-hit"])
        self.call("impact", "src/lib.rs#missing", status=2)

    def test_new_proof_and_fuzz_inputs_require_explicit_evidence(self):
        put(self.root, "docs/proofs/extra.md", "# More\n")
        put(self.root, "fuzz/fuzz_targets/price.rs", "fn main() {}\n")
        self.broken("extra.md", "price.rs", "unclassified evidence")
        self.edit(CLAIMS_FILE, "argument = [", 'support = ["fuzz/fuzz_targets/price.rs"]\n'
                  'argument = ["docs/proofs/extra.md#more", ')
        self.accept("cost-hit", "cost-tie")

    def test_python_and_c_test_registrations_must_survive(self):
        py = "bitfront-py/tests/test_price.py"
        cpp = "bitfront-c/tests/price.cpp"
        cmake = "bitfront-c/tests/CMakeLists.txt"
        put(self.root, py, "class Suite(unittest.TestCase):\n    def test_hit(self): pass\n")
        put(self.root, cpp, "int main() { return 0; }\n")
        put(self.root, cmake, "add_test(NAME ${name} COMMAND ${name})\nconsume(test_cpp price.cpp lib)\n")
        self.edit(CLAIMS_FILE, 'tests = [', f'tests = ["{cpp}#test_cpp", "{py}#test_hit", ')
        result = self.accept("cost-hit", "cost-tie")
        self.assertEqual(len(result["records"]["cost-hit"]["commands"]), 3)
        self.edit(py, "test_hit", "test_renamed")
        self.edit(cmake, "test_cpp", "test_renamed")
        self.broken("cost-hit", "test_cpp", "test_hit", "missing test")

    def test_links_and_unsafe_refs(self):
        (self.root / "src/price.rs").unlink()
        (self.root / "src/price.rs").symlink_to("lib.rs")
        self.broken("cost-hit", "regular checkout-relative")
        self.call("impact", "src/../other.rs", status=2)
        self.call("impact", "/tmp/a.rs", status=2)

    def test_stale_view_and_malformed_ledger(self):
        put(self.root, VIEW, "Old count")
        self.broken("stale view", "render")
        self.call("render")
        self.call("check")
        put(self.root, LEDGER, '[inputs]\n"src/lib.rs" = 9\n[reviews]\n')
        self.broken("input fingerprint")
        put(self.root, LEDGER, '[inputs]\n"src/lib.rs" = 2026-01-01\n[reviews]\n')
        self.broken("input fingerprint")
        put(self.root, RETIRED, "[cost-next]\nto = 2026-01-01\n")
        self.broken("cost-next", "active successors")

    def test_retirement_keeps_evidence_and_redirects_old_id(self):
        self.edit(CLAIMS_FILE, "cost-hit", "cost-next")
        self.broken("record its retirement", "unknown prerequisite")
        self.edit(CLAIMS_FILE, "cost-hit", "cost-next")
        put(self.root, RETIRED, '[cost-hit]\nto = ["cost-next"]\nreason = "Broader cost domain."\n')
        result = self.accept("cost-hit", "cost-next", "cost-tie")
        self.assertEqual(result["summary"]["active"], 2)
        self.assertEqual(result["summary"]["retired"], 1)
        self.assertEqual(result["summary"]["retired_evidence"]["written"], 1)
        self.assertEqual(self.call("show", "cost-hit")["retired"]["cost-hit"]["to"], ["cost-next"])
        self.edit(RETIRED, "Broader", "Narrower")
        self.assertEqual(self.call("check", status=1)["needs_review"], ["cost-hit"])
        put(self.root, RETIRED, "")
        self.broken("restore the permanent retirement")

    def test_git_base_includes_index_unstaged_and_untracked_files(self):
        git(self.root, "init", "-q")
        git(self.root, "add", ".")
        git(self.root, "commit", "-qm", "Fixture")
        self.assertEqual(self.call("impact", "--base", "HEAD")["direct"], [])
        self.edit("src/price.rs", "saturating_add", "wrapping_add")
        git(self.root, "add", "src/price.rs")
        self.edit("src/lib.rs", "a.min", "a.max")
        put(self.root, "src/next.rs", "pub fn another() {}")
        result = self.call("impact", "--base", "HEAD", status=1)
        self.assertEqual(result["paths"], ["src/lib.rs", "src/next.rs", "src/price.rs"])
        self.assertEqual(result["unclassified"], ["src/next.rs"])
        self.assertIn("base unavailable", self.call("impact", "--base", "absent", status=2)["errors"][0])

    def test_git_base_preserves_prior_owners(self):
        git(self.root, "init", "-q")
        git(self.root, "add", ".")
        git(self.root, "commit", "-qm", "Fixture")
        (self.root / "src/price.rs").unlink()
        self.edit(CLAIMS_FILE, ', "src/price.rs#add"', "")
        self.accept("cost-hit", "cost-tie")
        result = self.call("impact", "--base", "HEAD")
        self.assertEqual(result["direct"], ["cost-hit"])
        self.assertEqual(result["dependent"], ["cost-tie"])

    def test_git_base_catches_index_only_and_renamed_inputs(self):
        git(self.root, "init", "-q")
        git(self.root, "add", ".")
        git(self.root, "commit", "-qm", "Fixture")
        self.edit("src/lib.rs", "<=", "<")
        git(self.root, "add", "src/lib.rs")
        put(self.root, "src/lib.rs", SOURCE)
        self.assertEqual(self.call("impact", "--base", "HEAD")["paths"], ["src/lib.rs"])
        git(self.root, "mv", "src/price.rs", "src/cost.rs")
        result = self.call("impact", "--base", "HEAD", status=1)
        self.assertEqual(result["paths"], ["src/cost.rs", "src/lib.rs", "src/price.rs"])
        self.assertIn("cost-hit", result["direct"])
        self.assertIsNone(result["review_token"])

    def test_git_base_catches_removal_of_record_and_ledger_entry(self):
        git(self.root, "init", "-q")
        git(self.root, "add", ".")
        git(self.root, "commit", "-qm", "Fixture")
        self.edit(CLAIMS_FILE, SECOND, "")
        lines = (self.root / LEDGER).read_text().splitlines(keepends=True)
        put(self.root, LEDGER, "".join(line for line in lines
                                      if not line.startswith(("cost-tie ", '"README.md#order"'))))
        # An export cannot reconstruct a deleted history. Git supplies the missing ID.
        self.call("render")
        self.call("check")
        result = self.call("impact", "--base", "HEAD", status=1)
        self.assertIn("cost-tie", result["errors"][0])
        self.assertIn("retirement", result["errors"][0])

    def test_run_checks_every_name_even_during_review(self):
        self.edit("src/lib.rs", "<=", "<")
        with patch("proofs.execute", return_value=(None, set())):
            r = self.call("run", "cost-hit")
            self.assertTrue(r["executed"][0]["passed"])
            self.assertTrue(r["pending"])
        with patch("proofs.execute", return_value=("no passing test for boundary", {"boundary"})):
            r = self.call("run", "cost-hit", status=1)
            self.assertIn("cost-hit", r["errors"][0])

    def test_partial_pass_points_to_the_owner_of_the_missing_name(self):
        put(self.root, "src/lib.rs", SOURCE + "#[test]\nfn tie() {}\n")
        self.edit(CLAIMS_FILE, SECOND, SECOND + 'tests = ["src/lib.rs#tie"]\n')
        result = subprocess.CompletedProcess([], 0, "test unit::boundary ... ok\n")
        with patch("proof_inputs.subprocess.run", return_value=result):
            r = self.call("run", "cost-hit", "cost-tie", status=1)
        self.assertEqual(r["executed"][0]["missing"], ["tie"])
        self.assertIn("cost-tie", r["errors"][0])
        self.assertNotIn("cost-hit", r["errors"][0])

    def test_width_specific_check_uses_separate_target(self):
        put(self.root, "src/lib.rs", SOURCE + '#[test]\n#[cfg(target_pointer_width = "32")]\n'
            '#[ignore = "large"]\nfn overflow() {}\n')
        put(self.root, "tools/proof_wasi.cjs", "// Test runner\n")
        self.edit(CLAIMS_FILE, 'tests = ["src/lib.rs#boundary"]',
                  'tests = ["src/lib.rs#boundary", "src/lib.rs#overflow"]\n'
                  'support = ["tools/proof_wasi.cjs"]')
        commands = self.accept("cost-hit", "cost-tie")["records"]["cost-hit"]["commands"]
        self.assertEqual(len(commands), 2)
        native, wasm = commands
        self.assertNotIn("wasm32", native)
        self.assertTrue(native.endswith(" boundary"))
        self.assertIn("--target wasm32-wasip1", wasm)
        self.assertIn("node tools/proof_wasi.cjs", wasm)
        self.assertTrue(wasm.endswith("--test-threads=1 overflow"))

    def test_zero_and_partial_filter_success_are_failures(self):
        for command, line in [(["rustup"], "test unit::boundary ... ok"),
                              (["ctest"], "  1/1 Test #15: boundary ............   Passed    0.01 sec"),
                              (["python3"], "boundary (example.Suite.boundary) ... ok")]:
            for stdout in ("", "test result: ok. 0 passed", "Ran 0 tests", line,
                           line.replace("boundary", "boundary_other"),
                           line.replace("ok", "skipped").replace("Passed", "Skipped")):
                result = subprocess.CompletedProcess(command, 0, stdout)
                with patch("proof_inputs.subprocess.run", return_value=result):
                    _, missing = execute(self.root, command, {"boundary", "other"})
                    self.assertIn("other", missing)
                    if stdout == line:
                        self.assertEqual(execute(self.root, command, {"boundary"}), (None, set()))
                    else:
                        self.assertIn("boundary", missing)


if __name__ == "__main__":
    unittest.main()
