"""Look up and check the correctness inventory. See docs/proofs/coverage.md."""

import argparse
import html
import json
import os
import re
import shlex
import subprocess
import sys
import tomllib
from collections import defaultdict
from pathlib import Path

sys.dont_write_bytecode = True
from proof_inputs import (CLAIMS, DOCS, KINDS, LEDGER, RETIRED, VIEW, Inputs, build_inputs, digest,
                          execute, safe, test_groups)

ROOT = Path(__file__).resolve().parents[1]
TEXT = {"claim", "for_each", "boundary", "assumes", "case", "review", "status", "open", "contract"}
LISTS = (KINDS - {"contract"}) | {"requires"}
STATUS = ("partial", "gap", "limit", "unavailable")
EVIDENCE = {"argument": "written", "compare": "differential", "tests": "regression"}
ID = re.compile("[a-z]+(?:-[a-z0-9]+)+")
HASH = re.compile("[a-f0-9]{64}")


def fingerprint(value):
    return digest(json.dumps(value, sort_keys=True, separators=(",", ":")).encode())


def label(value):
    return isinstance(value, str) and bool(value.strip()) and len(value.splitlines()) == 1 and value.isprintable()


def strings(values):
    return (isinstance(values, list) and bool(values) and all(map(label, values))
            and len(set(values)) == len(values))


def evidence(record):
    return [kind for field, kind in EVIDENCE.items() if record.get(field)]


def shape(key, record):
    if not ID.fullmatch(key) or not isinstance(record, dict):
        return "expected a [family-name] table"
    if extra := record.keys() - TEXT - LISTS - {"control"}:
        return "unknown fields " + ", ".join(sorted(extra)) + ", check the schema"
    if missing := {k for k in TEXT if not label(record.get(k))}:
        return "supply nonempty " + ", ".join(sorted(missing))
    if bad := {k for k in LISTS if k in record and not strings(record[k])}:
        return "supply distinct references for " + ", ".join(sorted(bad))
    if "code" not in record:
        return "supply code references"
    if record["status"] not in STATUS:
        return "choose a status from " + ", ".join(STATUS)
    if not (record.get("tests") or record.get("compare")) and record["status"] == "partial":
        return "cite an executable check or describe a gap"
    if set(record.get("tests", [])) & set(record.get("compare", [])):
        return "classify each test only once"
    if "compare" in record and not label(record.get("control")):
        return "describe the independent calculation and any shared logic in control"
    if "control" in record and "compare" not in record:
        return "supply comparison tests in compare or remove control"


def counts(records):
    return {
        "active": len(records),
        "evidence": {kind: sum(kind in evidence(r) for r in records.values())
                     for kind in EVIDENCE.values()},
        "status": {status: sum(r["status"] == status for r in records.values()) for status in STATUS},
    }


class Inventory:
    def __init__(self, root):
        self.root = root
        self.inputs = Inputs(root)
        self.errors = list(self.inputs.index())
        self.records = {}
        self.lines = {}
        self.keys = defaultdict(set)  # direct inputs per claim
        self.dependencies = {}
        self.owners = defaultdict(set)  # reverse index, by path
        self.parents = defaultdict(set)  # readers of an obligation
        self.stamps = {}
        self.load()
        self.resolve()
        self.freshness()
        if not self.errors:
            self.rendered = view(self)
            self.pages()

    def read(self, path):
        try:
            return tomllib.loads(self.inputs.read(path).decode())
        except ValueError as exc:
            self.errors.append(f"{path} — fix missing or invalid TOML (check duplicate IDs). {exc}")
            return {}

    def load(self):
        for file in sorted((self.root / CLAIMS).glob("*.toml")):
            path = file.relative_to(self.root).as_posix()
            tables = self.read(path)
            if not tables:
                self.errors.append(f"{path} — add a claim or remove the empty family file")
                continue
            # Line numbers are only for browsing the generated page.
            for i, line in enumerate(self.inputs.read(path).decode().splitlines(), 1):
                if match := re.fullmatch(r"\[([a-z0-9-]+)]\s*(?:#.*)?", line):
                    self.lines[match[1]] = i
            for key, record in tables.items():
                problem = shape(key, record)
                if key in self.records:
                    problem = "duplicate ID, keep a single record"
                elif not key.startswith(file.stem + "-"):
                    problem = "put the ID in its family file"
                elif key not in self.lines:
                    problem = "write a plain [family-name] heading at the start of its line"
                if problem:
                    self.errors.append(f"{path} [{key}] — {problem}")
                    continue
                self.records[key] = record
                self.owners[path].add(key)
        if not self.records:
            self.errors.append(f"{CLAIMS} — no active claims, restore the inventory")
        retired = self.read(RETIRED)
        self.retired = {}
        ledger = self.read(LEDGER)
        self.reviews, self.previous, self.retirements = {}, {}, {}
        if not {"inputs", "reviews"} <= ledger.keys() or ledger.keys() - {"inputs", "reviews", "retired"} or (
                not all(isinstance(v, dict) for v in ledger.values())):
            self.errors.append(f"{LEDGER} — restore the inputs, reviews and optional retired tables")
            return
        for key, review in ledger["reviews"].items():
            if (not ID.fullmatch(key) or not isinstance(review, list) or len(review) != 3
                    or not all(map(label, review)) or not HASH.fullmatch(review[0])
                    or (review[1] != "none" and review[1] != "+".join(
                        k for k in EVIDENCE.values() if k in review[1].split("+")))):
                self.errors.append(f"{LEDGER} [{key}] — restore the fingerprint, evidence kinds and rationale")
            else:
                self.reviews[key] = review
        for name, index in (("inputs", self.previous), ("retired", self.retirements)):
            for key, value in ledger.get(name, {}).items():
                if not label(value) or not HASH.fullmatch(value):
                    self.errors.append(f"{LEDGER} — restore the input fingerprint for {key}")
                else:
                    index[key] = value
        for key in sorted(self.retirements.keys() - retired.keys()):
            self.errors.append(f"{key} — restore the permanent retirement record")
        for key in sorted(self.reviews.keys() - self.records.keys() - retired.keys()):
            self.errors.append(f"{key} — restore this claim or record its retirement in {RETIRED}")
        for key, old in retired.items():
            if (not ID.fullmatch(key) or key in self.records or key not in self.reviews or not isinstance(old, dict)
                    or set(old) != {"to", "reason"} or not label(old["reason"])
                    or not strings(old["to"]) or not set(old["to"]) <= self.records.keys()):
                self.errors.append(f"{key} — keep the old review and give a reason and active successors")
            else:
                self.retired[key] = old

    def resolve(self):
        implemented, operations, written = set(), set(), set()
        for key, record in self.records.items():
            for kind in sorted(KINDS):
                refs = [record[kind]] if kind == "contract" else record.get(kind, [])
                for ref in refs:
                    try:
                        self.keys[key].add(self.inputs.validate(kind, ref))
                    except OSError as exc:
                        self.errors.append(f"{key} — check test manifest ({exc.strerror})")
                    except (SyntaxError, ValueError, AttributeError, TypeError) as exc:
                        self.errors.append(f"{key} — {kind} {ref} — {exc}")
                    path = ref.split("#")[0]
                    self.owners[path].add(key)
                    self.owners[ref].add(key)
                    if kind == "code":
                        implemented.add(path)
                        operations.add(ref)
                    if kind == "argument":
                        written.add(path)
            self.dependencies[key] = build_inputs(self.keys[key], self.inputs.sources | self.inputs.checks)
            for path in self.dependencies[key]:
                try:
                    self.keys[key].add(self.inputs.validate("support", path))
                except ValueError as exc:
                    self.errors.append(f"{key} — build input {path} — {exc}")
                self.owners[path].add(key)
            for dep in record.get("requires", []):
                if dep not in self.records:
                    self.errors.append(f"{key} — unknown prerequisite {dep}, use an active ID")
                self.parents[dep].add(key)
        self.unclassified = sorted((self.inputs.sources - implemented)
                                   | (self.inputs.checks - self.owners.keys())
                                   | (self.inputs.articles - written))
        for path in self.unclassified:
            role = "implementation" if path in self.inputs.sources else "evidence"
            self.errors.append(f"{path} — unclassified {role}, cite its role in an obligation")
        self.unmapped = sorted(self.inputs.operations - operations)
        for ref in self.unmapped:
            self.errors.append(f"{ref} — unclassified operation, add a code reference or a new obligation")

    def pages(self):
        self.errors.extend(self.inputs.links(VIEW, self.rendered, self.rendered))
        for path, link in (("README.md", "docs/proofs/coverage.md"),
                           (DOCS + "/README.md", "coverage.md"),
                           (DOCS + "/coverage.md", "inventory.md")):
            try:
                if link + ")" not in self.inputs.read(path).decode():
                    self.errors.append(f"{path} — restore the link to {link}")
            except ValueError as exc:
                self.errors.append(f"{path} — {exc}")
        for page in sorted((self.root / DOCS).glob("*.md")):
            path = page.relative_to(self.root).as_posix()
            if path != VIEW:
                try:
                    self.errors.extend(self.inputs.links(path, self.inputs.read(path).decode(), self.rendered))
                except ValueError as exc:
                    self.errors.append(f"{path} — {exc}")

    def stamp(self, key, visiting):
        if key not in self.records:
            return None
        if key in visiting:
            self.errors.append(f"{key} — circular prerequisites, separate the shared assumption")
            return None
        if key not in self.stamps:
            files = {f: self.inputs.hashes[f] for f in self.keys[key]}
            requires = {k: self.stamp(k, visiting | {key}) for k in self.records[key].get("requires", [])}
            self.stamps[key] = fingerprint([self.records[key], files, requires])
        return self.stamps[key]

    def freshness(self):
        self.changed = sorted(k for k, v in self.inputs.hashes.items() if self.previous.get(k) != v)
        self.removed = sorted(self.previous.keys() - self.inputs.hashes.keys())
        self.stale = []
        for key, record in self.records.items():
            stamp = self.stamp(key, set())
            kinds = "+".join(evidence(record)) or "none"
            if (self.reviews.get(key, [])[:2] != [stamp, kinds]
                    or self.keys[key].intersection(self.changed)):
                self.stale.append(key)
        self.old_stamps = {k: fingerprint([record, self.reviews.get(k)]) for k, record in self.retired.items()}
        self.stale += sorted(k for k, v in self.old_stamps.items() if self.retirements.get(k) != v)
        self.stale.sort()
        if self.removed and not self.stale:
            self.errors.append(f"{LEDGER} — orphaned inputs, restore the ledger and inspect the deletion")
        self.token = fingerprint([self.reviews, self.previous, self.retirements, self.old_stamps, self.stamps])[:20]

    def dependents(self, keys):
        seen = set(keys)
        pending = list(keys)
        while pending:
            for key in self.parents[pending.pop()] - seen:
                pending.append(key)
                seen.add(key)
        return seen

    def affected(self, paths):
        return {key for path in paths for key in self.owners.get(path, ())}

    def summary(self):
        families = sorted({key.split("-")[0] for key in self.records})
        return {
            **counts(self.records), "retired": len(self.retired),
            "scope": {"source_files": len(self.inputs.sources), "operations": len(self.inputs.operations),
                      "check_files": len(self.inputs.checks), "articles": len(self.inputs.articles)},
            "retired_evidence": {kind: sum(kind in self.reviews[k][1].split("+")
                                           for k in self.retired if k in self.reviews)
                                 for kind in EVIDENCE.values()},
            "families": {family: counts({k: r for k, r in self.records.items()
                                         if k.startswith(family + "-")}) for family in families},
        }

    def details(self, key):
        record = self.records[key]
        return {
            **record, "evidence": evidence(record), "used_by": sorted(self.parents[key]),
            "current": self.stamps[key], "build_inputs": self.dependencies[key],
            "reviewed": self.reviews.get(key), "needs_review": key in self.stale,
            "changed_prerequisites": [k for k in record.get("requires", []) if k in self.stale],
            "changed": sorted(self.keys[key].intersection(self.changed)),
            "commands": [shlex.join(cmd) for _, cmd, _ in test_groups([record], self.inputs.targets)],
        }

    def review(self, keys, token, why):
        if (not self.stale or sorted(keys) != self.stale or token != self.token
                or not label(why) or len(why.strip()) < 20):
            raise ValueError("review requires the displayed token, every listed ID and a specific rationale")
        for key in self.stale:
            if key in self.retired:
                continue
            kinds = "+".join(evidence(self.records[key])) or "none"
            self.reviews[key] = [self.stamps[key], kinds, why]
        lines = ["[inputs]"]
        for ref, sha in sorted(self.inputs.hashes.items()):
            lines.append(f'{json.dumps(ref)} = "{sha}"')
        lines.extend(["", "[reviews]"])
        for key, review in sorted(self.reviews.items()):
            lines.append(f"{key} = {json.dumps(review, ensure_ascii=False)}")
        if self.old_stamps:
            lines.extend(["", "[retired]"])
            lines.extend(f'{key} = "{sha}"' for key, sha in sorted(self.old_stamps.items()))
        write(self.root / LEDGER, "\n".join(lines) + "\n")
        self.previous = self.inputs.hashes
        self.retirements = self.old_stamps
        self.freshness()


def write(path, text):
    if path.resolve() != path:
        raise ValueError("refusing to write through a link, restore the regular file first")
    path.write_text(text, encoding="utf-8")


def prose(text):
    """Keep record prose literal when rendered as Markdown."""
    return re.sub(r"([\\*_\x60\[\]])", r"\\\1", html.escape(text, quote=False))


def file_links(record, fields):
    files = dict.fromkeys(ref.partition("#")[0] for field in fields for ref in record.get(field, []))
    return ", ".join(f"[{path}](../../{path.replace(' ', '%20')})" for path in files)


def id_links(keys):
    return ", ".join(f"[{key}](#{key})" for key in keys)


def view(inv):
    info = inv.summary()
    lines = [
        "# Correctness inventory", "",
        "[Scope, interpretation and review procedure](coverage.md)", "",
        f"{info['active']} active obligations and {info['retired']} retired IDs. "
        "Evidence columns overlap. Each counts distinct active IDs. "
        "Each record links the decision to assumptions, boundary cases and review triggers. "
        "Use the command line for named functions and runnable checks.", "",
        "The scan covers {source_files} source and build files, {operations} named operations, "
        "{check_files} check inputs and {articles} proof articles.".format(**info["scope"]), "",
        "| Family | Active | Written | Differential | Regression | Partial | Gap | Limit | Unavailable |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for name, count in [*info["families"].items(), ("Total", info)]:
        title = f"[{name}](#{name})" if name != "Total" else name
        values = [title, count["active"], *count["evidence"].values(), *count["status"].values()]
        lines.append("| " + " | ".join(map(str, values)) + " |")
    for family in info["families"]:
        lines.extend(["", f"## {family}", "", f"[Full records](claims/{family}.toml)", ""])
        for key, r in sorted(inv.records.items()):
            if not key.startswith(family + "-"):
                continue
            links = [f"[Record](claims/{family}.toml#L{inv.lines[key]})", f"[Contract](../../{r['contract']})"]
            links.extend(f"[Argument {n}](../../{ref})" for n, ref in enumerate(r.get("argument", []), 1))
            lines.extend([f"### {key}", "", prose(r["claim"]), "",
                          f"**{r['status'].capitalize()}** {prose(r['open'])}", ""])
            if "control" in r:
                lines.extend(["**Comparison** " + prose(r["control"]), ""])
            lines.extend([" · ".join(links), "", "* Source — " + file_links(r, ["code"])])
            for field, title in (("compare", "Compare"), ("tests", "Regression")):
                if field in r:
                    lines.append(f"* {title} — " + file_links(r, [field]))
            if "requires" in r:
                lines.append("* Requires " + id_links(r["requires"]))
            if inv.parents[key]:
                lines.append("* Used by " + id_links(sorted(inv.parents[key])))
            lines.append("")
    if inv.retired:
        counts = ", ".join(f"{n} {k}" for k, n in info["retired_evidence"].items())
        lines.extend(["## Retired IDs", "", f"Evidence at retirement among these IDs included {counts}.", ""])
        for key, r in sorted(inv.retired.items()):
            lines.append(f"* {key} ({inv.reviews[key][1]}) → {id_links(r['to'])}. {prose(r['reason'])}")
    return "\n".join(lines).rstrip() + "\n"


def comparison(inv, base):
    def git(*args):
        result = subprocess.run(["git", "-C", str(inv.root), "--no-optional-locks", *args],
                                stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                env={**os.environ, "GIT_NO_LAZY_FETCH": "1"})
        if result.returncode:
            raise ValueError("comparison base unavailable, select a local commit or use explicit paths")
        return result.stdout

    if git("rev-parse", "--show-prefix").strip():
        raise ValueError("comparison base unavailable in this export, use explicit paths")
    commit = git("rev-parse", "--verify", "--end-of-options", base + "^{commit}").decode().strip()
    flags = ("--no-ext-diff", "--no-textconv", "--no-renames", "--name-only", "-z", commit, "--")
    changed = git("diff", *flags) + git("diff", "--cached", *flags)
    new = git("ls-files", "-z", "--others", "--exclude-standard")
    paths = {os.fsdecode(p) for p in (changed + new).split(b"\0") if p and safe(os.fsdecode(p))}
    # A removed input can no longer be found in the new reverse index.
    before = {}
    inventory = git("ls-tree", "-r", "--name-only", "-z", commit, "--", CLAIMS, RETIRED)
    for path in inventory.decode().split("\0"):
        if path.endswith(".toml"):
            saved = tomllib.loads(git("show", f"{commit}:{path}").decode())
            if path == RETIRED:
                for key in sorted(saved.keys() - inv.retired.keys()):
                    inv.errors.append(f"{key} — retired at comparison base, restore the permanent redirect")
            else:
                before.update(saved)
    old = set(inv.records.keys() - before.keys())
    for key, record in before.items():
        if not isinstance(record, dict) or not isinstance(record.get("contract"), str):
            raise ValueError("cannot compare a malformed base record, use explicit paths")
        if key not in inv.records and key not in inv.retired:
            inv.errors.append(f"{key} — missing since comparison base, record a retirement")
        if record != inv.records.get(key):
            old.add(key)
        refs = []
        for field in KINDS:
            values = [record[field]] if field == "contract" else record.get(field, [])
            if not isinstance(values, list) or not all(isinstance(v, str) for v in values):
                raise ValueError("cannot compare a malformed base reference, use explicit paths")
            refs.extend(values)
        if any(v.partition("#")[0] in paths for v in refs) or any(build_inputs(refs, paths)):
            old.add(key)
    return paths, old


def report(inv, keys, paths, direct, problems):
    return {
        "summary": inv.summary(), "errors": problems, "unclassified": inv.unclassified,
        "unclassified_operations": inv.unmapped,
        "changed_inputs": inv.changed, "removed_inputs": inv.removed, "needs_review": inv.stale,
        "review_token": inv.token if inv.stale and not inv.errors else None,
        "paths": sorted(paths), "direct": sorted(direct), "dependent": sorted(keys - direct),
        "records": {key: inv.details(key) for key in sorted(keys) if key in inv.records},
        "retired": {key: {**r, "reviewed": inv.reviews.get(key)} for key, r in inv.retired.items()
                    if isinstance(r, dict) and strings(r.get("to"))},
    }


def display(data, action, verbose):
    count = data["summary"]
    print(f"{count['active']} active obligations, {count['retired']} retired")
    for field in ("evidence", "status"):
        print(", ".join(f"{n} {name}" for name, n in count[field].items()))
    if action == "impact":
        print("Direct  " + (", ".join(data["direct"]) or "none"))
        print("Dependent  " + (", ".join(data["dependent"]) or "none"))
        if not verbose:
            runnable = [key for key, r in data["records"].items() if r["commands"]]
            if runnable:
                print("Suggested checks  python3 tools/proofs.py run " + " ".join(runnable))
            print("Use show ID to inspect assumptions, callers and review triggers.")
    for key, r in data["records"].items():
        if action == "impact" and not verbose:
            print(f"{key} [{r['status']}]  {r['claim']}")
            if not r["commands"]:
                print("  No executable check  " + r["open"])
            continue
        if not verbose and action not in ("show", "impact") and r["status"] == "partial":
            continue
        print(f"\n{key} [{r['status']}]  {r['claim']}")
        fields = ("for_each", "boundary", "assumes", "case", "requires", "used_by", "code",
                  "contract", "argument", "compare", "control", "tests", "support", "build_inputs", "evidence",
                  "open", "review", "changed", "changed_prerequisites")
        for field in fields if verbose or action == "show" else ("open", "review"):
            if value := r.get(field):
                print(f"  {field}  " + (", ".join(value) if isinstance(value, list) else value))
        if action in ("show", "impact") or verbose:
            if r["reviewed"]:
                print("  Last review  " + r["reviewed"][2])
            if r["commands"]:
                print(f"  python3 tools/proofs.py run {key}")
            if action == "show" or verbose:
                for cmd in r["commands"]:
                    print("  " + cmd)
    for key, r in sorted(data["retired"].items()):
        if "to" in r:
            print(f"{key} retired → {', '.join(r['to'])}")
    for step in data["executed"]:
        if step["passed"]:
            print(f"Passed {len(step['required'])} required test names")
    for note in data["pending"]:
        print("PENDING  " + note)
    for problem in data["errors"]:
        print("ERROR  " + problem)
    if token := data["review_token"]:
        print("After inspection and reruns use review with --because and --expect " + token)
        print("Review IDs  " + " ".join(data["needs_review"]))


def main(argv=None, root=ROOT):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", nargs="?", default="check",
                        choices=["check", "show", "impact", "run", "review", "render"])
    parser.add_argument("items", nargs="*", help="claim IDs, or checkout-relative paths for impact")
    parser.add_argument("--base", help="local Git revision for impact, compared with the working tree")
    parser.add_argument("--json", action="store_true", help="emit the inventory and diagnostics as JSON")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--expect", help="token printed for this exact set of changes")
    parser.add_argument("--because", help="what was checked and why the evidence applies")
    args = parser.parse_intermixed_args(argv)
    if args.base and args.action != "impact":
        parser.error("--base requires impact")
    if (args.expect or args.because) and args.action != "review":
        parser.error("--expect and --because require review")
    if args.action in ("check", "render") and args.items:
        parser.error("use show for specific claims")
    if args.action in ("show", "run", "review") and not args.items:
        parser.error("supply at least one claim ID")
    try:
        inv = Inventory(root)
        paths = set()
        direct = keys = set(inv.records)
        if args.action == "impact":
            if not all(safe(item.partition("#")[0]) for item in args.items):
                raise ValueError("use checkout-relative source, record, document or test paths")
            for item in args.items:
                if "#" in item and item not in inv.owners:
                    raise ValueError("unknown reference, use the file path to see all of its claims")
            paths = set(args.items)
            old = set()
            if args.base or not paths:
                changed, old = comparison(inv, args.base or "HEAD")
                paths |= changed
            # A comparison knows which individual records changed. An explicit file
            # query should still show every owner of the named file.
            sources = {p for p in paths if not p.startswith(CLAIMS + "/")}
            direct = inv.affected(sources | set(args.items)) | old
            for key in direct.intersection(inv.retired):
                record = inv.retired[key]
                if isinstance(record, dict) and strings(record.get("to")):
                    direct.update(record["to"])
            keys = inv.dependents(direct)
        elif args.items:
            direct = keys = set(args.items)
            if keys - inv.records.keys() - inv.retired.keys():
                raise ValueError("unknown claim ID, see " + VIEW)
            if args.action == "run" and keys - inv.records.keys():
                raise ValueError("select an active claim to run")
        if args.action == "review" and not inv.errors:
            inv.review(args.items, args.expect, args.because)
        problems, pending, executed = inv.errors.copy(), [], []
        if inv.stale:
            for key in inv.stale:
                changed = sorted(inv.keys[key].intersection(inv.changed))
                inherited = inv.details(key)["changed_prerequisites"] if key in inv.records else []
                detail = "retirement" if key in inv.retired else ", ".join(changed + inherited) or "record changed"
                pending.append(f"{key} — review required ({detail}), inspect the diff and rerun checks")
        if inv.removed:
            pending.append("review removed inputs — " + ", ".join(inv.removed))
        if not inv.errors:
            if args.action == "render" and not pending:
                write(root / VIEW, inv.rendered)
            elif not (root / VIEW).is_file() or inv.inputs.read(VIEW) != inv.rendered.encode():
                pending.append(f"{VIEW} — stale view, run python3 tools/proofs.py render after review")
        if args.action not in ("review", "run"):
            problems += pending
            pending = []
        if args.action == "run" and not inv.errors:
            groups = test_groups([inv.records[k] for k in keys], inv.inputs.targets)
            for key in sorted(keys):
                if not inv.details(key)["commands"]:
                    problems.append(f"{key} — no executable test, inspect the open work")
            for selector, command, names in groups:
                owners = defaultdict(set)
                for key in keys:
                    for field in ("tests", "compare"):
                        for ref in inv.records[key].get(field, []):
                            if inv.inputs.targets[ref] == selector:
                                owners[key].add(ref.partition("#")[2])
                if not args.json:
                    print(shlex.join(command), flush=True)
                problem, missing = execute(root, command, names)
                executed.append({"command": shlex.join(command), "claims": sorted(owners),
                                 "required": sorted(names), "passed": not problem, "missing": sorted(missing)})
                if problem:
                    failed = sorted(k for k, tests in owners.items() if tests & missing)
                    problems.append(f"{', '.join(failed)} — {problem} — {shlex.join(command)}")
        data = report(inv, keys, paths, direct, problems)
        data.update(executed=executed, pending=pending)
        if args.json:
            print(json.dumps(data, ensure_ascii=False, sort_keys=True))
        else:
            display(data, args.action, args.verbose)
        return int(bool(problems))
    except (ValueError, OSError) as exc:
        reason = exc.strerror if isinstance(exc, OSError) else str(exc)
        print(json.dumps({"errors": [reason]}) if args.json else "ERROR  " + reason)
        return 2


if __name__ == "__main__":
    sys.exit(main())
