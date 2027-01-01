"""Offline checks for the file, symbol, document and test references in claims."""

import ast
import hashlib
import posixpath
import re
import subprocess
import sys
import tomllib
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import unquote

DOCS = "docs/proofs"
CLAIMS = f"{DOCS}/claims"
VIEW = f"{DOCS}/inventory.md"
LEDGER = f"{DOCS}/reviews.toml"
RETIRED = f"{DOCS}/retired.toml"

# Walk from named roots, including new files in a worktree or an export.
# Do not use the Git index or depend on a build for scope discovery.
SOURCES = (
    "src/**/*.rs", "cli/src/**/*.rs", "bitfront-*/src/**/*.rs",
    "bitfront-c/include/**/*.h", "bitfront-c/sonames.txt", "bitfront-py/python/**/*.py",
    "bitfront-py/python/**/*.pyi", "bitfront-py/merge_wheels.py",
    "bitfront-py/pyproject.toml", "bitfront-c/CMakeLists.txt",
    "build.rs", "bitfront-*/build.rs", "Cargo.toml", "Cargo.lock",
    "bitfront-*/Cargo.toml", "bitfront-*/Cargo.lock", ".cargo/config*",
)
CHECKS = (
    "tests/**/*.rs", "tests/fixtures/**/*", "cli/tests/**/*.rs", "cli/tests/*.tsv",
    "skills/bitfront/SKILL.md", "tools/proof_wasi.cjs",
    "bitfront-py/tests/**/*.py", "bitfront-c/tests/**/*", "fuzz/Cargo.*",
    "fuzz/src/**/*.rs", "fuzz/fuzz_targets/**/*.rs",
)
KINDS = {"code", "contract", "argument", "support", "tests", "compare"}
TEST = re.compile(r"(?m)^\s*#\[test\]\s*(?:#\[[^\n]+\]\s*)*fn\s+(\w+)\s*\(")
WIDTH32 = re.compile(r'#\[cfg\(\s*target_pointer_width\s*=\s*"32"\s*\)\]')
WASI = ("--target", "wasm32-wasip1", "--no-default-features", "--config",
        'target.wasm32-wasip1.runner="node tools/proof_wasi.cjs"')
SYMBOL = re.compile(
    r'(?m)^[ \t]*(?:(?P<visibility>pub(?:\([^)]*\))?)\s+)?(?:(?:async|unsafe)\s+)*'
    r'(?P<abi>extern "C"\s+)?(?P<kind>const\s+fn|fn|struct|enum|trait|type|mod|const|static)'
    r'\s+(?P<name>\w+)\b'
)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def scoped(root, patterns):
    return {p.relative_to(root).as_posix() for pattern in patterns
            for p in root.glob(pattern) if p.is_file() or p.is_symlink()}


def safe(path):
    return (re.fullmatch(r"[\w./ -]+", path) and path == Path(path).as_posix()
            and not path.startswith("/") and not {"..", "."}.intersection(Path(path).parts)
            and path.split("/")[0] in {
                "src", "tests", "cli", "bitfront-c", "bitfront-py", "fuzz", "docs",
                "Cargo.toml", "Cargo.lock", ".cargo", "build.rs", "README.md", "skills", "examples", "tools",
            })


def headings(text):
    """GitHub-style slugs for the plain ATX headings used here. Ignore code."""
    found = {}
    fence = None
    for i, line in enumerate(text.splitlines(keepends=True)):
        if fence:
            if line.startswith(fence):
                fence = None
        elif line.startswith(("~~~", chr(96) * 3)):
            fence = line[:3]
        elif match := re.match(r"^(#{1,6})\s+(.+?)\s*$", line):
            slug = re.sub(r"[^\w -]", "", match[2].lower()).replace(" ", "-")
            key = slug
            n = 0
            while key in found:
                n += 1
                key = f"{slug}-{n}"
            found[key] = (i, len(match[1]))
    return found


def section(text, anchor, index=None):
    if index is None:
        index = headings(text)
    if anchor not in index:
        raise ValueError("missing heading, correct the anchor or restore the heading")
    start, level = index[anchor]
    end = next((i for i, depth in index.values() if i > start and depth <= level), None)
    return "".join(text.splitlines(keepends=True)[start:end]).encode()


def target(root, path):
    """Return a selector, never a command supplied by a record."""
    if Path(path).parent == Path("bitfront-py/tests") and Path(path).match("test_*.py"):
        return ("python", Path(path).name)
    if path.startswith("bitfront-c/tests/") and path.endswith((".c", ".cpp")):
        return ("ctest",)
    if not path.endswith(".rs"):
        raise ValueError("use a Rust, Python or SDK consumer test file")
    for package in ("bitfront-c", "bitfront-py"):
        if path.startswith(package + "/src/") and (root / package / "src/lib.rs").is_file() and (
                root / package / "Cargo.toml").is_file():
            return ("--manifest-path", package + "/Cargo.toml", "--lib")
    manifest = tomllib.loads((root / "Cargo.toml").read_text(encoding="utf-8"))
    if path.startswith("src/") and (root / "src/lib.rs").is_file():
        return ("--lib",)
    if path.startswith("cli/src/"):
        if any(t.get("name") == "bitfront" and t.get("path") == "cli/src/main.rs"
               for t in manifest.get("bin", [])) and (root / "cli/src/main.rs").is_file():
            return ("--bin", "bitfront")
    if path.startswith("cli/tests/"):
        if any(t.get("name") == "cli" and t.get("path") == "cli/tests/cli.rs"
               for t in manifest.get("test", [])) and (root / "cli/tests/cli.rs").is_file():
            return ("--test", "cli")
    if path.startswith("tests/") and manifest.get("package", {}).get("autotests", True):
        name = path.split("/")[1].removesuffix(".rs")
        if (root / "tests" / f"{name}.rs").is_file():
            return ("--test", name)
    raise ValueError("missing test target, check the manifest and test root")


def consumers(cmake, file):
    """The SDK's consume(name file ...) registrations and frozen client."""
    name = re.escape(Path(file).name)
    found = set()
    if "add_test(NAME ${name} COMMAND ${name})" in cmake:
        found.update(re.findall(rf"(?m)^consume\((\w+)\s+{name}\s", cmake))
    if re.search(rf"(?m)^add_executable\(abi_v1\s+{name}\)", cmake) and re.search(
            r"(?m)^add_test\(NAME abi_v1 COMMAND ", cmake):
        found.add("abi_v1")
    return found


def build_inputs(refs, paths):
    """Track the root build, plus packages used by a claim's source and checks."""
    prefixes = {""}
    for ref in refs:
        package = ref.partition("/")[0]
        if package in ("bitfront-py", "bitfront-c", "fuzz"):
            prefixes.add(package + "/")
    files = {p + file for p in prefixes for file in ("Cargo.toml", "Cargo.lock", "build.rs")}
    if "bitfront-c/" in prefixes:
        files.add("bitfront-c/tests/CMakeLists.txt")
    if "fuzz/" in prefixes:
        files.add("fuzz/src/lib.rs")
    return sorted((files & paths) | {path for path in paths if path.startswith(".cargo/config")})


def declarations(path, text):
    """Yield (stable name, requires an explicit owner), without a build."""
    if path.endswith(".rs"):
        for item in SYMBOL.finditer(text):
            function = item["kind"].endswith("fn")
            yield item["name"], function and (item["visibility"] == "pub" or bool(item["abi"]))
    if path.endswith(".pyi"):
        for node in ast.parse(text).body:
            if isinstance(node, ast.FunctionDef) and not node.name.startswith("_"):
                yield node.name, True
            if isinstance(node, ast.ClassDef) and not node.name.startswith("_"):
                for method in node.body:
                    if isinstance(method, ast.FunctionDef) and (
                            not method.name.startswith("_") or method.name == "__new__"):
                        yield f"{node.name}.{method.name}", True


class Inputs:
    def __init__(self, root):
        self.root = root
        self.sources = scoped(root, SOURCES)
        self.checks = scoped(root, CHECKS)
        self.checks.update(p for p in self.sources if "tests" in Path(p).parts
                           or Path(p).name == "tests.rs" or p.endswith("_tests.rs"))
        self.sources -= self.checks
        self.articles = scoped(root, (DOCS + "/*.md",)) - {
            VIEW, DOCS + "/README.md", DOCS + "/coverage.md", DOCS + "/measurements.md",
        }
        self.data = {}
        self.hashes = {}
        self.targets = {}
        self.selectors = {}
        self.names = {}
        self.width32 = set()
        self.matches = Counter()
        self.symbols = {}
        self.operations = set()
        self.sections = {}
        self.anchors = {}

    def selector(self, path):
        if path not in self.selectors:
            self.selectors[path] = target(self.root, path)
        return self.selectors[path]

    def index(self):
        for path in sorted(self.sources | self.checks):
            if not path.endswith((".rs", ".pyi")) or path.startswith("fuzz/"):
                continue
            try:
                text = self.read(path).decode()
                if path.endswith(".rs"):
                    tests = list(TEST.finditer(text))
                    names = [m[1] for m in tests]
                    self.width32.update(f"{path}#{m[1]}" for m in tests if WIDTH32.search(m[0]))
                    self.names[path] = set(names)
                    if names:
                        try:
                            selector = self.selector(path)
                        except (ValueError, OSError, TypeError, AttributeError):
                            # Report a broken target against its actual owner during validation.
                            pass
                        else:
                            self.matches.update((selector, name) for name in names)
                if path not in self.sources:
                    continue
                self.symbols[path] = set()
                for name, exposed in declarations(path, text):
                    self.symbols[path].add(name)
                    if exposed:
                        self.operations.add(f"{path}#{name}")
            except (ValueError, SyntaxError) as exc:
                yield f"{path} — cannot index declarations, inspect source — {exc}"

    def read(self, path):
        if path not in self.data:
            location = self.root / path
            if not safe(path) or location.resolve() != location:
                raise ValueError("use a regular checkout-relative input")
            if not location.is_file():
                raise ValueError("missing file, restore it or update the reference")
            try:
                self.data[path] = location.read_bytes()
            except OSError as exc:
                raise ValueError(f"cannot read input ({exc.strerror})") from None
        return self.data[path]

    def validate(self, kind, ref):
        path, _, name = ref.partition("#")
        data = self.read(path)
        if "#" in ref and not name:
            raise ValueError("remove the empty fragment or supply a name")
        key = path
        if kind in ("contract", "argument"):
            if not path.endswith(".md") or not name or path == VIEW:
                raise ValueError("cite a Markdown file and heading")
            if kind == "argument" and path not in self.articles:
                raise ValueError("link a worked proof article")
            key = ref
            if ref not in self.sections:
                text = data.decode()
                if path not in self.anchors:
                    self.anchors[path] = headings(text)
                self.sections[ref] = section(text, name, self.anchors[path])
            data = self.sections[ref]
        elif kind in ("tests", "compare"):
            if path not in self.checks and path not in self.sources:
                raise ValueError("select a test within the inventory scope")
            selector = self.selector(path)
            if path not in self.names:
                text = data.decode()
                if selector[0] == "python":
                    methods = [n.name for c in ast.parse(text).body
                               if isinstance(c, ast.ClassDef) for n in c.body
                               if isinstance(n, ast.FunctionDef) and n.name.startswith("test")]
                    self.names[path] = set(methods)
                    self.matches.update((selector, method) for method in methods)
                elif selector[0] == "ctest":
                    self.names[path] = consumers(self.read("bitfront-c/tests/CMakeLists.txt").decode(), path)
                else:
                    raise ValueError("use an indexed Rust test target")
            if not re.fullmatch(r"[a-zA-Z_]\w*", name) or name not in self.names[path]:
                raise ValueError("missing test, name an existing test function or SDK test")
            if self.matches[selector, name] > 1:
                raise ValueError("ambiguous test name, use distinct names within each test target")
            if selector == ("--lib",) and ref in self.width32:
                self.read("tools/proof_wasi.cjs")
                selector = WASI + selector
            self.targets[ref] = selector
        elif kind == "code":
            if path not in self.sources:
                raise ValueError("use a production source in scope")
            if name and name not in self.symbols.get(path, set()):
                raise ValueError("missing declaration, check its file and name")
        elif name or (path not in self.checks and path not in self.sources):
            raise ValueError("cite a whole supporting source or test in scope")
        if key not in self.hashes:
            self.hashes[key] = digest(data)
        return key

    def links(self, path, text, inventory):
        """Check simple inline local links used in the proof pages, ignoring fenced examples."""
        fence = None
        for line in text.splitlines():
            if fence:
                if line.startswith(fence):
                    fence = None
            elif line.startswith(("~~~", chr(96) * 3)):
                fence = line[:3]
            else:
                for ref in re.findall(r"\]\(([^()\s]+)\)", line):
                    if "://" in ref or ref.startswith("mailto:"):
                        continue
                    file, _, anchor = ref.partition("#")
                    file = unquote(file)
                    other = posixpath.normpath(posixpath.join(posixpath.dirname(path), file)) if file else path
                    try:
                        raw = inventory if other == VIEW else self.read(other)
                        if anchor:
                            if isinstance(raw, bytes):
                                raw = raw.decode()
                            if other.startswith(CLAIMS + "/") and re.fullmatch(r"L[1-9]\d*", anchor):
                                if int(anchor[1:]) > len(raw.splitlines()):
                                    raise ValueError("repair the record link")
                                continue
                            if other not in self.anchors:
                                self.anchors[other] = headings(raw)
                            if not other.endswith(".md") or anchor not in self.anchors[other]:
                                raise ValueError("repair the heading link")
                    except ValueError as exc:
                        yield f"{path} — broken link {ref} — {exc}"


def test_groups(records, targets):
    groups = defaultdict(set)
    for record in records:
        for ref in record.get("tests", []) + record.get("compare", []):
            if ref in targets:
                groups[targets[ref]].add(ref.partition("#")[2])
    for selector, names in sorted(groups.items()):
        if selector[0] == "python":
            command = ["python3", "-m", "unittest", "discover", "-v", "-s", "bitfront-py/tests",
                       "-p", selector[1]]
            for name in sorted(names):
                command.extend(["-k", name])
        elif selector[0] == "ctest":
            command = ["ctest", "--test-dir", "bitfront-c/target/consumers", "-C", "Release",
                       "--output-on-failure", "--no-tests=error", "-R", "^(" + "|".join(sorted(names)) + ")$"]
        else:
            flags = ["--test-threads=1"] if selector[:len(WASI)] == WASI else []
            command = ["rustup", "run", "1.91.1", "cargo", "test", "--locked", "--offline", "--release",
                       *selector, "--", "--include-ignored", *flags, *sorted(names)]
        yield selector, command, names


def execute(root, command, names):
    """A successful process with no matching executed test is a failure."""
    # Display portable commands, but use the active interpreter and its extension when running.
    actual = [sys.executable, *command[1:]] if command[0] == "python3" else command
    try:
        result = subprocess.run(actual, cwd=root, text=True, errors="replace",
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    except OSError as exc:
        return f"cannot launch {command[0]} ({exc.strerror}), check the test environment", names
    if result.returncode:
        return "test process failed, rerun the displayed command for details", names
    if command[0] == "python3":
        passed = set(re.findall(r"(?m)^(\w+) \(.+\) \.\.\. ok$", result.stdout))
    elif command[0] == "ctest":
        passed = set(re.findall(r"(?m)^\s*\d+/\d+ Test\s+#\d+: (\w+) \.+\s+Passed\b", result.stdout))
    else:
        passed = {n.split("::")[-1] for n in re.findall(r"(?m)^test (\S+) \.\.\. ok$", result.stdout)}
    if missing := names - passed:
        return "no passing test for " + ", ".join(sorted(missing)) + ", check the target and filter", missing
    return None, set()
