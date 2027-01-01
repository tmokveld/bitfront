"""Benchmark graph and progressive alignment across revisions. See README.md."""

import argparse
import csv
import hashlib
import inspect
import itertools
import json
import math
import os
import platform
import random
import re
import shutil
import signal
import subprocess
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from statistics import median

BENCH = Path(__file__).resolve().parent
ROOT = BENCH.parents[1]
LABELS = BENCH / "graph" / "baseline.tsv"
BASE = "v0.7.0"
TOOLCHAIN = "+1.91.1"

# Whole shapes belong to one split. Choose thresholds on `tune` alone and
# assess on `held-a`. Keep `held-b` untouched for a second opinion.
SPLITS = {
    "tune": (("chain", "fork", "ladder", "arms", "skip", "repeat", "pile:same"), ("same",), (600, 1300, 3000)),
    "held-a": (("haplo", "nested", "ports", "tandem", "twin", "pile:pair"), ("pair", "grow"), (520, 1100, 2300, 4600)),
    "held-b": (("dups", "splice", "runs", "stair", "novel", "pile:odd"), ("odd",), (560, 1200, 2700)),
}
EDITS = ("one", "mix80", "mix120", "sub150", "mix200", "mix400", "mix900", "burst9", "rise300", "rise600", "fall600",
         "tail20", "ins70", "del70")
OPS = ("global", "prefix", "two", "infix")
# The query of a prefix or infix problem covers only part of the path.
CUT = {"global": "", "two": "", "prefix": "front25+", "infix": "inner20+"}


def problem(op, kind, phase, shape, n, edits, seed, fees="usual", limit="max"):
    return f"{op}.{kind}.{phase}.{shape}.{n}.{edits}.s{seed}.{fees}.{limit}"


def problems():
    """Yield (split, name) in a fixed order. A name with score+trace stands for
    two cases. Changing this order or any name changes the benchmark."""
    both = "score+trace"
    for split, (shapes, streams, sizes) in SPLITS.items():
        for i, shape in enumerate(shapes):
            for j, n in enumerate(sizes):
                for k, edit in enumerate(EDITS):
                    # Every operation meets every edit and every size.
                    op = OPS[(i + j + k) % 4]
                    fees = "usual"
                    if (i + k) % 5 == 3:
                        fees = "cross" if op == "two" else ("unit", "steep", "tie")[(i + j) % 3]
                    yield split, problem(op, both, "warm", shape, n, CUT[op] + edit, 100 * i + 20 * j + k + 1, fees)
                op, edit = OPS[(i + j + 1) % 4], EDITS[(5 * i + 3 * j) % len(EDITS)]
                rest = shape, n, CUT[op] + edit, 100 * i + 20 * j + 19
                yield split, problem(op, both, "warm", *rest, limit=("below", "at", "above", "half")[(i + 3 * j) % 4])
                yield split, problem(op, ("score", "trace")[i % 2], "first", *rest)
                yield split, problem(op, ("trace", "score")[i % 2], "swing", *rest)
                yield split, problem("prep", "graph", "cold", shape, n, "exact", rest[3])
                # Errors late in the query spend a trial's budget. A few errors
                # let it finish, and a small limit lets it prove a miss.
                for k in range(6):
                    op, edit = ("prefix", "two", "global")[(i + j + k) % 3], ("rise450", "tail15", "del40")[k % 3]
                    yield split, problem(op, both, "warm", shape, n, CUT[op] + edit, 100 * i + 20 * j + k + 5001)
                for k in range(4):
                    op, edit = OPS[(i + j + k) % 4], ("mix40", "burst4", "sub60", "del9")[k]
                    yield split, problem(op, both, "warm", shape, n, CUT[op] + edit, 100 * i + 20 * j + k + 7001)
                op = OPS[(i + j) % 4]
                yield split, problem(op, both, "warm", shape, n, CUT[op] + "mix700", 100 * i + 20 * j + 9001, limit=f"k{(5, 8, 11)[j % 3]}")
        for i, shape in enumerate(streams):
            for j, n in enumerate((300, 800, 1700, 3400)):
                for k, edit in enumerate(("exact", "sub100", "mix100", "mix400", "mix1000")):
                    for count in (4, 12) if n < 3000 else (4,):
                        yield split, problem("poa", "build", "warm", shape, n, edit, 100 * i + 10 * j + k + 1, limit=f"x{count}")
                yield split, problem("poa", "build", "first", shape, n, "mix200", 9, limit="x6")
                yield split, problem("poa", "add", "warm", shape, n, "mix100", 9, limit="x3")
                yield split, problem("poa", "add", "warm", shape, n, "mix600", 9, limit="x8")
                yield split, problem("poa", "msa", "warm", shape, n, "mix300", 9, limit="x8")
                yield split, problem("poa", "cons", "warm", shape, n, "mix300", 9, limit="x8")

    def edge(op, *args, **kwargs):
        return "edge", problem(op, both, "warm", *args, **kwargs)

    # Query lengths around the byte, masked and halfword strip schedules,
    # the 64-row strips and the first wavefront.
    for i, m in enumerate((1, 23, 24, 25, 63, 64, 65, 127, 128, 129, 191, 192, 193, 383, 384, 385, 2047, 2048, 2049)):
        for op in ("global", "two") if m > 2000 else OPS:
            yield edge(op, "ladder", m + 60, f"mix300+len{m}", i + 1)
    # Widths around the narrowest strips, and both ends of the size ratio.
    for n in (14, 15, 16, 17):
        yield edge("global", "chain", n, "over300", n)
    for op in OPS:
        for edit in ("cut45", "cut50", "cut55", "over90", "over100", "over110"):
            yield edge(op, "fork", 1000, edit, 5)
    # Branching around one extra edge per 32 bytes.
    for n in (1500, 3000):
        for shape in ("ladder", "stair", "haplo"):
            yield edge("global", shape, n, "sub50", 6)
    # The largest packed query. The wide solver takes the next.
    for m in (65533, 65534, 65535):
        yield edge("global", "chain", 200, f"pad{m}", 7)
    for edit in ("exact", "one"):
        yield edge("global", "chain", 65534, edit, 7)
    # Prices that no trial accepts, and prices beyond the packed range.
    for op in OPS:
        for fees in ("word", "wide"):
            yield edge(op, "haplo", 900, CUT[op] + "mix200", 8, fees)
    # Dense branching, other alphabets and queries that share nothing.
    for op in OPS:
        for shape, edit in (("dense", "mix300"), ("chain:2", "mix300"), ("chain:256", "sub500"), ("ladder", "apart")):
            yield edge(op, shape, 1200, CUT[op] + edit, 9)
    # Whole-gap prices that cross, tie or coincide.
    for fees in ("usual", "cross", "tie"):
        for edit in ("del1", "del2", "del19", "del20", "del21", "ins2", "ins20", "ins200"):
            yield edge("two", "arms", 700, edit, 10, fees)
    for op in ("global", "prefix", "infix"):
        for edit in ("mix300", "ins30+del30"):
            yield edge(op, "arms", 700, CUT[op] + edit, 11, "tie")


def cases_of(name):
    op, kinds, rest = name.split(".", 2)
    return [f"{op}.{kind}.{rest}" for kind in kinds.split("+")]


def schedule():
    return [(split, name) for split, group in problems() for name in cases_of(group)]


def mode_schedule():
    """Additional operations. Keep the release panel and its labels frozen."""
    for op in ("prefix2", "infix2", "overlap", "overlap2", "local", "local2"):
        local = op.startswith("local")
        overlap = op.startswith("overlap")
        cut = {"prefix2": "front25+", "infix2": "inner20+"}.get(op, "")
        profiles = [
            ("chain", 8, "one", "usual"), ("chain", 32, "one", "usual"),
            ("chain", 64, "one", "usual"), ("dense", 129, "mix200", "usual"),
            ("chain", 384, "one", "usual"), ("fork", 1024, cut + "one", "usual"),
            ("arms", 513, cut + "mix80", "usual"), ("repeat", 769, "mix150", "usual"),
            ("chain", 512, "apart", "usual"), ("chain", 255, "one", "wide"),
            ("fork", 768, "cross", "cross" if op.endswith("2") else "usual"),
            ("ladder", 1152, cut + "rise600", "usual"),
        ]
        if local:
            profiles += [("chain", 2048, "island31", "usual"), ("arms", 815, "island41", "usual"),
                         ("chain", 192, "one", "high"), ("chain", 92, "one", "high")]
        if overlap:
            profiles += [("chain", 2048, "left409+one", "usual"), ("arms", 815, "right163+one", "usual"),
                         ("chain", 256, "apart", "high"), ("chain", 640, "apart", "high")]
        if local or overlap:
            # The same high gap charges with no common price unit.
            profiles += [("chain", 192, "one", "coprime") if local else
                         ("chain", 640, "apart", "coprime")]
        for j, (shape, n, edit, fees) in enumerate(profiles, 1):
            for phase, limit in (("first", "at"), ("warm", "at"), ("warm", "max"),
                                 ("warm", "above" if local else "below")):
                name = problem(op, "score+trace", phase, shape, n, edit, 301 + j, fees, limit)
                for case in cases_of(name):
                    yield "modes", case


COLUMNS = ("split", "id", "m", "nodes", "edges", "paid", "best", "answer", "input")


def tsv(path, fields, rows):
    with path.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields)
        w.writerows(rows)


def load(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def git(*args):
    return subprocess.check_output(["git", "-C", ROOT, *args], text=True).strip()


class Failure(SystemExit):
    pass


class Worker:
    """One process of one binary. Replies are lines of tab-separated fields."""

    def __init__(self, binary, reads=None):
        env = os.environ | ({"GRAPH_READS": str(reads)} if reads else {})
        self.p = subprocess.Popen([binary], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, env=env)

    def __call__(self, *fields):
        self.p.stdin.write("\t".join(map(str, fields)) + "\n")
        self.p.stdin.flush()
        line = self.p.stdout.readline()
        if not line.endswith("\n"):
            raise Failure(f"{fields} ended the process with status {self.p.wait()}")
        return line[:-1].split("\t")

    def close(self):
        self.p.stdin.close()
        if self.p.wait() != 0:
            raise Failure("a worker failed on exit")


def replace(path, old, new):
    text = path.read_text()
    if text.count(old) != 1:
        raise Failure(f"expected one match in {path.name} for:\n{old}")
    path.write_text(text.replace(old, new))


def expose_routes(tree):
    """Compile the existing test observer into an exported copy."""
    graph = tree / "src" / "graph"
    text = (graph / "adaptive.rs").read_text()
    if "pub(crate) struct Route" not in text or "pub control: Control" not in text:
        raise Failure("the route observer moved. Update expose_routes")
    (graph / "adaptive.rs").write_text(text.replace("#[cfg(test)]", ""))
    text = (graph / "restrict.rs").read_text()
    if "Engine::Columns" not in text:
        raise Failure("the restricted route moved. Update expose_routes")
    (graph / "restrict.rs").write_text(re.sub(r"(?m)^ +#\[cfg\(test\)\]\n", "", text))
    accessors = {"Aligner": "&self.core.control.last", "TwoPieceAligner": "&self.core.control.last"}
    clipped = graph / "clipped.rs"
    if clipped.exists():
        clipped.write_text(clipped.read_text().replace("#[cfg(test)]", ""))
        accessors["LocalAligner"] = """match &self.core {
            local::Core::One(a) => &a.control.last,
            local::Core::Two(a) => &a.control.last,
        }"""
    with (graph / "mod.rs").open("a") as f:
        for name, route in accessors.items():
            f.write(f"""
impl {name} {{
    pub fn observed_route(&self, clipped: bool) -> String {{
        let r = {route};
        let wave = match &r.wave {{
            None if clipped && r.strips && r.engine == Some(adaptive::Engine::Wide) => "PackedRetry".to_string(),
            None => "-".to_string(),
            Some(Ok(hit)) => if *hit {{ "Hit" }} else {{ "Miss" }}.to_string(),
            Some(Err(stop)) => format!("{{stop:?}}"),
        }};
        format!("{{wave}}/{{:?}}", r.engine.unwrap())
    }}
}}
""")


def bypass(tree):
    """Never try a wavefront, with everything else unchanged."""
    replace(tree / "src" / "graph" / "adaptive.rs", "        limits(req, trace)\n    }",
            "        limits(req, trace).filter(|_| false)\n    }")


def wide(tree):
    """Force the portable oracle route in an exported tree only."""
    graph = tree / "src" / "graph"
    replace(graph / "adaptive.rs", "        if selected {", "        if false && selected {")
    clipped = graph / "clipped.rs"
    if clipped.exists() and "if selected {" in clipped.read_text():
        replace(clipped, "        if selected {", "        if false && selected {")


def sources():
    """Identify everything that shapes a binary or a reference answer."""
    h = hashlib.sha256("".join(map(inspect.getsource, (replace, expose_routes, bypass, wide, Arm))).encode())
    for path in sorted((BENCH / "graph").glob("*.rs")):
        h.update(path.read_bytes())
    return h.hexdigest()


def export(revision, tree):
    parts = ["Cargo.toml", "Cargo.lock", "README.md", "src", "cli"]
    tree.mkdir(parents=True)
    if revision == "work":
        for name in parts:
            source = ROOT / name
            if source.is_dir():
                shutil.copytree(source, tree / name, copy_function=shutil.copyfile)
            else:
                shutil.copyfile(source, tree / name)
    else:
        # tar -m gives the files new times. Cargo compares those, not contents.
        archive = subprocess.Popen(["git", "-C", ROOT, "archive", revision, *parts], stdout=subprocess.PIPE)
        subprocess.run(["tar", "-xmf", "-", "-C", tree], stdin=archive.stdout, check=True)
        if archive.wait():
            raise Failure(f"cannot export {revision}")
    # The tree can lie inside another workspace, such as the one here.
    manifest = tree / "Cargo.toml"
    if "[workspace]" not in manifest.read_text():
        with manifest.open("a") as f:
            f.write("\n[workspace]\n")


class Arm:
    """A revision, or `work` for the working tree. `+direct` disables the wavefront."""

    def __init__(self, spec, builds):
        self.spec = spec
        self.revision, _, variant = spec.partition("+")
        if variant not in ("", "direct", "wide"):
            raise Failure(f"unknown variant {variant}")
        self.direct = bool(variant)
        self.wide = variant == "wide"
        self.commit = git("rev-parse", "HEAD" if self.revision == "work" else self.revision + "^{commit}")
        self.dirty = self.revision == "work" and bool(git("status", "--porcelain", "src", "cli/src", "Cargo.toml", "Cargo.lock",
                                                        "tools/align-bench/graph", "tools/align-bench/graph.py"))
        self.home = builds / re.sub(r"[^\w.+-]", "_", spec)

    def binary(self, tool):
        return self.home / tool

    def build(self, tools):
        stamp = json.dumps([self.commit, self.direct, self.wide, sources(), os.environ.get("RUSTFLAGS"),
                            self.revision == "work" and tree_hash()])
        for tool in tools:
            done = self.home / f"{tool}.stamp"
            if done.exists() and done.read_text() == stamp:
                continue
            tree = self.home / f"{tool}-tree"
            # Only this script creates the export.
            if tree.exists():
                shutil.rmtree(tree)
            export(self.revision if self.revision == "work" else self.commit, tree)
            if self.direct:
                bypass(tree)
            if self.wide:
                wide(tree)
            if tool == "route":
                expose_routes(tree)
            example = tree / "examples" / "graph_bench"
            shutil.copytree(BENCH / "graph", example, copy_function=shutil.copyfile)
            features = ["--no-default-features"]
            if tool == "accuracy":
                shutil.copyfile(example / "accuracy.rs", example / "main.rs")
            if tool in ("strands", "strands-heap", "evidence", "evidence-heap"):
                shutil.copyfile(example / (tool.removesuffix("-heap") + ".rs"), example / "main.rs")
            if tool in ("batch", "batch-heap"):
                # Compile the real record reader and output routines alongside
                # the benchmark. Use the current checkout's locked CLI feature.
                features = []
                shutil.copyfile(example / "batch.rs", example / "main.rs")
                shutil.copyfile(tree / "cli/src/input.rs", example / "input.rs")
                shutil.copytree(tree / "cli/src/input", example / "input")
            flags = {"accuracy": [], "timed": [], "heap": ["--cfg", "heap"], "route": ["--cfg", "routes"],
                     "strands": [], "strands-heap": ["--cfg", "heap"],
                     "evidence": [], "evidence-heap": ["--cfg", "heap"],
                     "batch": [], "batch-heap": ["--cfg", "heap"]}[tool]
            if tool in ("batch", "batch-heap"):
                # The CLI header and answer enum changed separately from the library.
                writer = tree / "cli/src/graph/output.rs"
                if "StrandPath(" in writer.read_text():
                    flags += ["--cfg", "graph_strand_output"]
            if (tree / "src" / "graph" / "clipped.rs").exists():
                flags += ["--cfg", "graph_modes"]
            command = ["cargo", TOOLCHAIN, "rustc", "--release", "--locked", *features,
                       "--example", "graph_bench", "--quiet", "--", *flags]
            env = os.environ | {
                "CARGO_PROFILE_RELEASE_LTO": "thin", "CARGO_PROFILE_RELEASE_CODEGEN_UNITS": "1",
                "CARGO_TARGET_DIR": str(self.home / f"{tool}-target"),
                "RUSTFLAGS": os.environ.get("RUSTFLAGS", "-C target-cpu=native"),
            }
            r = subprocess.run(command, cwd=tree, env=env, stderr=subprocess.PIPE, text=True)
            if r.returncode:
                raise Failure(f"{self.spec} {tool} did not build\n{r.stderr}")
            shutil.copy2(self.home / f"{tool}-target" / "release" / "examples" / "graph_bench", self.binary(tool))
            done.write_text(stamp)


def tree_hash():
    h = hashlib.sha256()
    for path in [ROOT / "Cargo.toml", ROOT / "Cargo.lock", *sorted((ROOT / "src").rglob("*.rs")),
                 *sorted((ROOT / "cli/src").rglob("*.rs"))]:
        h.update(path.read_bytes())
    return h.hexdigest()


def build(arms, tools):
    # Each build has its own target directory, so they can overlap.
    with ThreadPoolExecutor(3) as pool:
        for job in [pool.submit(arm.build, [tool]) for arm in arms for tool in tools]:
            job.result()


def spread(binary, jobs, command, reads=None):
    """Untimed work on several processes, with replies in job order."""
    count = min(len(jobs), max(1, (os.cpu_count() or 2) // 2))
    replies = [None] * len(jobs)

    def run(k):
        w = Worker(binary, reads)
        for i in range(k, len(jobs), count):
            replies[i] = w(*command(jobs[i]))
        w.close()

    with ThreadPoolExecutor(max(count, 1)) as pool:
        list(pool.map(run, range(count)))
    return replies


def answers(jobs, binary, reads=None, cache=None):
    """Solve every case with the reference, or reuse what this harness solved."""
    stamp = hashlib.sha256((sources() + "\n".join(name for _, name in jobs)).encode())
    if reads:
        stamp.update(reads.read_bytes())
    path = cache and cache / f"answers-{stamp.hexdigest()[:16]}.tsv"
    if path and path.exists():
        return load(path)
    replies = spread(binary, jobs, lambda job: ("answer", job[1]), reads)
    rows = []
    for (split, name), (best, want, m, nodes, edges, paid, source) in zip(jobs, replies):
        rows.append(dict(zip(COLUMNS, (split, name, m, nodes, edges, paid, best, want, source))))
    if path:
        tsv(path, COLUMNS, [r.values() for r in rows])
    return rows


def validate(rows, binary, reads=None):
    replies = spread(binary, rows, lambda r: ("check", r["id"], r["best"], r["answer"]), reads)
    bad = [(r["id"], *x) for r, x in zip(rows, replies) if x != ["ok"]]
    if bad:
        raise Failure("wrong answers\n" + "\n".join("\t".join(b) for b in bad[:20]))


def routes(rows, binary, reads=None):
    return [x[0] for x in spread(binary, rows, lambda r: ("route", r["id"], r["best"]), reads)]


HEAP = ("first_peak", "first_kept", "first_traffic", "first_requests", "peak", "kept", "traffic", "requests")


def heap(rows, binary, reads=None):
    replies = spread(binary, rows, lambda r: ("memory", r["id"], r["best"]), reads)
    for r, x in zip(rows, replies):
        if x[-1] != r["answer"]:
            raise Failure(f"{r['id']} changed its answer while memory was counted")
    return [list(map(int, x[:-1])) for x in replies]


def resident(row, binary, reads=None):
    """Peak resident bytes of a fresh process, less one that only prepares."""
    env = os.environ | ({"GRAPH_READS": str(reads)} if reads else {})
    peaks = []
    for run in (0, 1):
        p = subprocess.Popen([binary], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, env=env)
        p.stdin.write(f"once\t{row['id']}\t{row['best']}\t{run}\n")
        p.stdin.close()
        reply = p.stdout.read()
        p.stdout.close()
        _, status, usage = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
        if p.returncode:
            raise Failure(f"{row['id']} failed in its own process")
        # The worker knows its own peak on Linux. macOS counts bytes here.
        peaks.append(int(reply) or usage.ru_maxrss)
    return peaks[1] - peaks[0]


def label(route):
    """What the wavefront did, or the engine if it was never tried. A retry
    names the engine only if that was not the strips. A stream has counts."""
    counts = defaultdict(int)
    for part in route.split(","):
        wave, _, engine = part.partition("/")
        counts[engine if wave == "-" and engine else wave if engine in ("Wave", "Strips", "") else part] += 1
    if len(counts) == 1 and "," not in route:
        return next(iter(counts))
    return " ".join(f"{k}:{n}" for k, n in sorted(counts.items()))


def cohort(name, route):
    """The fixed group of a case, from the baseline's own route."""
    op, kind, phase = name.split(".")[:3]
    if op == "prep":
        return "prepare"
    if op == "poa":
        return "poa-" + kind
    wave = label(route).split("/")[0]
    if phase != "warm":
        return phase
    if wave in ("Hit", "Miss"):
        return f"{wave.lower()}-{kind}"
    if wave in ("Strips", "Wide", "Columns"):
        return f"direct-{kind}"
    return f"{'work' if wave == 'Work' else 'other'}-retry-{kind}"


def select(args):
    if args.modes and (args.split or args.reads):
        raise Failure("--modes has its own inputs and cannot take --split or --reads")
    jobs = list(mode_schedule()) if args.modes else schedule()
    if args.split:
        jobs = [j for j in jobs if j[0] in args.split]
    if args.reads:
        # Real reads never mix with the public panels.
        names = [line.split("\t")[0] for line in args.reads.read_text().splitlines()]
        jobs = [("file", name) for name in file_cases(names)]
    if args.only:
        jobs = [j for j in jobs if re.search(args.only, j[1])]
    if args.ids:
        wanted = set(args.ids.read_text().split())
        jobs = [j for j in jobs if j[1] in wanted]
        if len(jobs) != len(wanted):
            raise Failure("some requested IDs are not in the schedule")
    if not jobs:
        raise Failure("no cases selected")
    return jobs


def file_cases(names):
    for i, name in enumerate(names):
        if "." in name:
            raise Failure(f"stream name {name} contains a dot")
        shape = "file:" + name
        for op in ("global", "two", "prefix", "infix"):
            for kind in ("score", "trace"):
                yield problem(op, kind, "warm", shape, 0, "exact", 1)
        yield problem("poa", "build", "warm", shape, 0, "exact", 1, limit="x0")
        yield problem("poa", "add", "warm", shape, 0, "exact", 1, limit="x0")


def cpu():
    if sys.platform == "darwin":
        return subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
    for line in Path("/proc/cpuinfo").read_text().splitlines():
        if line.startswith(("model name", "CPU part")):
            return line.split(":", 1)[1].strip()
    return platform.processor()


def environment(arms, args, tool="timed"):
    return {
        "date": datetime.now(timezone.utc).isoformat(timespec="seconds"), "cpu": cpu(), "machine": platform.machine(),
        "os": platform.platform(), "threads": 1, "python": platform.python_version(),
        "rustc": subprocess.check_output(["rustc", TOOLCHAIN, "-Vv"], text=True).splitlines(),
        "flags": os.environ.get("RUSTFLAGS", "-C target-cpu=native") + ", release, thin LTO, one codegen unit",
        "harness": sources(), "rounds": args.rounds, "ms": args.ms, "order_seed": args.seed,
        "arms": [{"spec": a.spec, "commit": a.commit, "modified": a.dirty, "wavefront": not a.direct, "wide": a.wide,
                  "binary": hashlib.sha256(a.binary(tool).read_bytes()).hexdigest()} for a in arms],
    }


def measure(rows, arms, args, out):
    """Write one line per case, round and arm. Every arm runs each case in turn."""
    workers = [Worker(a.binary("timed"), args.reads) for a in arms]
    rng = random.Random(args.seed)
    goal = int(args.ms * 1e6)
    counts = {}
    start = [rng.randrange(len(arms)) for _ in rows]
    with (out / "times.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(("round", "position", "id", "arm", "turn", "calls", "ns", "load"))
        for turn in range(args.rounds + 1):
            # Round zero only chooses the number of calls per sample.
            order = list(range(len(rows)))
            rng.shuffle(order)
            clock = time.monotonic()
            for position, i in enumerate(order):
                r = rows[i]
                load = round(os.getloadavg()[0], 1)
                for step in range(len(arms)):
                    # Both the first arm and the direction alternate.
                    a = (start[i] + turn // 2 + (step if turn % 2 else -step)) % len(arms)
                    calls, ns, got = workers[a]("time", r["id"], r["best"], counts.get((i, a), 0), goal)
                    if got != r["answer"]:
                        raise Failure(f"{r['id']} changed its answer on {arms[a].spec} while timed")
                    if turn == 0:
                        counts[i, a] = calls
                    else:
                        w.writerow((turn, position, r["id"], arms[a].spec, step, calls, ns, load))
            print(f"round {turn} of {args.rounds} took {time.monotonic() - clock:.0f} s", flush=True)
    for worker in workers:
        worker.close()


def rank(values, q):
    """Nearest-rank quantile of a nonempty list."""
    values = sorted(values)
    return values[max(0, math.ceil(q * len(values)) - 1)]


def summarize(out):
    cases = {r["id"]: r for r in load(out / "cases.tsv")}
    env = json.loads((out / "environment.json").read_text())
    specs = [a["spec"] for a in env["arms"]]
    base = specs[0]
    group = {name: cohort(name, r[f"route {base}"]) for name, r in cases.items()}
    ns = defaultdict(dict)
    if (out / "times.tsv").exists():
        for r in load(out / "times.tsv"):
            ns[r["id"], r["arm"]][int(r["round"])] = int(r["ns"]) / int(r["calls"])
    sizes = {(r["id"], r["arm"]): r for r in load(out / "heap.tsv")} if (out / "heap.tsv").exists() else {}
    rows = []
    for name, r in cases.items():
        for spec in specs:
            row = {"split": r["split"], "id": name, "group": group[name], "arm": spec, "base_route": label(r[f"route {base}"]),
                   "route": label(r[f"route {spec}"])}
            if ns:
                a, b = ns[name, base], ns[name, spec]
                pairs = [b[t] / a[t] for t in sorted(a)]
                row |= {"base_us": median(a.values()) / 1e3, "us": median(b.values()) / 1e3, "ratio": median(pairs),
                        "low": min(pairs), "high": max(pairs)}
            if sizes:
                a, b = sizes[name, base], sizes[name, spec]
                for field in ("peak", "kept", "traffic", "requests"):
                    row |= {f"base_{field}": int(a[field]), field: int(b[field])}
            rows.append(row)
    tsv(out / "pairs.tsv", list(rows[0]), [r.values() for r in rows])
    table = []
    for split in dict.fromkeys(r["split"] for r in rows):
        for g in dict.fromkeys(sorted(group.values())):
            for spec in specs[1:]:
                part = [r for r in rows if (r["split"], r["group"], r["arm"]) == (split, g, spec)]
                if not part:
                    continue
                line = {"split": split, "group": g, "arm": spec, "cases": len(part),
                        "moved": sum(r["route"] != r["base_route"] for r in part)}
                if ns:
                    ratio = [r["ratio"] for r in part]
                    line |= {"median": median(ratio), "p95": rank(ratio, .95), "worst": max(ratio), "best": min(ratio),
                             "base_ms": sum(r["base_us"] for r in part) / 1e3, "ms": sum(r["us"] for r in part) / 1e3}
                if sizes:
                    peaks = [r["base_peak"] for r in part], [r["peak"] for r in part]
                    line |= {"base_p95_peak": rank(peaks[0], .95), "p95_peak": rank(peaks[1], .95)}
                    line["p95_peak_ratio"] = line["p95_peak"] / max(line["base_p95_peak"], 1)
                    line["median_peak_ratio"] = median(b / max(a, 1) for a, b in zip(*peaks))
                    line["worst_peak_ratio"] = max(b / max(a, 1) for a, b in zip(*peaks))
                    line["traffic_ratio"] = sum(r["traffic"] for r in part) / max(sum(r["base_traffic"] for r in part), 1)
                table.append(line)
    if table:
        tsv(out / "summary.tsv", list(table[0]), [r.values() for r in table])
    return rows, table


def show(value):
    return f"{value:.3f}" if isinstance(value, float) else str(value)


def report(out):
    rows, table = summarize(out)
    if not table:
        print("one arm, so there is nothing to compare")
        return
    fields = list(table[0])
    text = [fields] + [[show(r[f]) for f in fields] for r in table]
    widths = [max(map(len, column)) for column in zip(*text)]
    for line in text:
        print("  ".join(cell.ljust(w) for cell, w in zip(line, widths)).rstrip())
    if "ratio" in rows[0]:
        slow = [r for r in rows if r["ratio"] > 1.1 and r["us"] - r["base_us"] > (5 if r["id"].startswith("poa") else 1)]
        slow.sort(key=lambda r: r["base_us"] - r["us"])
        print(f"\n{len(slow)} cases are over 10% slower by at least 1 us per call or 5 us per stream")
        for r in slow[:20]:
            print(f"{r['ratio']:.3f}  {r['base_us']:.1f} to {r['us']:.1f} us  {r['arm']}  {r['id']}  "
                  f"{r['base_route']} to {r['route']}")


def compare(args):
    out = args.out.resolve()
    if (out / "cases.tsv").exists():
        raise Failure(f"{out} already holds results")
    out.mkdir(parents=True, exist_ok=True)
    arms = [Arm(spec, (args.build or out / "build").resolve()) for spec in args.arms]
    if len({a.spec for a in arms}) != len(arms):
        raise Failure("repeated arm")
    jobs = select(args)
    build(arms, ("timed", "heap", "route"))
    if args.modes and any(not (a.home / "timed-tree" / "src" / "graph" / "clipped.rs").exists() for a in arms):
        raise Failure("--modes requires revisions supporting local and overlap graph alignment")
    rows = answers(jobs, arms[0].binary("timed"), args.reads, arms[0].home.parent)
    for arm in arms:
        validate(rows, arm.binary("timed"), args.reads)
        for r, x in zip(rows, routes(rows, arm.binary("route"), args.reads)):
            if arm.wide and r["id"].split(".")[0] not in ("poa", "prep") and x != "-/Wide":
                raise Failure(f"{r['id']} expected wide rows, observed {x}")
            r[f"route {arm.spec}"] = x
    print(f"{len(rows)} answers agree with the reference on {len(arms)} revisions", flush=True)
    sizes = [(r["id"], a.spec, *x) for a in arms for r, x in zip(rows, heap(rows, a.binary("heap"), args.reads))]
    tsv(out / "heap.tsv", ("id", "arm", *HEAP), sizes)
    (out / "environment.json").write_text(json.dumps(environment(arms, args), indent=2) + "\n")
    if args.rounds:
        measure(rows, arms, args, out)
    if args.rss:
        picks = [r for r in rows if re.search(args.rss, r["id"])]
        tsv(out / "rss.tsv", ("id", "arm", "bytes"),
            [(r["id"], a.spec, median(resident(r, a.binary("timed"), args.reads) for _ in range(5))) for r in picks for a in arms])
    # This file marks a complete run.
    tsv(out / "cases.tsv", list(rows[0]), [r.values() for r in rows])
    report(out)


def frozen():
    """Expand the checked-in labels to one row per case. A line covers
    consecutive problems of one shape and size, as input:routes each."""
    names = list(problems())
    head, *lines = LABELS.read_text().splitlines()
    if head != "# " + digest(names):
        raise Failure("the schedule no longer matches baseline.tsv")
    marks = [mark.replace("_", " ").split(":", 1) for line in lines for mark in line.split("\t")[3:]]
    return [{"split": split, "id": name, "input": source, "route": route}
            for (split, group), (source, found) in zip(names, marks, strict=True)
            for name, route in zip(cases_of(group), found.split("+"), strict=True)]


def digest(names):
    return hashlib.sha256("\n".join("\t".join(n) for n in names).encode()).hexdigest()


def freeze(args):
    """Label the schedule with the baseline's routes. Not for routine use."""
    arm = Arm(BASE, args.out.resolve() / "build")
    build([arm], ("timed", "route"))
    rows = answers(schedule(), arm.binary("timed"), cache=arm.home.parent)
    validate(rows, arm.binary("timed"))
    found = dict(zip((r["id"] for r in rows), routes(rows, arm.binary("route"))))
    source = {r["id"]: r["input"] for r in rows}
    names = list(problems())
    lines = ["# " + digest(names)]
    for key, block in itertools.groupby(names, lambda n: (n[0], *n[1].split(".")[3:5])):
        marks = []
        for _, group in block:
            ids = cases_of(group)
            marks.append(f"{source[ids[0]]}:" + "+".join(label(found[i]).replace(" ", "_") for i in ids))
        lines.append("\t".join((*key, *marks)))
    (args.labels or LABELS).write_text("\n".join(lines) + "\n")
    print(f"{len(rows)} cases labelled on {BASE} ({arm.commit[:7]})")


def listing(args):
    """Print the frozen manifest, one case per line."""
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)
    print("split", "id", "input", "route", sep="\t")
    for r in frozen():
        print(*r.values(), sep="\t")


def smoke(args):
    """Correctness only. Nothing here depends on elapsed time."""
    out = args.out.resolve()
    old = frozen()
    arm = Arm("work", out / "build")
    build([arm], ("timed", "heap", "route"))
    w = Worker(arm.binary("timed"))
    reply = w("selftest")
    w.close()
    if reply[0] != "ok":
        raise Failure(" ".join(reply))
    print(f"{reply[1]} damaged answers were rejected")
    # All boundary cases, the short streams and one problem in seven.
    picks = [r for i, r in enumerate(old) if r["split"] == "edge" or i % 7 == 0 and int(r["id"].split(".")[4]) < 3000]
    rows = answers([(r["split"], r["id"]) for r in picks], arm.binary("timed"))
    for r, was in zip(rows, picks):
        if r["input"] != was["input"]:
            raise Failure(f"{r['id']} no longer generates the frozen input")
    validate(rows, arm.binary("timed"))
    # Preparation drops its DAG and has no reusable scratch. This also
    # catches report allocations leaking into the second measurement.
    for r, sizes in zip(rows, heap(rows, arm.binary("heap"))):
        usage = dict(zip(HEAP, sizes))
        if r["id"].startswith("prep.") and (usage["first_kept"] or usage["kept"]):
            raise Failure(f"{r['id']} retained bytes after dropping the prepared graph")
    found = routes(rows, arm.binary("route"))
    # Require actual wavefront answers with paid edits on branching graphs,
    # certified misses, same-call retries and direct dynamic programming.
    wins = sum(x == "Hit/Wave" and int(r["paid"]) > 0 and int(r["edges"]) > int(r["nodes"]) + 1 for r, x in zip(rows, found))
    kinds = {
        "wavefront answers with edits on branching graphs": wins,
        "certified misses": sum(x == "Miss/Wave" for x in found),
        "retries": sum(x.split("/")[0] not in ("-", "Hit", "Miss") for x in found if "," not in x),
        "direct strips": sum(x == "-/Strips" for x in found), "direct wide rows": sum(x == "-/Wide" for x in found),
    }
    for name, count in kinds.items():
        print(f"{count:5} {name}")
        if count == 0:
            raise Failure(f"no {name}")
    if wins < 10:
        raise Failure("the wavefront finishes too few of these problems")
    # Check each added API on a mix of releases of scratch, hits and misses.
    extra = answers(list(mode_schedule())[::17], arm.binary("timed"))
    validate(extra, arm.binary("timed"))
    heap(extra, arm.binary("heap"))
    routes(extra, arm.binary("route"))
    print(f"{len(extra)} additional mode cases passed")
    # The timed path itself, with one short round and no judgment on time.
    args.rounds, args.ms, args.seed, args.reads = 1, 0.05, 1, None
    few = rows[::20]
    measure(few, [arm], args, out)
    for r, x in zip(rows, found):
        r["route work"] = x
    tsv(out / "cases.tsv", list(few[0]), [r.values() for r in few])
    (out / "environment.json").write_text(json.dumps(environment([arm], args), indent=2) + "\n")
    summarize(out)
    print(f"{len(rows)} cases passed")


def construction(out):
    """Pair each result with the same method on the default graph."""
    groups = defaultdict(Counter)
    settings = {}
    original = {}
    with (out / "construction.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            n, floor, error, nearest, delta = (int(r[k]) for k in ("bytes", "floor", "edits", "nearest", "delta"))
            key = r["builder"], r["prices"], r["method"]
            settings.setdefault(key[:2], None)
            if r["order"] == "original":
                original[key] = r["answer_hex"]
            for model in ("all", r["model"]):
                t = groups[(model, r["order"], *key)]
                t.update(cases=1, bases=n, exact=int(error == 0), spellable=int(floor == 0),
                         off_graph=int(nearest != 0), below_floor=int(error < floor), rates=error / n,
                         changed=int(r["answer_hex"] != original[key]),
                         exact_gained=int(error == 0 and delta < 0), exact_lost=int(error == delta > 0),
                         wins=int(delta < 0), ties=int(delta == 0), losses=int(delta > 0),
                         serious=int(delta >= 5 or 50 * delta >= n))
                for k in ("floor", "edits", "gap", "nearest", "floor_delta", "gap_delta", "delta"):
                    t[k] += int(r[k])
    fields = ("model order builder prices method cases spellable exact off_graph below_floor nearest floor edits gap "
              "floor_delta gap_delta delta wins ties losses serious exact_gained exact_lost changed "
              "mean_error pooled_error").split()
    rows = [(*key, *(t[k] for k in fields[5:-2]), t["rates"] / t["cases"], t["edits"] / t["bases"])
            for key, t in sorted(groups.items())]
    tsv(out / "construction-summary.tsv", fields, rows)
    return [{"builder": b, "prices": [int(v) for v in p.split(",")]} for b, p in settings]


def accuracy(args):
    """Measure reconstruction separately from the alignment scores used to grow the graph."""
    if not 0 <= args.seed < 2**32 or not 1 <= args.replicates < 2**16:
        raise Failure("choose a u32 seed and 1 to 65535 replicates")
    out = args.out.resolve()
    results = ("cases.tsv", "summary.tsv", "environment.json", "construction.tsv", "construction-summary.tsv")
    if any((out / name).exists() for name in results):
        raise Failure(f"{out} already holds results")
    out.mkdir(parents=True, exist_ok=True)
    arm = Arm("work", out / "build")
    build([arm], ["accuracy"])
    info = environment([arm], args, "accuracy")
    info.update(replicates=args.replicates, tree=tree_hash(), construction=[2, 5, 1])
    (out / "environment.json").write_text(json.dumps(info, indent=2) + "\n")
    fields = ("model bytes depth replicate order method floor edits excess delta length_bias "
              "insertions deletions substitutions").split()
    command = [arm.binary("accuracy"), str(args.seed), str(args.replicates)]
    if args.construction:
        command.append(out / "construction.tsv")
    with (out / "cases.tsv").open("w") as f:
        print(*fields, sep="\t", file=f, flush=True)
        subprocess.run(command, stdout=f, check=True)
    groups = defaultdict(Counter)
    with (out / "cases.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            n, floor, error, delta = (int(r[k]) for k in ("bytes", "floor", "edits", "delta"))
            for model, size, depth in (("all", "all", "all"), (r["model"], "all", "all"),
                                       (r["model"], r["bytes"], r["depth"])):
                stats = groups[model, size, depth, r["order"], r["method"]]
                stats.update(cases=1, bytes=n, spellable=int(floor == 0), exact=int(error == 0),
                             at_floor=int(error == floor), floor=floor, edits=error, rates=error / n,
                             wins=int(delta < 0), ties=int(delta == 0), losses=int(delta > 0),
                             serious=int(delta >= 5 or 50 * delta >= n))
                for key in ("length_bias", "insertions", "deletions", "substitutions"):
                    stats[key] += int(r[key])
                stats["worst"] = max(delta, stats.get("worst", delta))
    rows = []
    for key, t in sorted(groups.items()):
        rows.append((*key, t["cases"], t["spellable"], t["exact"], t["at_floor"], t["floor"], t["edits"],
                     t["edits"] - t["floor"], t["rates"] / t["cases"], t["edits"] / t["bytes"],
                     t["wins"], t["ties"], t["losses"], t["worst"], t["serious"], t["length_bias"],
                     t["insertions"], t["deletions"], t["substitutions"]))
    header = ("model bytes depth order method cases spellable exact at_floor floor edits excess "
              "mean_error pooled_error wins ties losses max_delta serious length_bias "
              "insertions deletions substitutions").split()
    tsv(out / "summary.tsv", header, rows)
    if args.construction:
        info["construction_sweep"] = construction(out)
        (out / "environment.json").write_text(json.dumps(info, indent=2) + "\n")
        print(f"Wrote construction results to {out}")
    for model, _, _, order, method, n, _, exact, _, _, errors, excess, *_ in rows:
        if model == "all":
            print(f"{order:8} {method:14} {exact:4}/{n} exact, {errors:5} edits, {excess:5} above floor")


def strand_panel(args):
    """Use separate time and allocation binaries on one fixed graph per workload."""
    if args.threads < 2 or args.rounds < 0 or not 1 <= args.ms * 1e6 < 2**64 or not 0 <= args.seed < 2**64:
        raise Failure("choose at least two threads, nonnegative rounds, positive ms and a u64 seed")
    out = args.out.resolve()
    if (out / "cases.tsv").exists():
        raise Failure(f"{out} already holds results")
    out.mkdir(parents=True, exist_ok=True)
    arm = Arm("work", (args.build or out / "build").resolve())
    tools = (args.command + "-heap", args.command)
    build([arm], tools)
    info = environment([arm], args, args.command)
    info.update(threads=[1, args.threads], tree=tree_hash(),
                heap_binary=hashlib.sha256(arm.binary(tools[0]).read_bytes()).hexdigest())
    (out / "environment.json").write_text(json.dumps(info, indent=2) + "\n")
    data = defaultdict(list)
    for tool in tools:
        # A worker in a different pool can allocate on its first wait
        # long after a broadcast. Give each heap run its own process.
        counts = (1, args.threads) if tool.endswith("-heap") else (args.threads,)
        for count in counts:
            cmd = [arm.binary(tool), count, args.rounds, int(args.ms * 1e6), args.seed]
            for line in subprocess.check_output(list(map(str, cmd)), cwd=out, text=True).splitlines():
                tag, *row = line.split("\t")
                data[tag].append(row)
    order = {row[0]: i for i, row in enumerate(data["case"])}
    data["heap"].sort(key=lambda row: order[row[0]])
    key = ("case", "op", "arm", "threads")
    tsv(out / "heap.tsv", (*key, "first_peak", "first_live", "reuse_peak", "retained",
                          "traffic", "requests", "residual"), data["heap"])
    residuals = sum(int(row[-1]) != 0 for row in data["heap"])
    if residuals:
        print(f"Check {residuals} nonzero residuals in {out / 'heap.tsv'} before comparing memory",
              file=sys.stderr)
    if args.command == "strands":
        tsv(out / "gaf.tsv", ("case", "arm", "rows", "bytes"), data["gaf"])
        tsv(out / "buffers.tsv", ("read_bytes", "peak", "retained", "traffic"), data["buffer"])
    tsv(out / "samples.tsv", (*key, "phase", "round", "passes", "ns"), data["time"])
    sizes = {name: int(count) for name, count, *_ in data["case"]}
    print(f"Verified {sum(sizes.values()):,} scores and paths with 1 and {args.threads} workers")
    times = defaultdict(dict)
    for name, op, arm, threads, phase, r, passes, ns in data["time"]:
        times[name, op, arm, threads, phase][r] = int(ns) / int(passes)
    if args.command == "evidence":
        tsv(out / "cases.tsv", ("case", "reads", "query_bytes", "vertices", "edges", "misses",
                                "strand_ties", "alternatives", "walk_ties"), data["case"])
        rows = []
        for (name, op, arm, threads, phase), samples in sorted(times.items()):
            unit = "delivery" if phase == "first" else "table" if op == "table" else "read"
            n = sizes[name] if unit == "read" else 1
            values = [v / n for v in samples.values()]
            dt = median(values)
            rows.append((name, op, arm, threads, phase, unit, round(dt, 2),
                         round(median(abs(v - dt) for v in values), 2),
                         round(1e9 / dt, 1) if phase == "all" else ""))
        tsv(out / "summary.tsv", (*key, "phase", "unit", "median_ns", "mad_ns", "units_s"), rows)
        return
    rows = []
    for (name, op, arm, threads, phase), samples in sorted(times.items()):
        n = 1 if phase == "first" else sizes[name]
        dt = median(samples.values())
        rows.append((name, op, arm, threads, phase, round(dt / n, 2),
                     round(n * 1e9 / dt, 1) if phase == "all" else ""))
        if arm == "scalar":
            dual = times[name, op, "dual", threads, phase]
            speed = median(dual[r] / t for r, t in samples.items())
            print(f"{name:16} {op:5} {n * 1e9 / dt:11,.0f} reads/s   {speed:5.2f}x vs two calls")
    tsv(out / "summary.tsv", (*key, "phase", "ns_read", "reads_s"), rows)
    tsv(out / "cases.tsv", ("case", "reads", "query_bytes", "reverse", "misses"), data["case"])


def batch(args):
    """One shared target per workload. The time and heap probes run separately."""
    if args.threads < 2 or args.rounds < 0 or not 1 <= args.ms * 1e6 < 2**64 or not 0 <= args.seed < 2**64:
        raise Failure("choose at least two threads, nonnegative rounds, positive ms and a u64 seed")
    out = args.out.resolve()
    if args.skip_io and args.panel == "output":
        raise Failure("the output panel requires I/O")
    if (out / "environment.json").exists() or (out / "cases.tsv").exists():
        raise Failure(f"{out} already holds results")
    out.mkdir(parents=True, exist_ok=True)
    arms = [Arm(spec, (args.build or out / "build").resolve()) for spec in args.arms]
    if len({a.home for a in arms}) != len(arms) or any(a.direct for a in arms):
        raise Failure("choose distinct revisions without solver overrides")
    build(arms, ("batch-heap", "batch"))
    info = environment(arms, args, "batch")
    info.update(threads=[1, args.threads], panel=args.panel, cases=args.cases, skip_io=args.skip_io)
    for entry, arm in zip(info["arms"], arms):
        entry["heap_binary"] = hashlib.sha256(arm.binary("batch-heap").read_bytes()).hexdigest()
        if arm.revision == "work":
            entry["tree"] = tree_hash()
    (out / "environment.json").write_text(json.dumps(info, indent=2) + "\n")
    results = [defaultdict(list) for _ in arms]

    def run(i, binary, rounds, seed, turn=None):
        cmd = [arms[i].binary(binary), args.threads, rounds, int(args.ms * 1e6), seed,
               args.panel, "no-io" if args.skip_io else "io", *args.cases]
        for line in subprocess.check_output(list(map(str, cmd)), cwd=out, text=True).splitlines():
            tag, *row = line.split("\t")
            if turn is not None:
                if tag not in ("time", "io", "first"):
                    continue
                row[-3] = str(turn)
            results[i][tag].append(row)

    for i in range(len(arms)):
        run(i, "batch-heap", 0, args.seed)
        run(i, "batch", args.rounds if len(arms) == 1 else 0, args.seed)
        if args.cases and set(args.cases) != {r[0] for r in results[i]["case"]}:
            raise Failure("unknown case for this panel")
        if not results[i]["case"] or results[i]["case"] != results[0]["case"]:
            raise Failure("empty or mismatched batch cases")
    if len(arms) > 1:
        # Recheck the data in each process. Preparation and verification
        # are outside all samples. Pair revisions in shuffled round order.
        rng = random.Random(args.seed)
        order = list(range(len(arms)))
        schedule = []
        for r in range(args.rounds):
            rng.shuffle(order)
            seed = rng.getrandbits(64)
            for pos, i in enumerate(order):
                schedule.append((r, pos, i, seed, os.getloadavg()[0]))
                run(i, "batch", 1, seed, r)
        tsv(out / "order.tsv", ("round", "position", "arm", "seed", "load"), schedule)
        batch_comparison(out, results)
    for i, data in enumerate(results):
        folder = out if len(arms) == 1 else out / str(i)
        folder.mkdir(exist_ok=True)
        print(f"Arm {i}: {arms[i].spec}")
        batch_tables(folder, data, args.threads)


def batch_comparison(out, results):
    def times(data):
        values = defaultdict(dict)
        for tag in ("time", "io", "first"):
            for *key, r, passes, ns in data[tag]:
                if tag == "io":
                    key.pop()  # encoded size
                values[tag, *key][r] = int(ns) / int(passes)
        return values

    base = times(results[0])
    rows = []
    for i, data in enumerate(results[1:], 1):
        if {tuple(r[:3]) for r in data["io"]} != {tuple(r[:3]) for r in results[0]["io"]}:
            raise Failure("different byte counts between revisions")
        other = times(data)
        if base.keys() != other.keys():
            raise Failure("measurement keys differ between revisions")
        for key in sorted(base):
            a, b = base[key], other[key]
            if a.keys() != b.keys():
                raise Failure(f"unpaired rounds for {key}")
            ratios = [b[r] / a[r] for r in a]
            mid = median(ratios)
            rows.append((i, *key, *([""] * (5 - len(key))), len(a), round(median(a.values()), 2),
                         round(median(b.values()), 2), round(median(b[r] - a[r] for r in a), 2),
                         *(round(v, 5) for v in (mid, median(abs(x - mid) for x in ratios), min(ratios), max(ratios)))))
    tsv(out / "comparison.tsv", ("revision", "kind", "case", "operation", "phase", "worker", "rounds",
                                 "base_ns", "other_ns", "delta_ns", "ratio", "mad", "min", "max"), rows)


def batch_tables(out, data, threads):
    tsv(out / "windows.tsv", ("case", "threads", "kind", "batch_size", "reads", "records", "walk_bytes",
                               "run_bytes", "peak", "retained", "residual"), data["window"])
    tsv(out / "recovery.tsv", ("nodes", "walk_bytes", "run_bytes", "peak", "first", "after_cancel",
                                "after_drop", "next_peak", "next_idle", "residual"), data["recovery"])
    tsv(out / "index.tsv", ("case", "first_peak", "retained", "first_requests", "warm_requests"), data["index"])
    tsv(out / "first.tsv", ("case", "stage", "round", "passes", "ns"), data["first"])
    tsv(out / "probes.tsv", ("case", "op", "threads", "max_records", "max_bytes", "slice_jobs"), data["probe"])
    tsv(out / "heap.tsv", ("case", "op", "arm", "first_peak", "first_live", "reuse_peak", "retained",
                          "traffic", "requests", "residual"), data["heap"])
    tsv(out / "samples.tsv", ("case", "op", "phase", "arm", "round", "passes", "ns"), data["time"])
    tsv(out / "io-samples.tsv", ("case", "stage", "bytes", "round", "passes", "ns"), data["io"])
    sizes = {name: (int(count), int(size)) for name, count, size, *_ in data["case"]}
    print(f"Verified {sum(n for n, _ in sizes.values()):,} score and path pairs with 1 and {threads} workers")
    times = defaultdict(dict)
    for name, op, phase, arm, r, passes, ns in data["time"]:
        times[name, op, phase, arm][r] = int(ns) / int(passes)
    rows = []
    for (name, op, phase, arm), samples in sorted(times.items()):
        n, size = sizes[name]
        scalar = times[name, op, phase, "scalar"]
        dt = median(samples.values())
        ratios = [scalar[r] / t for r, t in samples.items()]
        rows.append((name, op, phase, arm, round(dt / n, 2), round(n * 1e9 / dt, 1),
                     round(size * 1e9 / dt / 2**20, 3), *(round(f(ratios), 4) for f in (median, min, max))))
        if phase == "reuse" and arm != "scalar":
            print(f"{name:7} {op:5} {arm:8} {n * 1e9 / dt:11,.0f} reads/s   {median(ratios):5.2f}x vs scalar")
    tsv(out / "summary.tsv", ("case", "op", "phase", "arm", "ns_read", "reads_s", "MiB_s",
                              "speedup", "min_speedup", "max_speedup"), rows)
    stages = defaultdict(list)
    for name, stage, size, _, passes, ns in data["io"]:
        stages[name, stage, int(size)].append(int(ns) / int(passes))
    tsv(out / "io.tsv", ("case", "stage", "bytes", "us_pass", "MiB_s"),
        [(name, stage, size, round(median(t) / 1e3, 3), round(size * 1e9 / median(t) / 2**20, 3) if size else "")
         for (name, stage, size), t in stages.items()])
    tsv(out / "cases.tsv", ("case", "reads", "query_bytes", "min", "p50", "max", "nodes", "edges", "misses"),
        data["case"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    p = commands.add_parser("smoke", help="check the harness and the working tree, whatever the timings")
    p.add_argument("--out", type=Path, default=BENCH / "target" / "graph-smoke")
    p.set_defaults(run=smoke)
    p = commands.add_parser("accuracy", help="compare consensus rules on synthetic ordered reads")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--replicates", type=int, default=8, help="templates per model, size and depth")
    p.add_argument("--seed", type=int, default=71, help="u32 seed for templates, noise and shuffles")
    p.add_argument("--construction", action="store_true",
                   help="also score template estimates while varying construction order and penalties")
    p.set_defaults(run=accuracy, rounds=0, ms=0)
    for name, text in [
        ("strands", "compare two ordinary calls with graph strand selection"),
        ("evidence", "measure strand comparison, alternative walks and support on fixed graphs"),
    ]:
        p = commands.add_parser(name, help=text)
        p.add_argument("--out", type=Path, required=True)
        p.add_argument("--build", type=Path, help="reuse builds in this directory")
        p.add_argument("--threads", type=int, default=4, help="parallel worker count (also runs one worker)")
        p.add_argument("--rounds", type=int, default=7, help="timing rounds, zero for correctness and memory only")
        p.add_argument("--ms", type=float, default=10, help="minimum time per sample")
        p.add_argument("--seed", type=int, default=117, help="shuffle order within a round")
        p.set_defaults(run=strand_panel)
    p = commands.add_parser("batch", help="verify and compare reused scalar and batch graph workers")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--build", type=Path, help="reuse builds in this directory")
    p.add_argument("--threads", type=int, default=4, help="parallel worker count (also runs one worker)")
    p.add_argument("--rounds", type=int, default=7, help="timing rounds, zero for correctness and memory only")
    p.add_argument("--ms", type=float, default=20, help="minimum time per sample")
    p.add_argument("--seed", type=int, default=117, help="shuffle order within a round")
    p.add_argument("--arms", nargs="+", default=["work"], metavar="REV",
                   help="revisions or work, baseline first, shuffled per round")
    p.add_argument("--panel", choices=["main", "extra", "memory", "output", "confirm"], default="main")
    p.add_argument("--cases", nargs="+", default=[], help="select case names from the panel")
    p.add_argument("--skip-io", action="store_true", help="omit parsing and output probes")
    p.set_defaults(run=batch)
    p = commands.add_parser("compare", help="validate, count memory and time two or more revisions")
    p.add_argument("--arms", nargs="+", default=[BASE, "work"], metavar="REV",
                   help="revisions or `work`, baseline first. Append +direct for no wavefront, +wide for wide DP")
    p.add_argument("--modes", action="store_true", help="two-line placements, overlap and local objectives")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--build", type=Path, help="reuse builds in this directory")
    p.add_argument("--rounds", type=int, default=8)
    p.add_argument("--ms", type=float, default=4, help="least time per sample")
    p.add_argument("--seed", type=int, default=1, help="order of cases and arms")
    p.add_argument("--split", action="append", choices=[*SPLITS, "edge"])
    p.add_argument("--only", help="regular expression over case IDs")
    p.add_argument("--ids", type=Path, help="file with the exact case IDs to run")
    p.add_argument("--reads", type=Path, help="tab-separated streams, a name and then its reads, instead of the schedule")
    p.add_argument("--rss", help="also measure resident memory for IDs matching this expression")
    p.set_defaults(run=compare)
    p = commands.add_parser("report", help="summarize a finished comparison again")
    p.add_argument("out", type=Path)
    p.set_defaults(run=lambda args: report(args.out.resolve()))
    p = commands.add_parser("cases", help="print every case with its split and baseline route")
    p.set_defaults(run=listing)
    p = commands.add_parser("freeze", help="label the schedule on the baseline release")
    p.add_argument("--out", type=Path, default=BENCH / "target" / "graph-freeze")
    p.add_argument("--labels", type=Path)
    p.set_defaults(run=freeze)
    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
