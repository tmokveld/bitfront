"""Check and interleave optimized graph CLIs on deterministic files (macOS or Linux)."""

import argparse
import csv
import hashlib
import json
import os
import platform
import random
import struct
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import median
from time import CLOCK_MONOTONIC, clock_gettime_ns


def native(word, ids):
    """An independent little-endian BFG v1 encoder for a chain without a name table."""
    n = len(word)
    # Chain order can differ from the canonical order of both wire sections.
    nodes = sorted(zip(ids, word, strict=True))
    edges = sorted(zip([0] + ids, ids + [2**64 - 1], strict=True))
    return (struct.pack("<4sHH4Q", b"\x89BFG", 1, 0, n, n + 1, 0, 0)
            + b"".join(struct.pack("<QB", i, b) for i, b in nodes)
            + b"".join(struct.pack("<QQ", a, b) for a, b in edges))


def cases(panel, root):
    if panel == "memory":
        sizes, count, length = [8192], 1024, 32
        names = ["s"]
        targets = ["segment"]
    elif panel == "pipeline":
        sizes, count, length = [32], 16384, 32
        names = ["s"]
        targets = ["native", "segment", "letters"]
    else:
        sizes, count, length = [16, 32, 17, 8], 8193, 73
        names = ["alpha", "bravo", "charlie", "delta"]
        targets = ["sparse", "four"]
    word = (b"ACGT" * sum(sizes))[:sum(sizes)]
    reads = root / "reads.fa"
    with reads.open("wb") as out:
        for i in range(count):
            q = b"N" * length if panel == "confirm" and i % 4 == 3 else word[:length]
            out.write(f">q{i}".encode() + (b"%*" if panel == "confirm" else b"") + b"\n" + q + b"\n")
    for target in targets:
        graph = root / target
        ids = [7 * i + 11 if target == "sparse" else i + 1 for i in range(len(word))]
        if target in ("native", "sparse"):
            graph.write_bytes(native(word, ids))
            segments = [f"v{i}" for i in ids]
        else:
            if target == "letters":
                sizes = [1] * len(word)
                names = [f"b{i:02}" for i in range(len(word))]
            segments = names
            with graph.open("w") as out:
                pos = 0
                for name, size in zip(names, sizes, strict=True):
                    print("S", name, word[pos:pos + size].decode(), sep="\t", file=out)
                    pos += size
                for a, b in zip(names, names[1:]):
                    print("L", a, "+", b, "+", "0M", sep="\t", file=out)

        if panel == "memory":
            jobs = [(op, mode, "tsv", n) for op, mode in
                    [("align", "global"), ("align", "infix"), ("score", "global")] for n in (1, 16, 128, 1024)]
        else:
            jobs = [("align", "global", fmt, 1024) for fmt in ("gaf", "tsv", "jsonl")]
        for op, mode, fmt, batch in jobs:
            cmd = ["graph", op, graph, reads, "--mode", mode, "--output-format", fmt]
            if batch != 1024:
                cmd += ["--batch-size", str(batch)]
            if panel == "confirm":
                cmd += ["-k", "0"]
            key = f"{target}-{mode}-{op}-{fmt}-{batch}"
            yield key, cmd, (count, length, ids, segments, mode, op, fmt, panel == "confirm")


def expected(count, length, ids, segments, mode, op, fmt, mixed):
    """All hits pair exactly. A global length deficit pays one leading deletion by the tie rule."""
    walk = ids[:length] if mode == "infix" else ids
    gap = len(walk) - length
    cigar = (f"{gap}D" if gap else "") + f"{length}="
    score = 5 + gap if gap else 0
    keys = ["query_index", "query_id", "query_length", "objective", "status", "score"]
    if op == "align":
        keys += ["query_start", "query_end", "start_cut", "end_cut", "walk", "cigar"]
    if fmt == "tsv":
        yield "\t".join(keys).encode() + b"\n"
    array = json.dumps(walk, separators=(",", ":"))
    path = "".join(">" + s for s in segments)
    for i in range(count):
        name = f"q{i}" + ("%*" if mixed else "")
        miss = mixed and i % 4 == 3
        if fmt == "gaf":
            if miss:
                continue
            name = name.replace("%", "%25").replace("*", "%2A")
            fields = [name, length, 0, length, "+", path, len(ids), 0, len(walk), length, len(walk),
                      255, "cg:Z:" + cigar, "NM:i:" + str(gap)]
        else:
            fields = [i, name, length, mode, "miss" if miss else "ok", None if miss else score]
            if op == "align":
                fields += [None] * 6 if miss else [0, length, 0, walk[-1], walk if fmt == "jsonl" else array, cigar]
            if fmt == "jsonl":
                row = dict(zip(keys, fields, strict=True))
                yield json.dumps(row, separators=(",", ":")).encode() + b"\n"
                continue
        yield "\t".join("." if x is None else str(x) for x in fields).encode() + b"\n"


def verify(cmd, spec):
    size = 0
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as child:
        for i, want in enumerate(expected(*spec)):
            if child.stdout.readline() != want:
                child.kill()
                raise ValueError(f"unexpected output at line {i + 1} for {cmd}")
            size += len(want)
        if child.stdout.read(1):
            child.kill()
            raise ValueError(f"extra output for {cmd}")
        if child.wait():
            raise subprocess.CalledProcessError(child.returncode, cmd)
    return size


def sample(cmd, root, sink, header, size):
    linux = sys.platform == "linux"
    report = root / "usage"
    launch = [root / "stream_rss", report, *cmd] if linux else cmd
    first = None
    with (root / "output").open("wb") as handle:
        stdout = {"file": handle, "pipe": subprocess.PIPE, "null": subprocess.DEVNULL}[sink]
        start = clock_gettime_ns(CLOCK_MONOTONIC)
        with subprocess.Popen(launch, stdout=stdout) as child:
            if sink == "pipe":
                seen = len(child.stdout.readline()) if header else 0
                seen += len(child.stdout.readline())
                first = clock_gettime_ns(CLOCK_MONOTONIC)
                while part := child.stdout.read(128 * 1024):
                    seen += len(part)
                if seen != size:
                    raise ValueError(f"truncated output for {cmd}")
            if linux:
                if child.wait():
                    raise subprocess.CalledProcessError(child.returncode, cmd)
                start, end, kib = map(int, report.read_text().split())
                rss = kib * 1024
            else:
                _, status, usage = os.wait4(child.pid, 0)
                end = clock_gettime_ns(CLOCK_MONOTONIC)
                child.returncode = os.waitstatus_to_exitcode(status)
                if child.returncode:
                    raise subprocess.CalledProcessError(child.returncode, cmd)
                rss = usage.ru_maxrss
        if sink == "file" and handle.tell() != size:
            raise ValueError(f"wrong byte count for {cmd}")
    return end - start, first - start if first is not None else None, rss


def verified(panel, root, arms, pools):
    for key, cmd, spec in cases(panel, root):
        for threads in pools:
            commands = [[path, *cmd, "-j", str(threads)] for path in arms]
            sizes = [verify(command, spec) for command in commands]
            yield key, threads, commands, sizes, spec[6] == "tsv"


def report(label, timings):
    for i, rows in enumerate(timings):
        elapsed, first, rss = zip(*rows)
        text = f"{label} arm {i}  {median(elapsed) / 1e6:.3f} ms  {median(rss) / 2**20:.2f} MiB"
        if first[0] is not None:
            text += f"  first row {median(first) / 1e6:.3f} ms"
        if i:
            ratios = [ns / base[0] for ns, base in zip(elapsed, timings[0], strict=True)]
            mid = median(ratios)
            mad = median(abs(r - mid) for r in ratios)
            text += f"  elapsed vs arm 0 {mid:.3f}x (MAD {mad:.3f})"
        print(text, flush=True)


def run(args, root):
    arms = [path.resolve() for path in args.cli]
    jobs = verified(args.panel, root, arms, args.threads)
    if args.check:
        for key, threads, _, sizes, _ in jobs:
            print(f"Verified {key} -j{threads}  {sizes[0]:,} bytes per CLI")
        return
    if sys.platform == "linux":
        source = Path(__file__).with_name("stream_rss.c")
        subprocess.run(["cc", "-O2", source, "-o", root / "stream_rss"], check=True)
    rng = random.Random(args.seed)
    hashes = [hashlib.sha256(path.read_bytes()).hexdigest() for path in arms]
    with args.out.open("x", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["case", "threads", "sink", "bytes", "seed", "round", "order",
                         "arm", "sha256", "elapsed_ns", "first_ns", "rss_bytes"])
        for key, threads, commands, sizes, header in jobs:
            order = list(range(len(arms)))
            for sink in args.sink:
                timings = [[] for _ in arms]
                for r in range(args.rounds):
                    rng.shuffle(order)
                    for pos, arm in enumerate(order):
                        data = sample(commands[arm], root, sink, header, sizes[arm])
                        writer.writerow([key, threads, sink, sizes[arm], args.seed, r, pos,
                                         arm, hashes[arm], *data])
                        timings[arm].append(data)
                out.flush()
                report(f"{key} -j{threads} {sink}", timings)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cli", type=Path, nargs="+", required=True, help="binaries in revision order")
    action = p.add_mutually_exclusive_group(required=True)
    action.add_argument("--out", type=Path, help="time the verified cases and write a new TSV file")
    action.add_argument("--check", action="store_true", help="verify every row without timing or RSS sampling")
    p.add_argument("--panel", choices=["memory", "pipeline", "confirm"], default="memory")
    p.add_argument("--rounds", type=int, default=7)
    p.add_argument("--seed", type=int, default=7219)
    p.add_argument("--threads", type=int, nargs="+", default=[1])
    p.add_argument("--sink", nargs="+", choices=["null", "file", "pipe"], default=["null"])
    args = p.parse_args()
    if min(args.rounds, *args.threads) < 1 or sys.platform not in ("linux", "darwin"):
        p.error("use macOS or Linux and positive worker and sample counts")
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
    print(platform.platform(), platform.machine(), args)
    with tempfile.TemporaryDirectory(dir=args.out.parent if args.out else None) as folder:
        run(args, Path(folder))


if __name__ == "__main__":
    main()
