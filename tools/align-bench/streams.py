"""Measure the installed Bitfront Python package and a release CLI on identical seeded pairs."""

import argparse
import csv
import json
import os
import platform
import random
import re
import resource
import subprocess
import sys
import tempfile
from itertools import cycle, islice
from pathlib import Path
from statistics import median
from time import CLOCK_MONOTONIC, clock_gettime_ns, perf_counter_ns
from typing import NamedTuple


class Case(NamedTuple):
    mode: str
    length: int
    rate: int  # planted edits per 10,000 template bases
    count: int
    penalties: tuple[int, int, int] | None = None  # mismatch, open, extend
    reward: int | None = None

    @property
    def model(self):
        return "affine" if self.penalties else "levenshtein"

    def aligner(self):
        import bitfront as bf

        if self.penalties is None:
            return None
        if self.reward is not None:
            return bf.LocalAligner(self.reward, *self.penalties)
        return bf.AffineAligner(*self.penalties)


CASES = {
    "short-low": Case("global", 128, 100, 16_384),
    "short-high": Case("global", 128, 2000, 4096),
    "long-low": Case("global", 8192, 100, 128),
    "long-high": Case("global", 4096, 2000, 32),
    "mixed": Case("global", 128, 2000, 512),
    "shared": Case("infix", 128, 500, 2048),
    "affine": Case("global", 256, 500, 1024, (2, 5, 1)),
    "local": Case("local", 256, 500, 512, (6, 5, 3), reward=2),
    "fixed-query": Case("global", 128, 500, 16_384),
}


class Job(NamedTuple):
    case: str
    source: str
    api: str
    task: str
    format: str = ""
    stats: bool = False


def jobs(name, baseline_python):
    for task in ("score", "path"):
        if name == "fixed-query":
            # *_many fixes the QUERY. Never reverse infix semantics or path orientation.
            if baseline_python:
                yield Job(name, "targets", "v0.2.0-many", task)
            yield Job(name, "targets", "many", task)
            yield Job(name, "targets", "iter", task)
            continue
        for source in (("pairs", "reference") if name == "shared" else ("pairs",)):
            yield Job(name, source, "iter", task)
            yield Job(name, source, "cli", task, "tsv")
    if name == "short-high":
        yield Job(name, "pairs", "iter", "path", stats=True)
        yield Job(name, "pairs", "cli", "path", "tsv", True)
        yield Job(name, "pairs", "cli", "path", "jsonl")
        yield Job(name, "pairs", "cli", "path", "jsonl", True)
        yield Job(name, "pairs", "cli", "path", "paf")


def templates(name):
    case = CASES[name]
    rng = random.Random(0x243F6A88)
    dna = b"ACGT"
    table = dna * 64

    def sequence(n):
        return rng.randbytes(n).translate(table)

    def mutate(seq, rate):
        edited = bytearray(seq)
        sites = rng.sample(range(len(seq)), (len(seq) * rate + 5000) // 10000)
        for i in sorted(sites, reverse=True):
            op = rng.randrange(4)
            if op == 0:
                del edited[i]
            elif op == 1:
                edited.insert(i, rng.choice(dna))
            else:
                edited[i] = dna[(dna.index(seq[i]) + rng.randrange(1, 4)) % 4]
        return bytes(edited)

    if name == "shared":
        reference = sequence(8 * case.length)
    if name == "fixed-query":
        query = sequence(case.length)
    for i in range(32):
        length, rate = case.length, case.rate
        if name == "mixed" and i % 4 == 3:
            length, rate = 4096, 100
        if name == "shared":
            start = rng.randrange(len(reference) - length + 1)
            yield mutate(reference[start:start + length], rate), reference
        elif name == "fixed-query":
            yield query, mutate(query, rate)
        else:
            target = sequence(length)
            yield mutate(target, rate), target


def scorer(name):
    import bitfront as bf

    case = CASES[name]
    engine = case.aligner()
    return engine.score if engine else lambda q, t: bf.distance(q, t, mode=case.mode)


# Check each reported optimum against a scalar API call. Replay the path rather
# than requiring a particular tied optimum, then derive stats from the columns.
def replay(name, q, t, score, query, target, cigar):
    qs, qe = query
    ts, te = target
    assert 0 <= qs < qe <= len(q) and 0 <= ts < te <= len(t)
    if CASES[name].mode != "local":
        assert (qs, qe) == (0, len(q))
    if CASES[name].mode == "global":
        assert (ts, te) == (0, len(t))
    assert re.fullmatch(r"(?:[1-9]\d*[=XID])+", cigar)
    i, j = qs, ts
    lengths = dict.fromkeys("=XID", 0)
    gaps = {"I": 0, "D": 0}
    previous = None
    for size, op in re.findall(r"(\d+)([=XID])", cigar):
        n = int(size)
        if op in gaps:
            gaps[op] += op != previous
        elif op == "=":
            assert q[i:i+n] == t[j:j+n]
        else:
            assert all(a != b for a, b in zip(q[i:i+n], t[j:j+n], strict=True))
        lengths[op] += n
        if op != "D":
            i += n
        if op != "I":
            j += n
        previous = op
    assert (i, j) == (qe, te)
    matches, mismatches, inserted, deleted = lengths.values()
    opens = sum(gaps.values())
    edits = mismatches + inserted + deleted
    columns = matches + edits
    case = CASES[name]
    mismatch, opening, extension = case.penalties or (1, 0, 1)
    cost = mismatch * mismatches + opening * opens + extension * (inserted + deleted)
    assert score == (cost if case.reward is None else case.reward * matches - cost)
    return {
        "matches": matches, "mismatches": mismatches, "insertions": inserted, "deletions": deleted,
        "gap_opens": opens, "insertion_runs": gaps["I"], "deletion_runs": gaps["D"], "edits": edits,
        "aligned_columns": columns, "identity": matches / columns, "query_coverage": (qe - qs) / len(q),
        "target_coverage": (te - ts) / len(t),
    }


def python_call(job, pairs, first, size, budget):
    import bitfront as bf

    path = job.task == "path"
    if job.source == "targets":
        query = first[0]
        targets = (t for _, t in pairs)
        if job.api != "iter":
            method = bf.align_many if path else bf.distance_many
            return method(query, targets)
        pairs = ((query, t) for t in targets)
    options = {"batch_size": size, "batch_bytes": budget}
    if job.source == "reference":
        options["reference"] = first[1]
        pairs = (q for q, _ in pairs)
    case = CASES[job.case]
    engine = case.aligner()
    if engine:
        method = engine.align_iter if path else engine.score_iter
    else:
        method = bf.align_iter if path else bf.distance_iter
        options["mode"] = case.mode
    return method(pairs, **options)


def python_peak_bytes():
    if sys.platform == "darwin":
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # Per-image high water, unlike Linux ru_maxrss which spans exec.
    for line in Path("/proc/self/status").read_text().splitlines():
        if line.startswith("VmHWM:"):
            return 1024 * int(line.split()[1])
    raise RuntimeError("Linux peak RSS requires VmHWM in /proc/self/status")


def python_worker(job, count, size, budget):
    import bitfront as bf

    if job.api == "v0.2.0-many" and bf.__version__ != "0.2.0":
        raise ValueError(f"Expected v0.2.0, found {bf.__version__}")
    pool = list(templates(job.case))
    score = scorer(job.case)
    results = python_call(job, iter(pool), pool[0], size, budget)
    for (q, t), result in zip(pool, results, strict=True):
        expected = score(q, t)
        if job.task == "score":
            assert result == expected
        else:
            assert result.score == expected
            stats = replay(job.case, q, t, expected, result.query, result.target, result.cigar)
            if job.stats:
                observed = result.stats
                assert all(getattr(observed, key) == value for key, value in stats.items())
    del results, result

    pairs = islice(cycle(pool), count)
    start = perf_counter_ns()
    results = iter(python_call(job, pairs, pool[0], size, budget))
    result = next(results)
    if job.stats:
        _ = result.stats
    first = perf_counter_ns() - start
    seen = 1
    for seen, result in enumerate(results, 2):
        if job.stats:
            _ = result.stats
    elapsed = perf_counter_ns() - start
    assert seen == count
    print(elapsed, first, python_peak_bytes())


def check_cli(job, pool, output):
    lines = output.decode("ascii").splitlines()
    if job.format == "tsv":
        rows = csv.DictReader(lines, delimiter="\t")
    elif job.format == "jsonl":
        rows = map(json.loads, lines)
    else:
        rows = (line.split("\t") for line in lines)
    score = scorer(job.case)
    for i, ((q, t), row) in enumerate(zip(pool, rows, strict=True)):
        expected = score(q, t)
        if job.format == "paf":
            tags = dict(field.split(":", 1) for field in row[12:])
            assert (row[0], row[5], tags["pi"]) == (f"query{i}", f"target{i}", f"Z:{i}")
            assert (int(row[1]), row[4], int(row[6]), row[11]) == (len(q), "+", len(t), "255")
            assert tags["cg"].startswith("Z:")
            stats = replay(job.case, q, t, expected, map(int, row[2:4]), map(int, row[7:9]), tags["cg"][2:])
            assert (int(row[9]), int(row[10])) == (stats["matches"], stats["aligned_columns"])
            assert tags["NM"] == f'i:{stats["edits"]}'
            continue
        assert (int(row["pair_index"]), row["status"], int(row["score"])) == (i, "ok", expected)
        assert row["query_id"] == f"query{i}"
        assert row["target_id"] == ("ref" if job.source == "reference" else f"target{i}")
        assert ("cigar" in row) == (job.task == "path")
        assert (int(row["query_length"]), int(row["target_length"])) == (len(q), len(t))
        if job.task == "path":
            query = int(row["query_start"]), int(row["query_end"])
            target = int(row["target_start"]), int(row["target_end"])
            stats = replay(job.case, q, t, expected, query, target, row["cigar"])
            assert ("identity" in row) == job.stats
            if job.stats:
                assert all(type(value)(row[key]) == value for key, value in stats.items())


def write_input(directory, source, pairs):
    with (directory / "input").open("wb") as dest:
        for i, (q, t) in enumerate(pairs):
            if source == "reference":
                if not i:
                    (directory / "ref.fa").write_bytes(b">ref\n" + t + b"\n")
                dest.write(f">query{i}\n".encode() + q + b"\n")
            else:
                dest.write(q + b"\t" + t + b"\n")


def command(args, job, directory, workers):
    case = CASES[job.case]
    cmd = [args.cli, "distance" if job.task == "score" else "align", "--output-format", job.format,
           "--mode", case.mode, "-j", str(workers), "--batch-size", str(args.batch_size),
           "--batch-bytes", str(args.batch_bytes)]
    if job.stats:
        cmd.append("--stats")
    if case.penalties:
        cmd += ["--affine", ",".join(map(str, case.penalties))]
    if case.reward is not None:
        cmd += ["--match", str(case.reward)]
    if job.source == "reference":
        return cmd + ["--reference", directory / "ref.fa", directory / "input"]
    return cmd + ["--pairs-tsv", "-"]


def cli_sample(cmd, path, header, count):
    # Linux wait4 includes the pre-exec image. Measure from a tiny launcher
    # instead of letting the Python driver's RSS mask smaller CLI peaks.
    linux = sys.platform == "linux"
    report = path.parent / "usage"
    launch = [path.parent / "stream_rss", report, *cmd] if linux else cmd
    block = bytearray(128 * 1024)
    with path.open("rb") as source:
        start = clock_gettime_ns(CLOCK_MONOTONIC)
        with subprocess.Popen(launch, stdin=source, stdout=subprocess.PIPE) as child:
            if header:
                child.stdout.readline()
            line = child.stdout.readline()
            first = clock_gettime_ns(CLOCK_MONOTONIC)
            seen = line.count(b"\n")
            while n := child.stdout.readinto(block):
                seen += block.count(b"\n", 0, n)
            if linux:
                drained = clock_gettime_ns(CLOCK_MONOTONIC)
                if child.wait():
                    raise subprocess.CalledProcessError(child.returncode, cmd)
                start, end, kib = map(int, report.read_text().split())
                end = max(end, drained)
                peak = kib * 1024
            else:
                _, status, usage = os.wait4(child.pid, 0)
                end = clock_gettime_ns(CLOCK_MONOTONIC)
                child.returncode = os.waitstatus_to_exitcode(status)
                if child.returncode:
                    raise subprocess.CalledProcessError(child.returncode, cmd)
                peak = usage.ru_maxrss
    assert seen == count, (cmd, seen, count)
    return end - start, first - start, peak


def measurements(args, directory, job, pool, count):
    source = directory / "input"
    if job.api == "cli":
        write_input(directory, job.source, pool)
        for workers in args.workers:
            with source.open("rb") as handle:
                output = subprocess.check_output(command(args, job, directory, workers), stdin=handle)
            check_cli(job, pool, output)
        write_input(directory, job.source, islice(cycle(pool), count))
    samples = {w: [] for w in args.workers}
    for r in range(args.rounds):
        for w in args.workers[r % len(args.workers):] + args.workers[:r % len(args.workers)]:
            if job.api == "cli":
                result = cli_sample(command(args, job, directory, w), source, job.format == "tsv", count)
            else:
                python = args.baseline_python if job.api == "v0.2.0-many" else sys.executable
                cmd = [python, __file__, "--worker", json.dumps(job), str(count),
                       str(args.batch_size), str(args.batch_bytes)]
                output = subprocess.check_output(cmd, env=dict(os.environ, RAYON_NUM_THREADS=str(w)))
                result = tuple(map(int, output.split()))
            samples[w].append(result)
    return samples


def report(args, directory):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["arch", *Job._fields, "model", "mode", "workers", "batch_size", "batch_bytes", "pairs",
                     "query_bp", "target_bp", "median_ns", "mad_ns", "first_ns", "peak_rss_bytes",
                     "pairs_per_s", "bases_per_s", "speedup_1", "round_ns", "round_first_ns", "round_rss_bytes"])
    for name in args.case:
        case = CASES[name]
        pool = list(templates(name))
        for job in jobs(name, args.baseline_python):
            counts = [min(32, case.count) if args.smoke else case.count]
            if job.task == "path" and name in ("short-low", "fixed-query"):
                counts = args.counts
            for count in counts:
                samples = measurements(args, directory, job, pool, count)
                one = median(t for t, _, _ in samples[1]) if 1 in samples else None
                cycles, tail = divmod(count, len(pool))
                bp = [sum(len(pair[k]) * (cycles + (i < tail)) for i, pair in enumerate(pool)) for k in (0, 1)]
                limits = ("", "") if job.api.endswith("many") else (args.batch_size, args.batch_bytes)
                for w, rounds in samples.items():
                    times, first, rss = zip(*rounds)
                    ns = median(times)
                    raw = [";".join(map(str, values)) for values in (times, first, rss)]
                    writer.writerow([platform.machine(), *job, case.model, case.mode, w, *limits, count, *bp,
                                     ns, median(abs(t - ns) for t in times), median(first), max(rss),
                                     f"{count * 1e9 / ns:.3f}", f"{bp[1] * 1e9 / ns:.3f}",
                                     f"{one / ns:.3f}" if one else "", *raw])
                sys.stdout.flush()


def positive(text):
    value = int(text)
    if value <= 0:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return value


def main():
    if not __debug__:
        raise SystemExit("Run without -O: validation requires assertions")
    if sys.argv[1:2] == ["--worker"]:
        return python_worker(Job(*json.loads(sys.argv[2])), *map(int, sys.argv[3:]))
    parser = argparse.ArgumentParser(description=__doc__)
    # Keep an explicit "./" intact: removing it switches subprocess to a PATH lookup.
    parser.add_argument("--cli", required=True, help="release bitfront executable")
    parser.add_argument("--baseline-python", help="also measure *_many in this v0.2.0 environment")
    parser.add_argument("--smoke", action="store_true", help="small inputs, one round and smaller batches")
    parser.add_argument("--case", nargs="+", choices=CASES, default=list(CASES))
    parser.add_argument("--workers", nargs="+", type=positive, default=[1, 4])
    parser.add_argument("--counts", nargs="+", type=positive, help="path record counts for short-low and fixed-query")
    parser.add_argument("--batch-size", type=positive)
    parser.add_argument("--batch-bytes", type=positive, default=1_048_576)
    parser.add_argument("--rounds", type=positive)
    args = parser.parse_args()
    if sys.platform not in ("darwin", "linux"):
        parser.error("peak RSS measurement requires macOS or Linux")
    args.rounds = args.rounds or (1 if args.smoke else 3)
    args.batch_size = args.batch_size or (8 if args.smoke else 256)
    args.counts = args.counts or ([32, 128] if args.smoke else [4096, 32_768, 262_144])
    with tempfile.TemporaryDirectory(prefix="bitfront-streams-") as tmp:
        directory = Path(tmp)
        if sys.platform == "linux" and any(
            job.api == "cli" for name in args.case for job in jobs(name, args.baseline_python)
        ):
            probe = Path(__file__).with_name("stream_rss.c")
            subprocess.run(["cc", "-O2", probe, "-o", directory / "stream_rss"], check=True)
        report(args, directory)


if __name__ == "__main__":
    main()
