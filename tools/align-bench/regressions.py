"""Report nonblocking time and peak heap signals from a paired revisions CSV."""

import argparse
import csv
from collections import Counter
from pathlib import Path

from revisions import ROUNDS, load_pairs

TIME_PERCENT, TIME_NS = 15, 500
MAD_FACTOR, SLOW_ROUNDS = 3, 7
HEAP_PERCENT, HEAP_KIB = 20, 16
LIMIT = 8


def workload(key):
    size = f"{key.length:,}"
    if key.patterns > 1:
        size = f"{key.patterns}×{size}"
    if key.target_bp != key.length:
        size += f"→{key.target_bp:,}"
    if key.rate_bp is not None:
        size += f" {key.rate_bp / 100:g}%"
    bound = "" if key.bound == "unbounded" else f"{key.bound} "
    if key.bound == "at-most":
        bound = f"k={key.cutoffs} "
    return (f"{key.case} · {key.model} {key.mode} {key.task} · {size} · "
            f"{bound}{key.phase} n={key.inputs}")


def rows(metric, signals, scale):
    for key, before, after, slower in signals[:LIMIT]:
        delta = after - before
        relative = f"{delta / before:+.1%}" if before else "from zero"
        rounds = f"{slower}/{len(ROUNDS)}" if slower else "—"
        print(f"| {metric} | {workload(key)} | {before / scale:,.3f} | {after / scale:,.3f} | "
              f"+{delta / scale:,.3f} ({relative}) | {rounds} |")


def report(source, platform):
    pairs, arch, baseline = load_pairs(source)
    tasks = Counter()
    time, heap = [], []
    for key, versions in pairs.items():
        if baseline == "v0.2.0" and key.phase == "batch":
            continue  # A collecting loop vs a batch API, not the same operation.
        tasks[key.task] += 1
        old, new = versions[baseline], versions["working"]
        elapsed = new.ns - old.ns
        if (elapsed >= TIME_NS and 100 * elapsed >= TIME_PERCENT * old.ns
                and elapsed > MAD_FACTOR * max(old.mad, new.mad)):
            slower = sum(b > a for a, b in zip(old.rounds, new.rounds))
            if slower >= SLOW_ROUNDS:
                time.append((key, old.ns, new.ns, slower))
        growth = new.peak - old.peak
        if growth >= HEAP_KIB * 1024 and 100 * growth >= HEAP_PERCENT * old.peak:
            heap.append((key, old.peak, new.peak, None))
    count = sum(tasks.values())
    if not count:
        raise ValueError("No comparable workloads")
    time.sort(key=lambda row: row[2] / row[1], reverse=True)
    heap.sort(key=lambda row: row[2] - row[1], reverse=True)
    coverage = ", ".join(f"{n} {task}" for task, n in sorted(tasks.items()))
    print(f"## Bitfront working tree vs {baseline} · {platform} ({arch})\n")
    print(f"**Time signals: {len(time)} · Peak heap signals: {len(heap)}** · Nonblocking. "
          f"Paired workloads: {count} ({coverage}), {len(ROUNDS)} rounds each.\n")
    if count != len(pairs):
        print(f"Excluded {len(pairs) - count} historical loop-to-batch comparisons.\n")
    print(f"- Median time per call (per pair for batches): up ≥{TIME_PERCENT}% and ≥{TIME_NS} ns, "
          f"more than {MAD_FACTOR}× the larger median absolute deviation, "
          f"and slower in ≥{SLOW_ROUNDS}/{len(ROUNDS)} paired rounds.")
    print(f"- Peak live heap per sweep: up ≥{HEAP_PERCENT}% and ≥{HEAP_KIB} KiB "
          "(absolute threshold only from zero).\n")
    if time or heap:
        print(f"Largest changes shown: time by percentage ({min(len(time), LIMIT)} of {len(time)}), "
              f"heap by bytes ({min(len(heap), LIMIT)} of {len(heap)}).\n")
        print(f"| Metric | Workload (template→target bp, n=inputs) | {baseline} | Working | Change | Slower rounds |")
        print("|---|---|---:|---:|---:|---:|")
        rows("Time (µs)", time, 1000)
        rows("Peak (KiB)", heap, 1024)
        print()
    print(f"All workloads, rounds and heap measurements: `{source.name}` in the runner’s release comparison artifact.\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="revisions CSV")
    parser.add_argument("--platform", required=True, help="label for the measured host")
    args = parser.parse_args()
    try:
        report(args.source, args.platform)
    except (OSError, csv.Error, KeyError, ValueError) as error:
        raise SystemExit(f"Cannot assess regressions in {args.source}: {error}") from error
