"""Time the two builds in an installed x86-64 wheel, in alternating processes."""

import json
import os
import random
import subprocess
import sys
from statistics import median
from time import perf_counter_ns


def cases():
    import bitfront

    rng = random.Random(1)
    affine = bitfront.AffineAligner(4, 6, 2)
    local = bitfront.LocalAligner(2, 4, 6, 2)
    calls = {"distance": bitfront.distance, "align": bitfront.align, "affine align": affine.align,
             "local score": local.score, "local align": local.align}
    for length, rate in ((150, 0.05), (1000, 0.05), (1000, 0.3), (5000, 0.1)):
        pairs = []
        for _ in range(8):
            target = rng.choices(b"ACGT", k=length)
            query = [b for base in target
                     for b in ([base] if rng.random() >= rate else rng.choice([[], [base, 65], [rng.choice(b"ACGT")]]))]
            pairs.append((bytes(query), bytes(target)))
        for name, call in calls.items():
            yield f"{name} | {length} bp {rate:.0%}", call, pairs


def worker():
    rows = {}
    for label, call, pairs in cases():
        samples, end = [], perf_counter_ns() + 100_000_000
        while len(samples) < 5 or perf_counter_ns() < end:
            start = perf_counter_ns()
            for query, target in pairs:
                call(query, target)
            samples.append((perf_counter_ns() - start) / len(pairs))
        rows[label] = median(samples)
    print(json.dumps([bool(sys.modules.get("bitfront._v3._native")), rows]))


def main():
    runs = {"1": [], "": []}
    for launch in range(6):
        for baseline in ("1", "") if launch % 2 else ("", "1"):
            env = dict(os.environ, BITFRONT_BASELINE=baseline)
            avx2, rows = json.loads(subprocess.check_output([sys.executable, __file__, "worker"], env=env))
            if avx2 == bool(baseline):
                raise SystemExit("This wheel or processor does not offer both builds")
            runs[baseline].append(rows)
    print("| Call | Input | Baseline ns | AVX2 ns | Speedup |\n|---|---|---:|---:|---:|")
    for label in runs[""][0]:
        old, new = (median(rows[label] for rows in runs[key]) for key in ("1", ""))
        print(f"| {label} | {old:,.0f} | {new:,.0f} | {old / new:.2f}x |")


if __name__ == "__main__":
    worker() if sys.argv[1:] == ["worker"] else main()
