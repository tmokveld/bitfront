"""Plot paired release and working-tree measurements from revisions.py."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

from plot_local import BLUE, GOLD, INK, MUTED, PLATFORMS, RATE, Axis, Curve, render
from revisions import RELEASES

LENGTH = Axis("1% planted edits", "Template length (bp)")


def load(source):
    data = defaultdict(dict)
    pairs = defaultdict(set)
    arches = set()
    baselines = set()
    with source.open(newline="") as file:
        for row in csv.DictReader(file):
            arches.add(row["arch"])
            key = tuple(row[k] for k in ("case", "model", "mode", "length", "rate_bp", "patterns", "target_bp",
                                        "inputs", "bound", "cutoffs", "scores", "task", "phase", "calls"))
            version = row["revision"]
            if version != "working":
                baselines.add(version)
            samples = [int(row[f"round_{i}_ns"]) for i in range(1, 10)]
            ns, peak = int(row["median_ns"]), int(row["peak_bytes"])
            if (version in pairs[key] or min(samples) <= 0 or median(samples) != ns or
                    median(abs(n - ns) for n in samples) != int(row["mad_ns"]) or
                    not 0 <= int(row["retained_bytes"]) <= peak):
                raise ValueError(f"Invalid or duplicate measurement: {key} {version}")
            pairs[key].add(version)
            if (row["case"] != "mixed" or row["mode"] != "global" or row["bound"] != "unbounded" or
                    row["model"] not in ("levenshtein", "affine") or row["task"] not in ("score", "path") or
                    row["phase"] not in ("direct", "steady")):
                continue
            length, rate = int(row["length"]), int(row["rate_bp"])
            for axis, x, include in (("length", length, rate == 100), ("rate", rate, length == 1000 and rate > 0)):
                if include:
                    points = data[axis, row["task"], row["model"], version]
                    if x in points:
                        raise ValueError(f"Duplicate {axis} sample: {key}")
                    points[x] = ns, peak
    if len(baselines) != 1 or not baselines.issubset(RELEASES):
        raise ValueError("Expected one known baseline")
    baseline = baselines.pop()
    if len(arches) != 1 or any(versions != {baseline, "working"} for versions in pairs.values()):
        raise ValueError("Expected paired measurements on one architecture")
    return data, arches.pop(), baseline


def main(source, directory, platform):
    data, arch, baseline = load(source)
    directory.mkdir(parents=True, exist_ok=True)
    details = [(f"Dashed: {baseline}   ·   Solid: working tree", MUTED), (PLATFORMS.get(platform, arch), INK),
               ("Unit edits   ·   Affine mismatch 2, gap 5 + k", MUTED)]
    for panel, axis in (("length", LENGTH), ("rate", RATE)):
        for task, label in (("score", "Score only"), ("path", "Traceback")):
            for index, metric in enumerate(("time", "heap")):
                lines = []
                for model, name, colors in (("levenshtein", "Edit", ("#AEDFF8", BLUE)),
                                            ("affine", "Affine", ("#FFE0AA", GOLD))):
                    for version, color in zip((baseline, "working"), colors):
                        points = data[panel, task, model, version]
                        values = {x: pair[index] for x, pair in points.items()}
                        lines.append(Curve(f"{name} {version}", color, values, version == baseline))
                path = directory / f"revisions-{panel}-{task}-{metric}.png"
                render(path, lines, axis, metric, f"Global alignment · {label}", details, overlay=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="revisions CSV")
    parser.add_argument("output", type=Path, help="plot directory")
    parser.add_argument("--platform", choices=PLATFORMS, help="label with the measured host")
    args = parser.parse_args()
    main(args.source, args.output, args.platform)
