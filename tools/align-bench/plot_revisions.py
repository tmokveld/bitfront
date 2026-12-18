"""Plot paired release and working-tree measurements from revisions.py."""

import argparse
from collections import defaultdict
from pathlib import Path

from plot_local import BLUE, GOLD, INK, MUTED, PLATFORMS, RATE, Axis, Curve, render
from revisions import load_pairs

LENGTH = Axis("1% planted edits", "Template length (bp)")


def load(source):
    pairs, arch, baseline = load_pairs(source)
    data = defaultdict(dict)
    for key, versions in pairs.items():
        if (key.case != "mixed" or key.mode != "global" or key.bound != "unbounded" or
                key.model not in ("levenshtein", "affine") or key.task not in ("score", "path") or
                key.phase not in ("direct", "steady")):
            continue
        length, rate = key.length, key.rate_bp
        for axis, x, include in (("length", length, rate == 100), ("rate", rate, length == 1000 and rate > 0)):
            if include:
                for version, sample in versions.items():
                    points = data[axis, key.task, key.model, version]
                    if x in points:
                        raise ValueError(f"Duplicate {axis} sample: {key}")
                    points[x] = sample.ns, sample.peak
    return data, arch, baseline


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
