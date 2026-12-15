"""Render Sassy and Sassy2 timing and peak heap plots from a figures --windows CSV."""

import argparse
from pathlib import Path

from plot import ARCHES, load
from plot_local import BLUE, GOLD, INK, MUTED, RED, Axis, Curve, render


CPUS = {**ARCHES, "avx2": "x86-64 · AVX2", "x86_64": "x86-64 · portable"}
ENGINES = {
    "Sassy": [("search", "Sassy", RED), ("search_texts", "Sassy batch", GOLD)],
    "Sassy2": [("search_encoded_patterns", "Sassy2", RED)],
}


def panel(name, groups):
    # The CSV key also includes hit counts, so engines must agree before plotting.
    dimensions = {(unit, int(records), int(target)) for _, _, _, _, unit, records, target, _ in groups}
    if len(dimensions) != 1:
        raise ValueError(f"Inconsistent record sizes or units for {name}")
    unit, records, target = dimensions.pop()
    if name == "Sassy":
        axis = Axis("1 pattern", "Pattern length (bp) / edit limit", "category", "record")
        subtitle = "Forward best hit   ·   Traceback"
        points = {f"{bp}/{k}": measurements for (n, bp, k, *_), measurements in groups.items() if n == "1"}
        if unit != "record" or len(points) != len(groups):
            raise ValueError("Expected distinct single-pattern best-hit workloads")
    else:
        axis = Axis("GRCh38", "Number of patterns", unit="scan")
        subtitle = "Both strands   ·   23 bp patterns   ·   k = 3"
        points = {int(n): measurements for (n, bp, k, *_), measurements in groups.items() if (bp, k) == ("23", "3")}
        if unit != "scan" or len(points) != len(groups):
            raise ValueError("Expected distinct 23 bp multi-pattern scans at k = 3")
    return axis, subtitle, f"{records} records   ·   {target:,} bp each", points


def main(source, directory):
    arch, cases = load(source, panels=ENGINES)
    directory.mkdir(parents=True, exist_ok=True)
    for name, groups in cases.items():
        axis, subtitle, inputs, points = panel(name, groups)
        details = [(subtitle, MUTED), (CPUS[arch], INK), (inputs, MUTED)]
        for index, metric in enumerate(("time", "heap")):
            lines = [Curve(label, color, {x: row[engine][index] for x, row in points.items()})
                     for engine, label, color in [*ENGINES[name], ("Bitfront", "Bitfront", BLUE)]]
            path = directory / f"{name.lower()}-{metric}.png"
            render(path, lines, axis, metric, f"Bitfront vs {name}", details)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="search CSV")
    parser.add_argument("output", type=Path, help="output directory")
    args = parser.parse_args()
    main(args.source, args.output)
