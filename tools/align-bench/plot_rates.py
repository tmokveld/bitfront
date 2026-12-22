"""Render Levenshtein and global affine timing plots from the rates benchmark."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

from plot_local import BLUE, GOLD, GREEN, INK, MUTED, PLATFORMS, RATE, RED, Curve, render


PANELS = {
    ("levenshtein", mode): (f"{mode.title()} Levenshtein", "Unit edit costs")
    for mode in ("global", "prefix", "suffix", "infix")
}
PANELS["affine", "global"] = ("Global affine", "Mismatch 2   ·   Gap 5 + k")
PANELS["dual", "global"] = ("Global two-piece affine", "Mismatch 4   ·   Gap min(6 + 2k, 24 + k)")


def load(source):
    data = defaultdict(dict)
    rates = set()
    with source.open(newline="") as f:
        for row in csv.DictReader(f):
            model, mode = row["model"], row["mode"]
            key = model, mode, row["task"], row["engine"]
            rate, ns = int(row["rate_bp"]), int(row["median_ns"])
            rounds = [int(row[f"round_{i}_ns"]) for i in range(1, 10)]
            target = 1000 if mode == "global" else 4000
            if ((model, mode) not in PANELS or int(row["length"]) != 1000 or int(row["target_bp"]) != target
                    or rate in data[key] or min(rounds) <= 0 or median(rounds) != ns):
                raise ValueError(f"Invalid or duplicate timing: {key} at {rate}")
            data[key][rate] = ns
            rates.add(rate)
    if not (len(rates) == 20 or rates == {0, 100, 1000, 10000}) or min(rates) != 0 or max(rates) != 10000:
        raise ValueError("Expected a complete edit-rate sweep")
    for key, points in data.items():
        if points.keys() != rates:
            raise ValueError(f"Incomplete edit-rate sweep: {key}")
        del points[0]  # The exact-match control has no position on the log axis.
    return data


def main(source, directory, platform):
    data = load(source)
    ksw2 = any(engine == "KSW2" for _, _, _, engine in data)
    directory.mkdir(parents=True, exist_ok=True)
    for (model, mode), (name, scoring) in PANELS.items():
        target = "1,000" if mode == "global" else "4,000"
        details = [(scoring, MUTED), (PLATFORMS[platform] if platform else "48 pairs per rate", INK),
                   (f"{target} bp target   ·   9 rounds", MUTED)]
        for task, suffix, label in (("score", "score", "Score only"), ("align", "path", "Traceback")):
            if model == "levenshtein":
                peers = [("rust-edlib", GOLD), ("WFA2", RED)]
            else:
                peers = [("WFA2 High" if task == "score" else "WFA2 Singletrack", RED), ("BiWFA", GREEN)]
                if ksw2:
                    peers.append(("KSW2", GOLD))
            lines = [Curve(engine, color, data.pop((model, mode, task, engine)))
                     for engine, color in [*peers, ("Bitfront", BLUE)]]
            path = directory / f"{mode}-{model}-1kb-{suffix}.png"
            render(path, lines, RATE, "time", f"{name} · {label}", details)
    if data:
        raise ValueError(f"Unexpected timing series: {list(data)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="rates CSV")
    parser.add_argument("output", type=Path, help="output directory")
    parser.add_argument("--platform", choices=PLATFORMS, help="label with the measured host")
    args = parser.parse_args()
    main(args.source, args.output, args.platform)
