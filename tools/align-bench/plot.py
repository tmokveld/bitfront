"""Render the two native benchmark CSVs with Python's standard library."""
import csv
import math
from pathlib import Path
from statistics import median
import sys


ARCHES = {"arm64": "ARM64 · NEON", "avx512": "x86-64 · AVX-512"}
METHODS = {
    "Sassy": {"search", "search_texts"},
    "Sassy2": {"search_encoded_patterns"},
    "WFA2-lib": {"Singletrack", "BiWFA"},
}
# Workload column, subtitle, time unit and scale from nanoseconds.
PANELS = {
    "Sassy": ("Pattern / k", "Best forward hit with traceback · 256 records of 1,024 bp", "µs / record", 1_000),
    "Sassy2": ("Patterns", "Both strands · 23 bp patterns · k = 3 · 16 × 1,048,576 bp from GRCh38", "ms / scan", 1_000_000),
    "WFA2-lib": ("Template", "Global affine alignment with traceback · 1% edits · four pairs per length", "µs / pair", 1_000),
}
BLUE, RUST, INK, MUTED, LINE = "#1d61ba", "#ae4a14", "#102941", "#4b6279", "#dbe4ed"


def load(path, *, arch=None, panels=PANELS):
    cases = {name: {} for name in panels}
    with path.open(newline="") as source:
        for row in csv.DictReader(source):
            if arch is None:
                arch = row["arch"]
            name, method = row["comparison"], row["engine"]
            key = tuple(row[k] for k in ("patterns", "pattern_bp", "k", "template_bp", "unit", "records", "target_bp", "hits"))
            times = cases[name].setdefault(key, {})
            ns = int(row["median_ns"])
            values = [int(row[f"ns{i}"]) for i in range(1, 10)]
            peak = int(row["peak_heap_bytes"])
            if row["arch"] != arch or method in times or min(values) <= 0 or median(values) != ns or peak < 0:
                raise ValueError(f"Invalid sample row: {arch}, {name}, {key}, {method}")
            times[method] = (ns, peak)
    for name, groups in cases.items():
        if len(groups) != 7 or any(t.keys() != METHODS[name] | {"Bitfront"} for t in groups.values()):
            raise ValueError(f"Incomplete {arch} measurements for {name}")
    return arch, cases


def label(key):
    patterns, bp, k, template = key[:4]
    if template:
        return f"{int(template) // 1000} kb"
    return f"{bp} bp / {k}" if patterns == "1" else patterns


def duration(value):
    decimals = 2 if value < 10 else 1 if value < 100 else 0
    return f"{value:,.{decimals}f}"


def comparison(name, measurements):
    # Break timing ties by method name, never by memory consumption.
    peer = min(METHODS[name], key=lambda m: (measurements[m][0], m))
    return measurements["Bitfront"], measurements[peer]


def draw(arm, x86):
    title = "Bitfront vs Sassy, Sassy2 and WFA2-lib"
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="972" viewBox="0 0 1000 972" role="img" aria-labelledby="title desc">',
        f'<title id="title">{title}</title>',
        '<desc id="desc">Both ratios use the method with the lowest median runtime in the other library for each workload. A ratio above 1× means Bitfront took less time or used less peak heap.</desc>',
        '<rect width="1000" height="972" fill="white"/>',
        '<g font-family="Helvetica Neue, Arial, DejaVu Sans, sans-serif" style="font-variant-numeric:tabular-nums">',
    ]

    def text(x, y, s, size=15, color=INK, anchor="start", weight=400):
        svg.append(f'<text x="{x:.1f}" y="{y}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{color}">{s}</text>')

    def line(x1, y1, x2, y2, color=LINE, width=1):
        svg.append(f'<line x1="{x1:.1f}" y1="{y1}" x2="{x2:.1f}" y2="{y2}" stroke="{color}" stroke-width="{width}"/>')

    def ratio_cell(right, y, bf, peer):
        if not bf:
            text(right, y, "—", 14, MUTED, "end")
            return
        ratio = peer / bf
        color = BLUE if ratio > 1 else RUST if ratio < 1 else MUTED
        strength = min(1, abs(math.log2(ratio)) / 4) if ratio else 1
        svg.append(f'<rect x="{right-66}" y="{y-17}" width="72" height="25" fill="{color}" fill-opacity="{0.05 + 0.13*strength:.3f}"/>')
        value = f"{ratio:,.0f}" if ratio >= 100 else f"{ratio:.2f}"
        if value == "1.00" and peer != bf:
            value = f"{ratio:.3f}"
            if value == "1.000":
                value = "&lt;1.00" if peer < bf else "&gt;1.00"
        elif 0 < ratio < 0.005:
            value = "&lt;0.01"
        text(right, y, value + "×", 14, color, "end", 700)

    text(24, 35, title, 25, weight=700)
    text(976, 35, "1 thread · 9 timing rounds", 16, MUTED, "end")
    text(24, 59, "Ratios = other library / Bitfront. Both use the method with the lowest median runtime.", 15, MUTED)
    text(976, 59, "Above 1×: less time or heap for Bitfront", 15, BLUE, "end", 600)
    line(24, 74, 976, 74)
    text(24, 98, "Comparison", 14, MUTED, weight=600)
    starts = (124, 563)
    for start, arch, cpu in zip(starts, ARCHES.values(), ("Apple M5 Pro", "AMD EPYC 9654P")):
        text(start, 98, arch, 17, weight=700)
        text(start + 413, 98, cpu, 15, MUTED, "end")

    top = 110
    for name, (heading, subtitle, unit, scale) in PANELS.items():
        if arm[name].keys() != x86[name].keys():
            raise ValueError(f"Inputs or hit counts differ between architectures for {name}")
        svg.append(f'<rect x="16" y="{top}" width="968" height="34" fill="#edf3f9"/>')
        text(24, top + 23, name, 17, weight=700)
        text(124, top + 23, subtitle, 15)
        axis, first = top + 77, top + 87
        bottom = first + 26 * len(arm[name])
        text(24, axis, heading, 14, MUTED, weight=600)
        for i, key in enumerate(arm[name]):
            y = first + i * 26
            line(24, y, 976, y)
            text(24, y + 18, label(key), 14, weight=600)
        line(24, bottom, 976, bottom)
        line(550, top + 34, 550, bottom, "#a2b2c3")
        for start, data in zip(starts, (arm, x86)):
            line(start + 204, top + 40, start + 204, bottom)
            for offset, metric, ratio in [(0, f"Median time · {unit}", "Speedup"), (217, "Peak live heap · KiB", "Ratio")]:
                x = start + offset
                text(x + 98, top + 55, metric, 14, anchor="middle", weight=600)
                text(x + 55, axis, "Bitfront", 13, MUTED, "end", 600)
                text(x + 121, axis, name, 13, MUTED, "end", 600)
                text(x + 196, axis, ratio, 13, MUTED, "end", 600)
            for i, key in enumerate(arm[name]):
                (bf, heap), (peer, other_heap) = comparison(name, data[name][key])
                y = first + i * 26 + 18
                text(start + 55, y, duration(bf / scale), 14, anchor="end")
                text(start + 121, y, duration(peer / scale), 14, anchor="end")
                ratio_cell(start + 196, y, bf, peer)
                for offset, size in [(272, heap), (338, other_heap)]:
                    value = duration(size / 1024) if heap else f"{size:,} B"
                    text(start + offset, y, value, 14, anchor="end")
                ratio_cell(start + 413, y, heap, other_heap)
        top = bottom + 12
    text(24, 962, "Peak heap includes reusable indexes, scratch space and results. It excludes inputs and stack memory.", 14, MUTED)
    return "\n".join([*svg, "</g>", "</svg>", ""])


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    arm, x86 = (load(directory / f"{arch}.csv", arch=arch)[1] for arch in ARCHES)
    (directory / "comparison.svg").write_text(draw(arm, x86), encoding="utf-8")
