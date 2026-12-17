"""Render the local benchmark CSV with Pillow."""

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
from typing import NamedTuple

from PIL import Image, ImageDraw, ImageFont


INK, MUTED, GRID, BG = "#F2F3F5", "#BCC1C6", "#3B3C3D", "#272727"
BLUE, GOLD, RED, GREEN = "#00BAFF", "#FFB441", "#FF5A67", "#00E995"
MODELS = {
    "fixed": ("Fixed", "#FFCD60", "+2 / −1 / 2k"),
    "affine": ("Affine", BLUE, "+2 / −6 / (5 + 3k)"),
    "dual": ("Two-piece", "#D39AFF", "+2 / −6 / min(4 + 2k, 24 + k)"),
}


class Axis(NamedTuple):
    context: str
    label: str
    scale: str = "log"
    unit: str = "pair"


RATE = Axis("1,000 bp", "Planted edit rate", "rate")
PANELS = {
    "rate": RATE,
    "length": Axis("5% planted edits", "Template length (bp)"),
    "clip": Axis("1,000 bp exact core", "Padding per end of both inputs (bp)", "linear"),
}
KERNELS = ("Striped", "Scan", "Diag")
PLATFORMS = {
    "arm64": "Apple M5 Pro · ARM64 NEON",
    "avx512": "AMD EPYC 9654P · AVX-512",
    "ubuntu-24.04": "Ubuntu 24.04 · x86-64",
    "ubuntu-24.04-arm": "Ubuntu 24.04 · ARM64",
}


def load(path):
    data = defaultdict(lambda: defaultdict(dict))
    with path.open(newline="") as source:
        for row in csv.DictReader(source):
            panel, task = row["panel"], row["task"]
            if panel not in PANELS or task not in ("score", "align"):
                continue
            length, rate, q, t = (int(row[k]) for k in ("length", "rate_bp", "q_clip", "t_clip"))
            if panel == "rate" and (length != 1000 or q or t or not rate):
                continue  # Zero edits has no position on the logarithmic axis.
            if panel == "length" and (rate != 500 or q or t):
                continue
            if panel == "clip" and (length != 1000 or rate or q != t):
                continue
            x = {"rate": rate, "length": length, "clip": q}[panel]
            key = panel, task, row["model"], row["version"]
            points = data[key][row["engine"]]
            ns, heap = float(row["median_ns"]), int(row["peak_bytes"])
            if x in points or not ns > 0 or heap < 0:
                raise ValueError(f"Invalid or duplicate sample: {key} {row['engine']} at {x}")
            points[x] = ns, heap

    # Use the *same* fastest kernel for the time and memory figures at each rate.
    for (panel, task, model, version), engines in data.items():
        if panel == "rate" and model == "affine" and any(k in engines for k in KERNELS):
            kernels = [engines[k] for k in KERNELS]
            if not all(k.keys() == kernels[0].keys() for k in kernels):
                raise ValueError(f"Incomplete Parasail medians: {version} {task}")
            engines["Parasail"] = {x: min((k[x] for k in kernels), key=lambda p: p[0]) for x in kernels[0]}
    return data


class Curve(NamedTuple):
    name: str
    color: str
    points: dict
    dashed: bool = False


def curves(data, panel, task, metric, peers, platform=None):
    def samples(model, version, engine="Bitfront"):
        pairs = data[panel, task, model, version].get(engine, {})
        return {x: pair[1 if metric == "heap" else 0] for x, pair in pairs.items()}

    if peers:
        if not platform:
            yield Curve("Baseline", "#BEA2FA", samples("affine", "baseline"), True)
        versions = ("final",) if platform else ("final", "baseline", "initial")
        for name, color in (("lWFA", RED), ("lBiWFA", GREEN), ("Parasail", GOLD)):
            if name == "lBiWFA" and task == "score":
                continue
            for version in versions:
                points = samples("affine", version, name)
                if points:
                    break
            yield Curve(name, color, points)
        if platform:
            yield Curve("SeqAn3", "#D39AFF", samples("affine", "final", "SeqAn3"))
            # SSW and Parasail often coincide. Leave the solid line visible in the gaps.
            yield Curve("SSW", INK, samples("affine", "final", "SSW"), True)
        yield Curve("Bitfront", BLUE, samples("affine", "final"))
        return

    for model, (name, color, _) in MODELS.items():
        final = samples(model, "final")
        if metric == "speedup" or panel != "rate":
            old = samples(model, "initial" if model == "dual" else "baseline")
            if metric == "speedup":
                if old.keys() != final.keys():
                    raise ValueError(f"Unpaired timings for {model} {task}")
                final = {x: old[x] / ns for x, ns in final.items()}
            elif old:
                suffix = " init" if model == "dual" else " base"
                yield Curve(name + suffix, color, old, True)
        yield Curve(name, color, final)


def value(n, metric, tick=False):
    if metric == "speedup":
        return (f"{n:g}" if tick else f"{n:.2f}") + "×"
    if metric == "heap":
        step, units = 1024, ("B", "KiB", "MiB", "GiB")
    else:
        step, units = 1000, ("ns", "µs", "ms", "s")
    for unit in units:
        if n < step or unit == units[-1]:
            break
        n /= step
    number = f"{n:.2f}"
    if tick or unit == "B":
        number = number.rstrip("0").rstrip(".")
    return f"{number} {unit}"


# Draw at twice the export resolution for antialiased strokes and circles.
WIDTH, HEIGHT = 6080, 2568
MARGIN, TOP, BOTTOM = 144, 532, 2072


def font(size, style="body"):
    root = Path("/System/Library/Fonts")
    if (root / "Avenir Next.ttc").exists():
        if style == "mono":
            return ImageFont.truetype(str(root / "Menlo.ttc"), size)
        return ImageFont.truetype(str(root / "Avenir Next.ttc"), size, index=2 if style == "bold" else 7)
    suffix = {"bold": "-Bold", "mono": "Mono", "body": ""}[style]
    return ImageFont.truetype(f"DejaVuSans{suffix}.ttf", size)


TITLE, SUB, DETAIL = font(126, "bold"), font(82), font(74)
TICK, NAME, NUMBER = font(82, "mono"), font(92, "mono"), font(88, "mono")


def vertical(lines, metric):
    values = [v for line in lines for v in line.points.values()]
    low, high = min(values), max(values)
    if metric == "speedup":
        low, high = min(0.9, low), max(1.1, high)
    if not high:
        return lambda _: BOTTOM, [0], False
    # Keep a distinct zero row below the positive heap axis, never a log(0) proxy.
    has_zero = low == 0
    if has_zero:
        low = min(v for v in values if v)
    bottom = BOTTOM - 200 if has_zero else BOTTOM
    if high < 5 * low:
        # Linear ticks for small spreads, anchored at parity on a speedup plot.
        anchor = 1 if metric == "speedup" else 0
        if high == low:
            low = high * 0.5
        rough = (high - low) / 6
        unit = 10 ** math.floor(math.log10(rough))
        step = next(n * unit for n in (1, 2, 2.5, 5, 10) if n * unit >= rough)
        ticks = [anchor + i * step for i in range(math.ceil((low - anchor) / step), math.floor((high - anchor) / step) + 1)]
        scale = float
    elif metric == "time":
        scale = math.log10
        factors = (1,) if high / low > 1000 else (1, 2, 5)
        ticks = [n * 10**i for i in range(math.floor(scale(low)), math.ceil(scale(high)) + 1) for n in factors]
    else:
        scale = math.log2
        step = math.ceil((scale(high) - scale(low)) / 7)
        ticks = [2**i for i in range(math.ceil(scale(low)), math.floor(scale(high)) + 1) if i % step == 0]

    def y(v):
        if v == 0:
            return BOTTOM
        return bottom - (scale(v) - scale(low)) / (scale(high) - scale(low)) * (bottom - TOP)

    return y, ([0] if has_zero else []) + [v for v in ticks if low <= v <= high], has_zero


def label_rows(ends):
    # Subtract the required spacing, then pool adjacent labels that are out of
    # order. Each cluster stays centered on its endpoints without crossing lines.
    gap = 138
    blocks = []
    for i, (y, _, _) in enumerate(ends):
        center, count = y - i * gap, 1
        while blocks and blocks[-1][0] > center:
            prev, size = blocks.pop()
            center = (prev * size + center * count) / (size + count)
            count += size
        blocks.append((center, count))
    i = 0
    for center, count in blocks:
        center = max(TOP - 44, min(center, BOTTOM + 36 - gap * (len(ends) - 1)))
        for _ in range(count):
            yield center + i * gap
            i += 1


def draw(path, lines, panel, task, metric, peers, platform=None):
    subject = "Local affine alignment" if peers else "Bitfront"
    if task == "score":
        title = subject + " · Score only"
    else:
        title = "Local affine alignment with traceback" if peers else "Bitfront · Alignment with traceback"
    if peers:
        details = [("+2 match   ·   −6 mismatch   ·   5 + 3k gap cost", MUTED),
                   (PLATFORMS[platform] if platform else "Baseline = previous Bitfront", INK if platform else MUTED),
                   ("Parasail = fastest of Striped, Scan, Diag", MUTED)]
    else:
        details = [("Match / mismatch / gap cost", MUTED)]
        details.extend((f"{name}   {cost}", color) for name, color, cost in MODELS.values())
    note = ""
    if metric == "speedup":
        note = "Baseline / final   ·   Initial / final for two-piece"
    elif panel != "rate":
        note = "Solid: final   ·   Dashed: baseline or two-piece initial"
    render(path, lines, PANELS[panel], metric, title, details, overlay=bool(platform), note=note)


def render(path, lines, axis, metric, title, details, *, overlay=False, note=""):
    xs = list(lines[0].points) if axis.scale == "category" else sorted(lines[0].points)
    if len(xs) < 2 or any(line.points.keys() != lines[0].points.keys() for line in lines):
        raise ValueError(f"Missing or unmatched samples for {path.name}")
    y, ticks, zeros = vertical(lines, metric)
    ends = [(y(line.points[xs[-1]]), line, value(line.points[xs[-1]], metric)) for line in lines]
    ends.sort(key=lambda end: end[0])
    left = max(452, max(TICK.getlength(value(v, metric, True)) for v in ticks) + 144)
    labels = max(NAME.getlength(line.name) + NUMBER.getlength(num) for _, line, num in ends)
    right = min(4456, WIDTH - MARGIN - 260 - labels)
    if axis.scale == "category":
        scale = {label: i for i, label in enumerate(xs)}.__getitem__
    else:
        scale = float if axis.scale == "linear" else math.log

    def x(v):
        return left + (scale(v) - scale(xs[0])) / (scale(xs[-1]) - scale(xs[0])) * (right - left)

    image = Image.new("RGB", (WIDTH, HEIGHT), BG)
    pen = ImageDraw.Draw(image)

    def text(a, b, s, face, color=MUTED, anchor="lm"):
        pen.text((a, b), s, font=face, fill=color, anchor=anchor)

    description = {"time": f"Median time per {axis.unit}   ·   Lower is faster", "heap": "Peak live heap   ·   Lower means less memory",
                   "speedup": "Above 1×: shorter runtime in the final version"}[metric]
    text(MARGIN, 174, title, TITLE, INK)
    text(WIDTH - MARGIN, 184, f"{axis.context}   ·   {description}", SUB, anchor="rm")
    gap = (WIDTH - 2 * MARGIN - sum(DETAIL.getlength(s) for s, _ in details)) / (len(details) - 1)
    pos = MARGIN
    for s, color in details:
        text(pos, 346, s, DETAIL, color)
        pos += DETAIL.getlength(s) + gap

    for v in ticks:
        parity = metric == "speedup" and v == 1
        pen.line((left, y(v), right, y(v)), "#818891" if parity else GRID, 6)
        text(left - 74, y(v), value(v, metric, True), TICK, INK if parity else MUTED, "rm")
    if axis.scale == "rate":
        xticks = [n * 10**i for i in range(1, 5) for n in (1, 2, 5)]
        labels = [(v, f"{v / 100:g}%") for v in xticks if xs[0] <= v <= xs[-1]]
    elif axis.scale == "linear":
        labels = [(v, f"{v:,}") for v in range(xs[0], xs[-1] + 1, 32)]
    elif axis.scale == "category":
        labels = [(v, v) for v in xs]
    else:
        labels = [(v, f"{v:,}") for v in xs]
    for v, label in labels:
        text(x(v), 2246, label, TICK, anchor="mm")
    text((left + right) / 2, 2430, axis.label, SUB, INK, "mm")
    if zeros and not note:
        note = "0 B shown separately below positive values"
    text(WIDTH - MARGIN, 2430, note, DETAIL, anchor="rm")

    for line in sorted(lines, key=lambda c: c.dashed if overlay else not c.dashed):
        points = [(x(v), y(line.points[v])) for v in xs]
        if line.dashed:
            for (a, b), (c, d) in zip(points, points[1:]):
                length = math.hypot(c - a, d - b)
                dx, dy = (c - a) / length, (d - b) / length
                for i in range(0, int(length), 58):
                    j = min(i + 34, length)
                    pen.line((a + dx * i, b + dy * i, a + dx * j, b + dy * j), line.color, 10)
        else:
            pen.line(points, line.color, 16, joint="curve")
        for a, b in points:
            r = (29 if a == right else 20) + (9 if line.dashed else 0)
            fill = (None if overlay else BG) if line.dashed else line.color
            pen.ellipse((a - r, b - r, a + r, b + r), fill, line.color, 8)

    for (end, line, num), row in zip(ends, label_rows(ends)):
        pen.line([(right, end), (right + 120, row), (right + 146, row)], line.color, 5)
        text(right + 184, row, line.name, NAME, line.color)
        text(WIDTH - MARGIN, row, num, NUMBER, anchor="rm")
    image.resize((WIDTH // 2, HEIGHT // 2), Image.Resampling.LANCZOS).save(path)


def main(source, directory, platform):
    data = load(source)
    directory.mkdir(parents=True, exist_ok=True)
    for task, suffix in (("score", "score"), ("align", "path")):
        if platform:
            lines = list(curves(data, "rate", task, "time", True, platform))
            draw(directory / f"local-affine-1kb-{suffix}.png", lines, "rate", task, "time", True, platform)
            continue
        for name, panel, metric in (
            ("affine-1kb", "rate", "time"), ("affine-heap", "rate", "heap"),
            ("models-1kb", "rate", "time"), ("models-heap", "rate", "heap"),
            ("length", "length", "time"), ("clip", "clip", "time"), ("speedup", "rate", "speedup"),
        ):
            peers = name.startswith("affine-")
            lines = list(curves(data, panel, task, metric, peers))
            draw(directory / f"local-{name}-{suffix}.png", lines, panel, task, metric, peers)


def combine(directory, output):
    """Tile the original, full-resolution panels without resampling."""
    width, height = WIDTH // 2, HEIGHT // 2
    gutter = 4
    image = Image.new("RGB", (2 * width + gutter, 2 * height + gutter), GRID)
    for col, platform in enumerate(("arm64", "avx512")):
        for row, task in enumerate(("path", "score")):
            path = directory / platform / f"local-affine-1kb-{task}.png"
            with Image.open(path) as panel:
                if panel.size != (width, height):
                    raise ValueError(f"Unexpected panel size for {path}: {panel.size}")
                image.paste(panel, (col * (width + gutter), row * (height + gutter)))
    image.save(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="CSV, or parent of the platform directories for --combine")
    parser.add_argument("output", type=Path, help="output directory, or a PNG path for --combine")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--platform", choices=PLATFORMS, help="render only the matched 1 kb affine comparisons")
    mode.add_argument("--combine", action="store_true", help="tile the four rendered platform panels")
    args = parser.parse_args()
    if args.combine:
        combine(args.source, args.output)
    else:
        main(args.source, args.output, args.platform)
