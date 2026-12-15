"""Fetch the Sassy2 workload, not the full GRCh38 assembly."""

import argparse
import hashlib
from pathlib import Path
import subprocess
import tempfile


BASE = "https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
FASTA = BASE + "?generation=1575676516681666"
INDEX = BASE + ".fai?generation=1575676516578189"
WINDOW = 1 << 20
SHA256 = "b5289464d3ed44caf74828899902d183538c0ce11a59cdca271204376180bcd1"


def fetch(url, *options):
    return subprocess.check_output([
        "curl", "--fail", "--silent", "--show-error", "--retry", "3", "--max-time", "60",
        "--max-filesize", str(2 * WINDOW), *options, url,
    ])


def windows():
    for i, row in enumerate(fetch(INDEX).splitlines()[:16], 1):
        name, _, offset, width, stride = row.split()
        if name != f"chr{i}".encode():
            raise ValueError(f"Expected chr{i} in GRCh38 index, found {name!r}")
        offset, width, stride = int(offset), int(width), int(stride)

        def position(bp):
            return offset + (bp // width) * stride + bp % width

        # The 10 Mb windows on chr13–15 are all N. Use the indexed runner's alternate sites.
        start = 40_000_000 if 13 <= i <= 15 else 10_000_000
        span = f"{position(start)}-{position(start + WINDOW - 1)}"
        bases = fetch(FASTA, "--range", span).replace(b"\n", b"").upper()
        if len(bases) != WINDOW:
            raise ValueError(f"Incomplete GRCh38 window for chr{i}")
        yield bases


def main(output):
    digest = hashlib.sha256()
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        path = Path(tmp) / "windows"
        with path.open("wb") as f:
            for bases in windows():
                digest.update(bases)
                f.write(bases)
        if digest.hexdigest() != SHA256:
            raise ValueError(f"GRCh38 windows failed SHA-256 verification: {digest.hexdigest()}")
        path.replace(output)
    print(f"GRCh38 windows SHA-256: {SHA256}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    main(parser.parse_args().output)
