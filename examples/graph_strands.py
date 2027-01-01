"""Align original DNA reads and replay a reverse hit on a forward graph."""

from io import BytesIO
from typing import assert_type

import bitfront as bf

reference = bf.Dag.from_gfa("S\tleft\tGGA\nS\tc\tC\nL\tleft\t+\tc\t+\t0M\n")
aligner = bf.GraphAligner(2, 5, 1)
read = b"GTCC"
hit = aligner.align(read, reference, mode="infix", max_score=0, strand="both")
assert hit is not None
assert (hit.strand, hit.query, hit.oriented_slice(read)) == ("-", (0, 4), b"GGAC")
assert hit.cigar == "4="
output = BytesIO()
assert reference.write_gaf(output, "minus", read, hit)
assert output.getvalue() == b"minus\t4\t0\t4\t-\t>left>c\t4\t0\t4\t4\t4\t255\tcg:Z:4=\tNM:i:0\n"
print(output.getvalue().decode("ascii"), end="")

# A single ordered stream. Query i uses bounds[i], even on a reverse hit.
scores = aligner.score_iter(
    [read, b"AAAA", b"GGAC"], reference, strand="both", bounds=[0, 0, None]
)
assert [(s.strand, s.score) if s else None for s in scores] == [("-", 0), None, ("+", 0)]
assert_type(aligner.score(read, reference), int)
assert_type(aligner.score(read, reference, strand="reverse"), bf.GraphScore)

local = bf.GraphLocalAligner()
clipped = local.align("TTTGTCCA", reference, min_score=8, strand="both")
assert clipped is not None
assert (clipped.query, clipped.oriented_query) == ((3, 7), (1, 5))
assert clipped.oriented_slice("TTTGTCCA") == b"GGAC"
