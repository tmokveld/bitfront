"""Run with an installed Bitfront wheel and Python 3.11 or newer."""
from collections import Counter

import bitfront as bf


def choose_walk(graph: bf.PoaGraph) -> list[int]:
    # max keeps the first read in a tie.
    return max(graph.paths(), key=len)


g = bf.PoaGraph.from_reads(["AC", "AGC", "AC"], bf.GraphAligner(2, 5, 1))
custom = g.consensus_from_walk(choose_walk(g))
assert custom.sequence == b"AGC"
assert custom.edge_support == [3, 1, 1, 3]
assert custom.total_support == 8
assert g.consensus().sequence == b"AC"

# Count linked alternatives at the two sites separated by a common XX.
a = bf.GraphAligner(2, 5, 1)
g = bf.PoaGraph.from_reads(["AXXC"] * 2 + ["AXXE"] * 2 + ["BXXD"] * 3, a)
paths = g.paths()
pairs = Counter((p[0], p[-1]) for p in paths)
linked = max(paths, key=lambda p: pairs[p[0], p[-1]])
assert g.consensus_from_walk(linked).sequence == b"BXXD"
assert g.consensus().sequence == b"AXXD"  # no read followed this walk

g = bf.PoaGraph.from_reads(["A", "A", "A", "BCD", "BCD"], a)
assert g.consensus(method="heaviest_path").sequence == b"BCD"
assert g.consensus(method="weighted", min_edge_support=3).sequence == b"A"
view = g.consensus_evidence()
by_callback = g.consensus_by(lambda src, dst, count: count * count, evidence=view)
scores = {(src, dst): n * n for src, dst, n in view.edges}
by_table = g.consensus_from_scores(scores, evidence=view)
assert by_callback.sequence == by_table.sequence == b"A"
assert by_callback.walk == by_table.walk
assert by_callback.edge_support == by_table.edge_support == [3, 3]
assert by_callback.total_support == by_table.total_support == 6

# An external bonus for one start changes the scores, never the counts.
start = g.paths()[-1][0]
scores[bf.Dag.SOURCE, start] += 3
chosen = g.consensus_from_scores(scores, evidence=view)
assert chosen.sequence == b"BCD"
assert chosen.edge_support == [2, 2, 2, 2]
assert chosen.total_support == 8
print("squared counts select", by_table.walk, "with bonus", chosen.walk)

# Estimate one common word and replay its supporting walk.
g = bf.PoaGraph.from_reads(["AAA", "AA", "AAAA"], a)
estimate = g.consensus(method="robust")
assert estimate.sequence == b"AAA"
assert estimate.edge_support == [1, 2, 3, 3]
assert estimate.total_support == 9
assert g.consensus_from_walk(estimate.walk).sequence == estimate.sequence

# A draft can use two bytes that the graph never connects.
reads = ["AA", "AB", "BC", "CC"]
word = bf.estimate_template(reads)
assert word == b"AC"
g = bf.PoaGraph.from_reads(reads, a)
assert bf.GraphAligner(1, 0, 1).score(word, g) == 1
supported = g.consensus(method="robust")
assert g.consensus_from_walk(supported.walk).sequence == supported.sequence == b"AA"

# Two conflicting singleton observations cannot identify a unique truth.
assert bf.estimate_template(["A", "B"]) == b"A"
assert bf.estimate_template(["B", "A"]) == b"B"

# Choose the graph order before selecting a walk. Row zero stays AAC.
reads = ["AAC", "ABCC", "CABC"]
a = bf.GraphAligner(2, 2, 1)
g = bf.PoaGraph.from_reads(reads, a, order="diverse")
c = g.consensus(method="robust")
assert g.consensus_from_walk(c.walk).sequence == c.sequence == b"ABC"
assert g.estimate_template() == bf.estimate_template(reads, aligner=a, order="diverse")
assert bytes(x for x in next(iter(g.msa())) if x is not None) == b"AAC"
g.add(a, "ABC")
assert len(g.paths()) == 4
