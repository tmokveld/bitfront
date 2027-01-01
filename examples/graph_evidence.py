"""Compare strands and charged walks, then count paired winners on a fixed DAG."""

from pathlib import Path
from typing import assert_type

import bitfront as bf

fixtures = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "graph"
dag = bf.Dag.from_gfa((fixtures / "branch.gfa").read_bytes())
aligner = bf.GraphAligner(2, 5, 1)
view = aligner.evidence(dag, mode="infix", strand="both")
minus = view.score("GTCC")
assert_type(minus, bf.GraphScoreEvidence)
assert minus.winner and minus.winner.strand == "-"
assert (minus.strands.forward_score, minus.strands.reverse_score) == (4, 0)
assert minus.strands.margin == 4 and not minus.strands.tied

reads = ["GGAC", "GTCC", "ACT", "AAAA"]
bounded = aligner.evidence(dag, mode="infix", strand="both", max_score=0)
counts = bounded.support(filter="exclude_strand_ties")
counts.align_many(iter(reads))
assert (counts.totals.accepted, counts.totals.misses, counts.totals.excluded) == (2, 1, 1)
print(counts.totals.visits, "visits and", counts.totals.traversals, "traversals")

# Reuse placements with checked replay. Only the winner contributes.
canonical = bounded.support()
for query, row in zip(reads, bounded.alternatives_iter(reads, strand_evidence=True), strict=True):
    canonical.observe(query, row)
    if row.alternative:
        assert row.winner and row.strands and row.strands.tied and row.tied
        assert row.winner.walk != row.alternative.walk
        assert dag.replay(query, row.alternative).matches == 3
        print(query, row.winner.walk, row.alternative.walk)
assert canonical.totals.accepted == 3
