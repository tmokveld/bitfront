"""Align pairs and graphs or search byte sequences and ASCII strings."""

from ._native import (
    AffineAligner,
    Alignment,
    AlignmentStats,
    Consensus,
    ConsensusEvidence,
    Dag,
    DagBuilder,
    DagSegment,
    GraphAligner,
    GraphAlignment,
    GraphFormatError,
    GraphLocalAligner,
    GraphScore,
    GraphEvidence,
    GraphStrandEvidence,
    GraphScoreEvidence,
    GraphAlignmentEvidence,
    GraphWalkResult,
    GraphSupport,
    GraphSupportTotals,
    Hit,
    LocalAligner,
    Location,
    PoaAddition,
    PoaGraph,
    PoaNode,
    Searcher,
    __version__,
    align,
    align_iter,
    align_many,
    distance,
    distance_iter,
    distance_many,
    estimate_template,
    local_align,
    local_align_iter,
    local_locate,
    local_score,
    local_score_iter,
    locate,
)

__all__ = [
    "AffineAligner", "Alignment", "AlignmentStats", "Consensus", "ConsensusEvidence", "Dag", "DagBuilder",
    "DagSegment", "GraphAligner", "GraphAlignment", "GraphFormatError", "GraphLocalAligner", "GraphScore",
    "GraphEvidence", "GraphStrandEvidence", "GraphScoreEvidence", "GraphAlignmentEvidence",
    "GraphWalkResult", "GraphSupport", "GraphSupportTotals", "Hit", "LocalAligner", "Location",
    "PoaAddition", "PoaGraph", "PoaNode", "Searcher", "__version__", "align", "align_iter", "align_many",
    "distance", "distance_iter", "distance_many", "estimate_template", "local_align", "local_align_iter",
    "local_locate", "local_score", "local_score_iter", "locate",
]


def _use_v3() -> None:
    # x86-64 wheels carry a second build of the same module for AVX2.
    import os
    from importlib import import_module

    from . import _native

    if os.environ.get("BITFRONT_BASELINE") or not _native._runs_v3():
        return
    try:
        fast = import_module("bitfront._v3._native")
    except ModuleNotFoundError:
        return
    globals().update({name: getattr(fast, name) for name in __all__})


_use_v3()
del _use_v3
