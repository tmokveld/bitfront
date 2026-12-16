"""Adaptive pairwise alignment and approximate search on bytes or ASCII strings."""

from ._native import (
    AffineAligner,
    Alignment,
    AlignmentStats,
    Hit,
    LocalAligner,
    Location,
    Searcher,
    __version__,
    align,
    align_iter,
    align_many,
    distance,
    distance_iter,
    distance_many,
    local_align,
    local_align_iter,
    local_locate,
    local_score,
    local_score_iter,
    locate,
)

__all__ = [
    "AffineAligner", "Alignment", "AlignmentStats", "Hit", "LocalAligner",
    "Location", "Searcher", "__version__", "align", "align_iter", "align_many",
    "distance", "distance_iter", "distance_many", "local_align", "local_align_iter",
    "local_locate", "local_score", "local_score_iter", "locate",
]
