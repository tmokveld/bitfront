"""Adaptive pairwise alignment and approximate search on bytes or ASCII strings."""

from ._native import (
    AffineAligner,
    Alignment,
    Hit,
    LocalAligner,
    Location,
    Searcher,
    __version__,
    align,
    align_many,
    distance,
    distance_many,
    local_align,
    local_locate,
    local_score,
    locate,
)

__all__ = [
    "AffineAligner", "Alignment", "Hit", "LocalAligner", "Location", "Searcher",
    "__version__", "align", "align_many", "distance", "distance_many",
    "local_align", "local_locate", "local_score", "locate",
]
