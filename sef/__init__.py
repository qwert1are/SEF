"""SEF: Structural Environment Fingerprint for protein functional site analysis."""

__version__ = "1.0.0"
__author__ = "SEF Team"

from .core import (
    compute_sef,
    get_native_sequence,
    compute_entropy,
    compute_max_prob,
    compute_viable_count,
    AA_ORDER,
    THREE_TO_ONE,
)

__all__ = [
    "compute_sef",
    "get_native_sequence",
    "compute_entropy",
    "compute_max_prob",
    "compute_viable_count",
    "AA_ORDER",
    "THREE_TO_ONE",
]
