"""Tie-aware rank statistics for paired measurements on cell barcodes."""

from math import ceil, fsum, isfinite, sqrt
from numbers import Real
from typing import Iterable, List, Optional, Tuple


def _numbers(values: Iterable[Real]) -> List[Real]:
    """Keep the original numeric precision when checking for ties."""
    try:
        items = list(values)
    except TypeError as exc:
        raise ValueError("Expected a sequence of measurements") from exc
    if any(not isinstance(v, Real) or not isfinite(v) for v in items):
        raise ValueError("Measurements must be finite real numbers")
    return items


def midranks(values: Iterable[Real]) -> List[float]:
    """Assign one-based average ranks, returning them in input order."""
    items = _numbers(values)
    order = sorted(range(len(items)), key=items.__getitem__)
    ranks = [0.0] * len(items)
    start = 0
    while start < len(order):
        stop = start + 1
        while stop < len(order) and items[order[stop]] == items[order[start]]:
            stop += 1
        rank = (start + 1 + stop) / 2
        for index in order[start:stop]:
            ranks[index] = rank
        start = stop
    return ranks


def spearman(x: Iterable[Real], y: Iterable[Real]) -> Optional[float]:
    """Return the Pearson correlation of midranks, or None for a constant axis."""
    a, b = midranks(x), midranks(y)
    if len(a) != len(b) or len(a) < 2:
        raise ValueError("Spearman correlation needs at least two paired values")
    center = (len(a) + 1) / 2
    xx = fsum((v - center) ** 2 for v in a)
    yy = fsum((v - center) ** 2 for v in b)
    if not xx or not yy:
        return None
    xy = fsum((u - center) * (v - center) for u, v in zip(a, b))
    return xy / sqrt(xx * yy)


def high_mask(values: Iterable[Real], fraction: Real) -> Tuple[List[bool], Real]:
    """Select the largest ceil(n * fraction) values and all ties at the cutoff."""
    if not isinstance(fraction, Real) or not isfinite(fraction) or not 0 < fraction < 1:
        raise ValueError("The upper fraction must lie strictly between zero and one")
    items = _numbers(values)
    if not items:
        raise ValueError("A cutoff needs at least one measurement")
    cutoff = sorted(items)[-ceil(len(items) * fraction)]
    return [v >= cutoff for v in items], cutoff


def auc(scores: Iterable[Real], labels: Iterable[bool]) -> Optional[float]:
    """Probability a positive outscores a negative, with half credit for ties.

    The rank-sum identity counts all pairs without enumerating them. With only
    one class present there are no such pairs, so the result is None.
    """
    ranks = midranks(scores)
    flags = list(labels)
    if not ranks or len(ranks) != len(flags) or any(v not in (0, 1) for v in flags):
        raise ValueError("Each score needs one binary label and at least one score is required")
    positives = sum(bool(v) for v in flags)
    negatives = len(flags) - positives
    if not positives or not negatives:
        return None
    total = fsum(rank for rank, positive in zip(ranks, flags) if positive)
    return (total - positives * (positives + 1) / 2) / (positives * negatives)
