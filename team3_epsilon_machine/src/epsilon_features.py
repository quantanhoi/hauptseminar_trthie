"""Finite histories, ordered futures, empirical distributions, and TV distance.

Every sequence is scanned independently, so no history or future ever spans a
run boundary.  Histories and futures are tuples because window order matters:
``("A", "B")`` differs from ``("B", "A")``.  Empirical counts keep every
observed history; :func:`estimate_future_distributions` is where the
``min_count`` support filter applies.
"""

from __future__ import annotations

from collections import Counter


def _validate_window(history_len: int, horizon: int) -> None:
    if history_len < 1:
        raise ValueError("history_len must be a positive integer")
    if horizon < 1:
        raise ValueError("horizon must be a positive integer")


def extract_histories_and_futures(
    sequence: list[str], history_len: int = 2, horizon: int = 1
) -> list[tuple[tuple[str, ...], tuple[str, ...]]]:
    """Return every eligible ``(history, future)`` window of one sequence.

    A window needs ``history_len`` symbols before and ``horizon`` symbols from
    index ``t`` onward.  Windows that would run past either edge are omitted,
    so a short sequence yields an empty list rather than an indexing error.
    """
    _validate_window(history_len, horizon)

    pairs = []
    for t in range(history_len, len(sequence) - horizon + 1):
        history = tuple(sequence[t - history_len : t])
        future = tuple(sequence[t : t + horizon])
        pairs.append((history, future))
    return pairs


def estimate_future_counts(
    sequences: list[list[str]], history_len: int, horizon: int
) -> dict[tuple, Counter]:
    """Count ordered futures per history across independent sequences."""
    counts: dict[tuple, Counter] = {}
    for sequence in sequences:
        for history, future in extract_histories_and_futures(
            sequence, history_len, horizon
        ):
            counts.setdefault(history, Counter())[future] += 1
    return counts


def estimate_future_distributions(
    counts: dict[tuple, Counter], min_count: int = 5
) -> dict[tuple, dict[tuple, float]]:
    """Normalize counts for histories whose total support is at least ``min_count``.

    Low-support histories are excluded rather than smoothed: grouping needs
    genuinely observed future distributions.  Counts themselves are untouched.
    """
    if min_count < 1:
        raise ValueError("min_count must be a positive integer")

    distributions = {}
    for history, future_counts in counts.items():
        support = sum(future_counts.values())
        if support < min_count:
            continue
        distributions[history] = {
            future: count / support for future, count in future_counts.items()
        }
    return distributions


def total_variation_distance(p: dict, q: dict) -> float:
    """Total variation distance over the union of the two distributions' keys.

    Missing keys contribute an implicit zero, so disjoint support gives 1.0.
    """
    keys = set(p) | set(q)
    return 0.5 * sum(abs(p.get(key, 0.0) - q.get(key, 0.0)) for key in keys)
