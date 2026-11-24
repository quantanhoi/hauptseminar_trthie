"""Common prediction scoring for every Team 3 model.

Log loss is reported in natural-log nats per prediction.  Accuracy ties are
broken deterministically by lexicographic predicted-symbol order: the caller
supplies no alphabet, so dictionary insertion order must never decide.
"""

from __future__ import annotations

import math
from collections import Counter


def prediction_metrics(
    samples: list[tuple[str, dict[str, float], str]],
) -> dict:
    """Score ``(actual, distribution, source)`` samples.

    Empty input is unavailable (``None``), never a measured zero.
    """
    n = len(samples)
    if n == 0:
        return {
            "n": 0,
            "accuracy": None,
            "log_loss": None,
            "source_counts": {},
            "fallback_count": 0,
        }

    correct = 0
    total_log_loss = 0.0
    sources: Counter = Counter()
    for actual, distribution, source in samples:
        predicted = max(sorted(distribution), key=distribution.__getitem__)
        correct += predicted == actual

        probability = distribution[actual]
        if probability <= 0.0:
            raise ValueError(
                f"predicted probability for actual symbol {actual!r} must be "
                "positive; smoothing should guarantee this"
            )
        total_log_loss -= math.log(probability)
        sources[source] += 1

    return {
        "n": n,
        "accuracy": correct / n,
        "log_loss": total_log_loss / n,
        "source_counts": dict(sources),
        "fallback_count": sources.get("global", 0),
    }


def fallback_rate(source_counts: dict, n: int, primary: str) -> float | None:
    """Fraction of predictions that fell back from the model's ``primary`` source.

    The Markov baseline's primary source is ``markov1``, so only ``global``
    counts as a fallback.  The context and ε predictors' primary sources are
    ``context`` and ``epsilon`` respectively, so both ``markov1`` and
    ``global`` count as fallbacks there.  ``source_counts`` keeps those two
    fallback sources separate.  Empty input is unavailable (``None``), never a
    measured zero.
    """
    if n == 0:
        return None
    fallbacks = sum(
        count for source, count in source_counts.items() if source != primary
    )
    return fallbacks / n


def split_self_change_metrics(
    sequence: list[str],
    predictions: list[tuple[int, dict[str, float], str]],
) -> dict:
    """Score predictions split by whether the target repeats the prior symbol.

    Each ``t`` is the predicted target index, so the actual is
    ``sequence[t]`` and ``sequence[t] == sequence[t - 1]`` marks self.
    """
    self_samples = []
    change_samples = []
    all_samples = []
    for t, distribution, source in predictions:
        if not 1 <= t < len(sequence):
            raise ValueError(
                f"target index {t} needs a previous symbol and must be in "
                f"[1, {len(sequence) - 1}]"
            )
        sample = (sequence[t], distribution, source)
        all_samples.append(sample)
        if sequence[t] == sequence[t - 1]:
            self_samples.append(sample)
        else:
            change_samples.append(sample)

    return {
        "all": prediction_metrics(all_samples),
        "self": prediction_metrics(self_samples),
        "change": prediction_metrics(change_samples),
    }
