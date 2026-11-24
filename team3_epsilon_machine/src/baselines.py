"""Smoothed global and first-order Markov baselines.

Every sequence is fitted independently: transitions never cross a run
boundary.  Predictions use additive smoothing over the full fixed alphabet,
while unsmoothed counts remain available for later plots.
"""

from __future__ import annotations

from collections import Counter


def _validate(alphabet: list[str], alpha: float) -> None:
    if not alphabet:
        raise ValueError("alphabet must not be empty")
    if len(set(alphabet)) != len(alphabet):
        raise ValueError("alphabet must not contain duplicate symbols")
    if alpha <= 0:
        raise ValueError("alpha must be positive")


def _check_symbols(sequences: list[list[str]], alphabet: list[str]) -> None:
    allowed = set(alphabet)
    for sequence in sequences:
        unknown = sorted(set(sequence) - allowed)
        if unknown:
            raise ValueError(
                f"sequence contains symbol(s) outside the fixed alphabet: {unknown}"
            )


def _smoothed(counts: Counter, alphabet: list[str], alpha: float) -> dict[str, float]:
    total = sum(counts.values())
    denominator = total + alpha * len(alphabet)
    return {
        symbol: (counts.get(symbol, 0) + alpha) / denominator
        for symbol in alphabet
    }


def fit_global(
    sequences: list[list[str]], alphabet: list[str], alpha: float = 0.5
) -> dict[str, float]:
    """Return the smoothed symbol distribution pooled over all sequences."""
    _validate(alphabet, alpha)
    _check_symbols(sequences, alphabet)

    counts: Counter = Counter()
    for sequence in sequences:
        counts.update(sequence)
    return _smoothed(counts, alphabet, alpha)


def markov_transition_counts(
    sequences: list[list[str]],
) -> dict[str, Counter]:
    """Count adjacent transitions within each independent sequence."""
    counts: dict[str, Counter] = {}
    for sequence in sequences:
        for current, following in zip(sequence, sequence[1:]):
            counts.setdefault(current, Counter())[following] += 1
    return counts


def fit_markov1(
    sequences: list[list[str]], alphabet: list[str], alpha: float = 0.5
) -> dict[str, dict[str, float]]:
    """Return smoothed next-symbol rows for every observed source symbol."""
    _validate(alphabet, alpha)
    _check_symbols(sequences, alphabet)

    model = {}
    for current, counts in markov_transition_counts(sequences).items():
        if sum(counts.values()) > 0:
            model[current] = _smoothed(counts, alphabet, alpha)
    return model


def predict_markov1(
    model: dict,
    current_symbol: str,
    global_distribution: dict,
) -> tuple[dict[str, float], str]:
    """Return the next-symbol distribution and its source label.

    Symbols without an observed outgoing transition fall back to the global
    distribution, which is already smoothed by ``fit_global``.
    """
    row = model.get(current_symbol)
    if row:
        return dict(row), "markov1"
    return dict(global_distribution), "global"
