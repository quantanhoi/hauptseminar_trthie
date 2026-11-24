"""Deterministic ε-grouping and context/ε next-symbol prediction.

Grouping compares the raw ordered-future distributions produced by
:mod:`src.epsilon_features`, so distances and plots keep empirical evidence.
Only the first future symbol is smoothed, and only at prediction time.
Task 2's Markov-1 and global fallbacks are already smoothed; they are returned
unchanged rather than smoothed a second time.

The greedy grouping rule below is deliberately not an equivalence relation:
a history is compared only with its group's representative, so two members can
share a group while their own TV distance exceeds the threshold.
"""

from __future__ import annotations

from collections import Counter

from .epsilon_features import total_variation_distance


def _validate_prediction_inputs(alphabet: list[str], alpha: float) -> None:
    if not alphabet:
        raise ValueError("alphabet must not be empty")
    if len(set(alphabet)) != len(alphabet):
        raise ValueError("alphabet must not contain duplicate symbols")
    if alpha <= 0:
        raise ValueError("alpha must be positive")


def merge_histories_by_distance(
    hist_to_dist: dict, hist_to_support: dict, threshold: float = 0.1
) -> list[list[tuple]]:
    """Group histories whose raw ordered futures are within ``threshold``.

    Histories are visited by descending support, with lexicographic history as
    the tie-break, so the first member of each group is its representative.
    A history joins the first group whose representative has ``TV < threshold``;
    otherwise it starts a new group.  Because only the representative is
    tested, this greedy rule is not transitive and does not guarantee that
    every within-group pair is below the threshold.
    """
    missing = set(hist_to_dist) - set(hist_to_support)
    if missing:
        raise ValueError(
            f"histories without support are unavailable: {sorted(missing)}"
        )

    groups: list[list[tuple]] = []
    order = sorted(
        hist_to_dist, key=lambda history: (-hist_to_support[history], history)
    )
    for history in order:
        distribution = hist_to_dist[history]
        for group in groups:
            representative = hist_to_dist[group[0]]
            if total_variation_distance(distribution, representative) < threshold:
                group.append(history)
                break
        else:
            groups.append([history])
    return groups


def build_state_mapping(groups: list[list[tuple]]) -> dict[tuple, str]:
    """Name groups ``E0``, ``E1``, … in list order and map every member.

    Histories excluded from grouping (for example by ``min_count``) are simply
    absent: prediction must fall back rather than invent a class.
    """
    return {
        history: f"E{index}"
        for index, group in enumerate(groups)
        for history in group
    }


def aggregate_group_supports(
    groups: list[list[tuple]], hist_to_counts: dict
) -> dict[str, int]:
    """Sum member-history counts into one support per named group.

    This is the support that ``next_symbol_distribution`` expects for an
    aggregated class; groups without counts stay unavailable.
    """
    supports = {}
    for index, group in enumerate(groups):
        support = sum(
            sum(hist_to_counts.get(history, {}).values()) for history in group
        )
        if support:
            supports[f"E{index}"] = support
    return supports


def aggregate_group_distributions(
    groups: list[list[tuple]], hist_to_counts: dict
) -> dict[str, dict[tuple, float]]:
    """Aggregate each group's raw future counts, then normalize.

    Counts are summed across member histories, so a high-support history
    dominates its class instead of every member counting equally.  A group
    with no counts is omitted rather than given a fabricated distribution.
    """
    aggregated = {}
    for index, group in enumerate(groups):
        totals: Counter = Counter()
        for history in group:
            totals.update(hist_to_counts.get(history, {}))
        support = sum(totals.values())
        if support:
            aggregated[f"E{index}"] = {
                future: count / support for future, count in totals.items()
            }
    return aggregated


def next_symbol_distribution(
    future_distribution: dict[tuple, float],
    support: int,
    alphabet: list[str],
    alpha: float = 0.5,
) -> dict[str, float]:
    """Marginalize the first future symbol, then smooth over the alphabet.

    ``(support * marginal + alpha) / (support + alpha * len(alphabet))`` is the
    additive-pseudo-count estimate over the full fixed alphabet, so every
    symbol stays positive even when it was never observed as a future.
    """
    _validate_prediction_inputs(alphabet, alpha)
    if support < 0:
        raise ValueError("support must be non-negative")

    marginal = dict.fromkeys(alphabet, 0.0)
    for future, probability in future_distribution.items():
        if not future:
            raise ValueError("future tuples must contain at least one symbol")
        symbol = future[0]
        if symbol not in marginal:
            raise ValueError(f"future symbol {symbol!r} is outside the alphabet")
        marginal[symbol] += probability

    denominator = support + alpha * len(alphabet)
    return {
        symbol: (support * marginal[symbol] + alpha) / denominator
        for symbol in alphabet
    }


def _fallback(
    history: tuple, markov: dict, global_distribution: dict
) -> tuple[dict[str, float], str]:
    """Return the already-smoothed Markov-1 row or the global distribution."""
    row = markov.get(history[-1]) if history else None
    if row:
        return dict(row), "markov1"
    return dict(global_distribution), "global"


def predict_context(
    history: tuple,
    distributions: dict,
    supports: dict,
    markov: dict,
    global_distribution: dict,
    alphabet: list[str],
    alpha: float = 0.5,
) -> tuple[dict[str, float], str]:
    """Predict from the exact history, else Markov-1, else global.

    A history is only observed when both its raw ordered-future distribution
    and its support are available.  Missing evidence triggers the documented
    fallback chain instead of a measured zero.
    """
    _validate_prediction_inputs(alphabet, alpha)
    if history in distributions and history in supports:
        return (
            next_symbol_distribution(
                distributions[history], supports[history], alphabet, alpha
            ),
            "context",
        )
    return _fallback(history, markov, global_distribution)


def predict_epsilon(
    history: tuple,
    mapping: dict,
    class_distributions: dict,
    class_supports: dict,
    markov: dict,
    global_distribution: dict,
    alphabet: list[str],
    alpha: float = 0.5,
) -> tuple[dict[str, float], str]:
    """Predict from the history's ε class, else Markov-1, else global.

    Unmapped histories stay unmapped; a mapped history also needs its
    aggregated class distribution from :func:`aggregate_group_distributions`
    and its summed class support from :func:`aggregate_group_supports`.
    Otherwise the fallback chain applies and no ``E`` label is fabricated.
    """
    _validate_prediction_inputs(alphabet, alpha)
    state = mapping.get(history)
    if (
        state is not None
        and state in class_distributions
        and state in class_supports
    ):
        return (
            next_symbol_distribution(
                class_distributions[state], class_supports[state], alphabet, alpha
            ),
            "epsilon",
        )
    return _fallback(history, markov, global_distribution)
