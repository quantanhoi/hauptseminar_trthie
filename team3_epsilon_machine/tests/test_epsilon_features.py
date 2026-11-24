"""Finite-history extraction, empirical future distributions, and TV distance."""

from __future__ import annotations

import pytest

from src.epsilon_features import (
    estimate_future_counts,
    estimate_future_distributions,
    extract_histories_and_futures,
    total_variation_distance,
)

ALPHABET = ["large_cluster", "loose_four_cluster", "tetra_like"]


def test_extract_pins_each_history_to_its_exact_future():
    pairs = extract_histories_and_futures(["A", "B", "A", "B"], 2, 1)

    assert pairs == [
        (("A", "B"), ("A",)),
        (("B", "A"), ("B",)),
    ]


def test_extract_drops_windows_crossing_the_leading_and_trailing_edges():
    pairs = extract_histories_and_futures(["A", "B", "C", "D"], 2, 2)

    # Leading history starts at index 0; trailing future would need a fifth
    # symbol, so only the middle window is eligible.
    assert pairs == [(("A", "B"), ("C", "D"))]


def test_h2_futures_are_ordered_and_h1_futures_stay_one_element():
    ordered = extract_histories_and_futures(["A", "B", "B", "A"], 1, 2)

    assert ordered == [
        (("A",), ("B", "B")),
        (("B",), ("B", "A")),
    ]

    one_step = extract_histories_and_futures(["A", "B"], 1, 1)
    assert one_step == [(("A",), ("B",))]
    assert all(isinstance(future, tuple) and len(future) == 1 for _, future in one_step)


def test_extract_returns_empty_for_sequences_shorter_than_the_window():
    assert extract_histories_and_futures([], 2, 1) == []
    assert extract_histories_and_futures(["A"], 2, 1) == []
    # Exactly one symbol is not enough for history 2 plus horizon 1.
    assert extract_histories_and_futures(["A", "B"], 2, 1) == []


@pytest.mark.parametrize("history_len,horizon", [(0, 1), (2, 0), (-1, 1), (2, -1)])
def test_extract_rejects_invalid_window_lengths(history_len, horizon):
    with pytest.raises(ValueError):
        extract_histories_and_futures(["A", "B", "A", "B"], history_len, horizon)


def test_counts_keep_all_histories_including_low_support_ones():
    sequences = [
        ["large_cluster", "large_cluster", "tetra_like"],
        ["large_cluster", "tetra_like"],
        ["tetra_like", "loose_four_cluster"],
    ]

    counts = estimate_future_counts(sequences, 1, 1)

    assert counts[("large_cluster",)] == {("large_cluster",): 1, ("tetra_like",): 2}
    assert counts[("tetra_like",)] == {("loose_four_cluster",): 1}
    # A terminal symbol is not a history; it must not appear with zero support.
    assert ("loose_four_cluster",) not in counts


def test_counts_never_join_independent_runs():
    counts = estimate_future_counts([["A", "B"], ["B", "A"]], 1, 1)

    assert counts[("A",)] == {("B",): 1}
    assert counts[("B",)] == {("A",): 1}
    # Concatenating the runs would invent a second B -> A transition.
    assert sum(counts[("B",)].values()) == 1


def test_counts_for_short_sequences_are_empty_not_an_error():
    assert estimate_future_counts([["A"], []], 2, 1) == {}


def test_distributions_retain_only_histories_with_minimum_support_and_normalize():
    counts = {
        ("A",): {("B",): 4, ("C",): 1},  # support 5
        ("B",): {("A",): 2},  # support 2, dropped at min_count=5
    }

    distributions = estimate_future_distributions(counts, min_count=5)

    assert set(distributions) == {("A",)}
    assert distributions[("A",)] == pytest.approx({("B",): 4 / 5, ("C",): 1 / 5})
    assert sum(distributions[("A",)].values()) == pytest.approx(1.0)


def test_distributions_min_count_is_inclusive():
    counts = {("A",): {("B",): 2, ("C",): 1}}

    assert ("A",) in estimate_future_distributions(counts, min_count=3)
    assert ("A",) not in estimate_future_distributions(counts, min_count=4)


def test_distributions_reject_non_positive_min_count():
    with pytest.raises(ValueError):
        estimate_future_distributions({}, min_count=0)


def test_tv_distance_is_zero_for_identical_distributions():
    distribution = {("A",): 0.25, ("B",): 0.75}

    assert total_variation_distance(distribution, dict(distribution)) == pytest.approx(0.0)


def test_tv_distance_is_symmetric_and_covers_the_key_union():
    p = {("A",): 0.5, ("B",): 0.5}
    q = {("A",): 0.5, ("C",): 0.5}

    # Union keys: A agrees, B and C contribute 0.5 + 0.5.
    assert total_variation_distance(p, q) == pytest.approx(0.5)
    assert total_variation_distance(q, p) == pytest.approx(0.5)


def test_tv_distance_for_disjoint_support_is_one():
    p = {("A",): 1.0}
    q = {("B",): 0.5, ("C",): 0.5}

    assert total_variation_distance(p, q) == pytest.approx(1.0)


def test_tv_distance_stays_inside_the_unit_range():
    p = {("A",): 0.7, ("B",): 0.2, ("C",): 0.1}
    q = {("A",): 0.1, ("B",): 0.2, ("C",): 0.7}

    distance = total_variation_distance(p, q)

    assert 0.0 <= distance <= 1.0
    assert distance == pytest.approx(0.6)


def test_tv_distance_of_empty_distributions_is_zero():
    assert total_variation_distance({}, {}) == pytest.approx(0.0)
