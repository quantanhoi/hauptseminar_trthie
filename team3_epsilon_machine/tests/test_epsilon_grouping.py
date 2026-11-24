"""Deterministic ε-grouping, count aggregation, and context/ε prediction.

Distances and groups use the raw ordered-future distributions from Task 3.
Only the first-symbol marginal is smoothed, and only at prediction time;
Task 2's Markov-1 and global fallbacks are already smoothed.
"""

from __future__ import annotations

import math

import pytest

from src.epsilon_features import total_variation_distance
from src.epsilon_grouping import (
    aggregate_group_distributions,
    aggregate_group_supports,
    build_state_mapping,
    merge_histories_by_distance,
    next_symbol_distribution,
    predict_context,
    predict_epsilon,
)
from src.evaluation import prediction_metrics

ALPHABET = ["A", "B"]


def _assert_full_alphabet_distribution(distribution, alphabet=ALPHABET):
    assert set(distribution) == set(alphabet)
    assert all(probability > 0.0 for probability in distribution.values())
    assert sum(distribution.values()) == pytest.approx(1.0)


def test_grouping_uses_support_order_and_representative_threshold():
    aa, ab, ba, bb = ("A", "A"), ("A", "B"), ("B", "A"), ("B", "B")
    distributions = {
        aa: {("A", "A"): 1.0},
        ab: {("A", "A"): 0.95, ("B", "B"): 0.05},  # TV 0.05 from aa
        ba: {("B", "B"): 1.0},  # TV 1.0 from aa
        bb: {("B", "B"): 0.97, ("A", "A"): 0.03},  # TV 0.03 from ba
    }
    supports = {aa: 10, ab: 8, ba: 6, bb: 6}

    groups = merge_histories_by_distance(distributions, supports, threshold=0.1)

    assert groups == [[aa, ab], [ba, bb]]
    assert build_state_mapping(groups) == {
        aa: "E0",
        ab: "E0",
        ba: "E1",
        bb: "E1",
    }


def test_grouping_is_independent_of_input_dictionary_order():
    aa, ab, ba, bb = ("A", "A"), ("A", "B"), ("B", "A"), ("B", "B")
    distributions = {
        aa: {("A", "A"): 1.0},
        ab: {("A", "A"): 0.95, ("B", "B"): 0.05},
        ba: {("B", "B"): 1.0},
        bb: {("B", "B"): 0.97, ("A", "A"): 0.03},
    }
    supports = {aa: 10, ab: 8, ba: 6, bb: 6}

    forward = merge_histories_by_distance(distributions, supports)
    backward = merge_histories_by_distance(
        dict(reversed(list(distributions.items()))),
        dict(reversed(list(supports.items()))),
    )

    assert forward == backward
    assert build_state_mapping(forward) == build_state_mapping(backward)


def test_grouping_rejects_histories_whose_support_is_unavailable():
    with pytest.raises(ValueError):
        merge_histories_by_distance({("A", "A"): {("A", "A"): 1.0}}, {})


def test_equal_support_representatives_break_ties_lexicographically():
    ab, ba = ("A", "B"), ("B", "A")
    distributions = {ba: {("B", "B"): 1.0}, ab: {("A", "A"): 1.0}}
    supports = {ba: 5, ab: 5}

    groups = merge_histories_by_distance(distributions, supports)

    assert groups == [[ab], [ba]]
    assert build_state_mapping(groups) == {ab: "E0", ba: "E1"}


def test_greedy_grouping_is_not_transitive_but_only_compares_representatives():
    representative = ("A", "A")
    left, right = ("B", "A"), ("B", "B")
    distributions = {
        representative: {("A", "A"): 0.5, ("B", "B"): 0.5},
        left: {("A", "A"): 0.58, ("B", "B"): 0.42},  # TV 0.08 from representative
        right: {("A", "A"): 0.42, ("B", "B"): 0.58},  # TV 0.08 from representative
    }
    supports = {representative: 10, left: 5, right: 5}

    groups = merge_histories_by_distance(distributions, supports, threshold=0.1)

    # Both members are close to the representative even though they are 0.16
    # apart from each other; that is the documented non-transitive behaviour.
    assert groups == [[representative, left, right]]
    assert (
        total_variation_distance(distributions[left], distributions[right]) > 0.1
    )


def test_group_futures_aggregate_raw_counts_instead_of_averaging_members():
    member_a, member_b = ("A", "A"), ("A", "B")
    counts = {
        member_a: {("A", "A"): 3, ("B", "B"): 1},  # member support 4
        member_b: {("A", "A"): 9},  # member support 9
    }

    aggregated = aggregate_group_distributions([[member_a, member_b]], counts)

    assert set(aggregated) == {"E0"}
    assert aggregated["E0"] == pytest.approx(
        {("A", "A"): 12 / 13, ("B", "B"): 1 / 13}
    )
    # The unweighted mean of the two member distributions would be 0.875.
    assert aggregated["E0"][("A", "A")] != pytest.approx(0.875)


def test_class_support_is_summed_over_member_histories():
    member_a, member_b = ("A", "A"), ("A", "B")
    counts = {
        member_a: {("A", "A"): 3, ("B", "B"): 1},
        member_b: {("A", "A"): 9},
    }
    groups = [[member_a, member_b]]

    supports = aggregate_group_supports(groups, counts)

    assert supports == {"E0": 13}

    distribution, source = predict_epsilon(
        member_a,
        build_state_mapping(groups),
        aggregate_group_distributions(groups, counts),
        supports,
        {},
        {"A": 0.5, "B": 0.5},
        ALPHABET,
    )
    assert source == "epsilon"
    # (13 * 12/13 + 0.5) / 14 and (13 * 1/13 + 0.5) / 14.
    assert distribution == pytest.approx({"A": 25 / 28, "B": 3 / 28})


def test_empty_groups_yield_no_mapping_and_no_fabricated_class():
    groups = merge_histories_by_distance({}, {})

    assert groups == []
    assert build_state_mapping(groups) == {}
    assert aggregate_group_supports(groups, {}) == {}
    assert aggregate_group_distributions(groups, {}) == {}

    markov = {"B": {"A": 0.9, "B": 0.1}}
    global_distribution = {"A": 0.6, "B": 0.4}
    distribution, source = predict_epsilon(
        ("A", "B"),
        build_state_mapping(groups),
        {},
        {},
        markov,
        global_distribution,
        ALPHABET,
    )

    assert "E0" not in build_state_mapping(groups)
    assert source == "markov1"
    assert distribution == markov["B"]


def test_next_symbol_distribution_marginalizes_and_smooths_the_brief_example():
    distribution = next_symbol_distribution(
        {("A", "B"): 1.0}, support=2, alphabet=["A", "B"], alpha=0.5
    )

    assert distribution == pytest.approx({"A": 5 / 6, "B": 1 / 6})
    _assert_full_alphabet_distribution(distribution)


def test_next_symbol_distribution_marginalizes_ordered_futures():
    distribution = next_symbol_distribution(
        {("A", "A"): 0.5, ("A", "B"): 0.25, ("B", "A"): 0.25},
        support=4,
        alphabet=ALPHABET,
        alpha=0.5,
    )

    # Marginal A = 0.75, B = 0.25; (4 * 0.75 + 0.5) / 5 and (4 * 0.25 + 0.5) / 5.
    assert distribution == pytest.approx({"A": 0.7, "B": 0.3})
    _assert_full_alphabet_distribution(distribution)


def test_next_symbol_distribution_covers_an_unseen_alphabet_symbol():
    distribution = next_symbol_distribution(
        {("A", "B"): 1.0}, support=2, alphabet=["A", "B", "C"], alpha=0.5
    )

    assert distribution == pytest.approx({"A": 5 / 7, "B": 1 / 7, "C": 1 / 7})
    _assert_full_alphabet_distribution(distribution, ["A", "B", "C"])


def test_next_symbol_distribution_rejects_invalid_alphabet_or_support():
    with pytest.raises(ValueError):
        next_symbol_distribution({("A", "B"): 1.0}, 2, [], alpha=0.5)
    with pytest.raises(ValueError):
        next_symbol_distribution({("A", "B"): 1.0}, 2, ALPHABET, alpha=0.0)
    with pytest.raises(ValueError):
        next_symbol_distribution({("A", "B"): 1.0}, -1, ALPHABET)
    with pytest.raises(ValueError):
        next_symbol_distribution({("C", "C"): 1.0}, 2, ALPHABET)


def test_context_hit_returns_smoothed_first_symbol_marginal():
    history = ("A", "B")
    distribution, source = predict_context(
        history,
        {history: {("A", "B"): 1.0}},
        {history: 2},
        markov={"B": {"A": 0.9, "B": 0.1}},
        global_distribution={"A": 0.6, "B": 0.4},
        alphabet=ALPHABET,
        alpha=0.5,
    )

    assert source == "context"
    assert distribution == pytest.approx({"A": 5 / 6, "B": 1 / 6})
    _assert_full_alphabet_distribution(distribution)


def test_context_miss_uses_the_already_smoothed_markov_row_unchanged():
    markov = {"A": {"A": 0.9, "B": 0.1}}

    distribution, source = predict_context(
        ("B", "A"),
        {},
        {},
        markov,
        {"A": 0.6, "B": 0.4},
        ALPHABET,
    )

    assert source == "markov1"
    # Re-smoothing this row as if it were counts would shrink A to 0.7.
    assert distribution == {"A": 0.9, "B": 0.1}


def test_context_falls_back_to_already_smoothed_global_when_history_is_unseen():
    global_distribution = {"A": 0.6, "B": 0.4}

    distribution, source = predict_context(
        ("C", "C"), {}, {}, {}, global_distribution, ALPHABET
    )

    assert source == "global"
    assert distribution == global_distribution


def test_context_without_support_is_unavailable_and_uses_the_fallback():
    history = ("A", "B")

    distribution, source = predict_context(
        history,
        {history: {("A", "B"): 1.0}},
        {},
        {},
        {"A": 0.6, "B": 0.4},
        ALPHABET,
    )

    assert source == "global"
    assert distribution == {"A": 0.6, "B": 0.4}


def test_epsilon_hit_uses_the_aggregated_class_distribution_and_support():
    history = ("A", "B")
    mapping = {history: "E0"}

    distribution, source = predict_epsilon(
        history,
        mapping,
        {"E0": {("A", "B"): 1.0}},
        {"E0": 2},
        markov={"B": {"A": 0.9, "B": 0.1}},
        global_distribution={"A": 0.6, "B": 0.4},
        alphabet=ALPHABET,
        alpha=0.5,
    )

    assert source == "epsilon"
    assert distribution == pytest.approx({"A": 5 / 6, "B": 1 / 6})
    _assert_full_alphabet_distribution(distribution)


def test_unmapped_low_support_history_uses_markov_or_global_fallback():
    high_support_history = ("A", "A")
    low_support_history = ("B", "B")
    mapping = build_state_mapping([[high_support_history]])
    markov = {"B": {"A": 0.9, "B": 0.1}}
    global_distribution = {"A": 0.6, "B": 0.4}

    assert low_support_history not in mapping

    distribution, source = predict_epsilon(
        low_support_history,
        mapping,
        {"E0": {("A", "A"): 1.0}},
        {"E0": 10},
        markov,
        global_distribution,
        ALPHABET,
    )
    assert source == "markov1"
    assert distribution == {"A": 0.9, "B": 0.1}

    distribution, source = predict_epsilon(
        low_support_history,
        mapping,
        {"E0": {("A", "A"): 1.0}},
        {"E0": 10},
        {},
        global_distribution,
        ALPHABET,
    )
    assert source == "global"
    assert distribution == global_distribution


def test_mapped_history_without_class_evidence_uses_the_fallback():
    history = ("A", "B")
    mapping = {history: "E0"}

    distribution, source = predict_epsilon(
        history,
        mapping,
        {},
        {},
        {},
        {"A": 0.6, "B": 0.4},
        ALPHABET,
    )

    assert source == "global"
    assert distribution == {"A": 0.6, "B": 0.4}


def test_seen_history_with_unseen_held_out_symbol_has_finite_log_loss():
    history = ("A", "B")

    distribution, source = predict_context(
        history,
        {history: {("A", "B"): 1.0}},
        {history: 2},
        {},
        {"A": 0.6, "B": 0.4},
        ALPHABET,
        alpha=0.5,
    )
    metrics = prediction_metrics([("B", distribution, source)])

    assert source == "context"
    assert metrics["log_loss"] == pytest.approx(-math.log(1 / 6))
    assert math.isfinite(metrics["log_loss"])
    assert metrics["accuracy"] == 0.0
