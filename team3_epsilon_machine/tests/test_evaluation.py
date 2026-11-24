"""Prediction-metric tests shared by every Team 3 model comparison."""

from __future__ import annotations

import math

import pytest

from src.baselines import fit_global, fit_markov1, predict_markov1
from src.evaluation import prediction_metrics, split_self_change_metrics

ALPHABET = ["large_cluster", "loose_four_cluster", "tetra_like"]


def test_prediction_metrics_accuracy_and_natural_log_loss():
    samples = [
        ("tetra_like", {"tetra_like": 0.8, "large_cluster": 0.2}, "markov1"),
        ("large_cluster", {"tetra_like": 0.25, "large_cluster": 0.75}, "markov1"),
    ]

    metrics = prediction_metrics(samples)

    assert metrics["n"] == 2
    assert metrics["accuracy"] == pytest.approx(1.0)
    assert metrics["log_loss"] == pytest.approx(
        (-math.log(0.8) - math.log(0.75)) / 2.0
    )
    assert metrics["source_counts"] == {"markov1": 2}
    assert metrics["fallback_count"] == 0


def test_accuracy_ties_break_by_lexicographic_symbol_not_dict_order():
    # Insertion order would pick "z_winner"; lexicographic order picks "a_winner".
    distribution = {"z_winner": 0.5, "a_winner": 0.5}

    metrics = prediction_metrics([("a_winner", distribution, "markov1")])

    assert metrics["accuracy"] == pytest.approx(1.0)
    assert metrics["n"] == 1


def test_prediction_metrics_marks_empty_input_unavailable():
    metrics = prediction_metrics([])

    assert metrics["n"] == 0
    assert metrics["accuracy"] is None
    assert metrics["log_loss"] is None
    assert metrics["source_counts"] == {}
    assert metrics["fallback_count"] == 0


def test_prediction_metrics_counts_global_fallbacks():
    global_distribution = fit_global([["tetra_like"]], ALPHABET)
    distribution, source = predict_markov1(
        {}, "large_cluster", global_distribution
    )

    metrics = prediction_metrics([("tetra_like", distribution, source)])

    assert metrics["source_counts"] == {"global": 1}
    assert metrics["fallback_count"] == 1


def test_split_self_change_metrics_uses_separate_denominators():
    sequence = ["large_cluster", "large_cluster", "tetra_like", "tetra_like"]
    confident = {
        "large_cluster": 0.8,
        "loose_four_cluster": 0.1,
        "tetra_like": 0.1,
    }
    confident_tetra = {
        "large_cluster": 0.1,
        "loose_four_cluster": 0.1,
        "tetra_like": 0.8,
    }
    predictions = [
        (1, confident, "markov1"),  # self: actual large_cluster
        (2, confident, "markov1"),  # change: actual tetra_like
        (3, confident_tetra, "global"),  # self: actual tetra_like
    ]

    metrics = split_self_change_metrics(sequence, predictions)

    assert metrics["all"]["n"] == 3
    assert metrics["self"]["n"] == 2
    assert metrics["change"]["n"] == 1
    assert metrics["self"]["accuracy"] == pytest.approx(1.0)
    assert metrics["change"]["accuracy"] == pytest.approx(0.0)
    assert metrics["all"]["source_counts"] == {"markov1": 2, "global": 1}


def test_constant_sequence_change_metrics_are_unavailable():
    sequence = ["tetra_like"] * 4
    predictions = [
        (index, {"tetra_like": 1.0}, "markov1") for index in (1, 2, 3)
    ]

    metrics = split_self_change_metrics(sequence, predictions)

    assert metrics["self"]["n"] == 3
    assert metrics["self"]["accuracy"] == pytest.approx(1.0)
    assert metrics["change"]["n"] == 0
    assert metrics["change"]["accuracy"] is None
    assert metrics["change"]["log_loss"] is None


def test_constant_sequence_has_a_valid_persistent_markov_baseline():
    model = fit_markov1([["tetra_like"] * 5], ALPHABET)
    distribution, source = predict_markov1(
        model, "tetra_like", fit_global([], ALPHABET)
    )

    assert source == "markov1"
    # Additive smoothing keeps 1.0 off the table; the mode is still persistence.
    assert max(distribution, key=distribution.__getitem__) == "tetra_like"
    assert distribution["tetra_like"] == pytest.approx(4.5 / 5.5)


def test_split_rejects_target_index_without_a_previous_symbol():
    with pytest.raises(ValueError):
        split_self_change_metrics(["tetra_like"], [(0, {"tetra_like": 1.0}, "global")])


def test_prediction_metrics_rejects_non_positive_probability_for_actual():
    with pytest.raises(ValueError):
        prediction_metrics([("tetra_like", {"tetra_like": 0.0}, "global")])
