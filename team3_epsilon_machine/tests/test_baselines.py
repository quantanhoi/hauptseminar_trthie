"""Probability tests for the smoothed global and Markov-1 baselines."""

from __future__ import annotations

import pytest

from src.baselines import (
    fit_global,
    fit_markov1,
    markov_transition_counts,
    predict_markov1,
)

ALPHABET = ["large_cluster", "loose_four_cluster", "tetra_like"]


def test_fit_global_smooths_over_full_alphabet():
    distribution = fit_global([["tetra_like", "tetra_like"]], ALPHABET, alpha=0.5)

    assert set(distribution) == set(ALPHABET)
    assert distribution["tetra_like"] == pytest.approx(2.5 / 3.5)
    assert distribution["large_cluster"] == pytest.approx(0.5 / 3.5)
    assert distribution["loose_four_cluster"] == pytest.approx(0.5 / 3.5)
    assert sum(distribution.values()) == pytest.approx(1.0)


def test_fit_global_empty_data_is_uniform_not_unavailable():
    distribution = fit_global([], ALPHABET)

    assert distribution == pytest.approx({symbol: 1.0 / 3.0 for symbol in ALPHABET})


def test_markov_transition_counts_never_cross_run_boundaries():
    sequences = [
        ["large_cluster", "tetra_like"],
        ["tetra_like", "large_cluster"],
    ]

    counts = markov_transition_counts(sequences)

    assert counts["large_cluster"] == {"tetra_like": 1}
    assert counts["tetra_like"] == {"large_cluster": 1}
    # The two ends must not be joined into large_cluster -> tetra_like again.
    assert sum(counts["large_cluster"].values()) == 1


def test_single_symbol_runs_have_no_transitions():
    assert markov_transition_counts([["tetra_like"], ["large_cluster"]]) == {}


def test_fit_markov1_rows_are_smoothed_and_normalized():
    sequences = [["large_cluster", "large_cluster", "tetra_like"]]

    model = fit_markov1(sequences, ALPHABET, alpha=0.5)

    assert set(model) == {"large_cluster"}
    row = model["large_cluster"]
    assert set(row) == set(ALPHABET)
    assert row["large_cluster"] == pytest.approx(1.5 / 3.5)
    assert row["tetra_like"] == pytest.approx(1.5 / 3.5)
    assert row["loose_four_cluster"] == pytest.approx(0.5 / 3.5)
    assert sum(row.values()) == pytest.approx(1.0)


def test_fit_markov1_keeps_unsmoothed_counts_separate():
    sequences = [["large_cluster", "tetra_like"]]

    counts = markov_transition_counts(sequences)
    model = fit_markov1(sequences, ALPHABET, alpha=0.5)

    assert counts["large_cluster"]["tetra_like"] == 1
    assert model["large_cluster"]["tetra_like"] > 0.0


def test_predict_markov1_uses_seen_row_and_labels_source():
    model = fit_markov1([["large_cluster", "tetra_like"]], ALPHABET)

    distribution, source = predict_markov1(
        model, "large_cluster", fit_global([], ALPHABET)
    )

    assert source == "markov1"
    assert distribution == model["large_cluster"]


def test_predict_markov1_falls_back_to_smoothed_global_distribution():
    global_distribution = fit_global([["tetra_like"]], ALPHABET)

    distribution, source = predict_markov1(
        {}, "loose_four_cluster", global_distribution
    )

    assert source == "global"
    assert distribution == global_distribution
    assert sum(distribution.values()) == pytest.approx(1.0)


def test_predict_markov1_does_not_mutate_the_model():
    model = fit_markov1([["large_cluster", "tetra_like"]], ALPHABET)

    distribution, _ = predict_markov1(model, "large_cluster", {})
    distribution["tetra_like"] = 0.0

    assert model["large_cluster"]["tetra_like"] > 0.0


def test_fit_rejects_symbols_outside_the_fixed_alphabet():
    with pytest.raises(ValueError):
        fit_global([["unknown_symbol"]], ALPHABET)
    with pytest.raises(ValueError):
        fit_markov1([["large_cluster", "unknown_symbol"]], ALPHABET)


def test_fit_rejects_non_positive_alpha():
    with pytest.raises(ValueError):
        fit_global([["tetra_like"]], ALPHABET, alpha=0.0)
    with pytest.raises(ValueError):
        fit_markov1([["tetra_like"]], ALPHABET, alpha=-1.0)
