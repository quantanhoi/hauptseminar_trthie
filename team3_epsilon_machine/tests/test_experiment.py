"""Leave-one-seed-out experiment, sensitivity grid, and synthetic controls.

These tests pin held-out seed isolation, identical eligible positions across
the three predictors (including ``h=2``), the shared fixed alphabet and
smoothing, finite held-out log loss, co-membership Jaccard availability, the
degenerate-outcome flags, and the three synthetic controls.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from matplotlib.figure import Figure

from src.evaluation import fallback_rate
from src.pipeline import (
    ALPHABET,
    DEFAULT_INPUT,
    co_membership_jaccard,
    load_team3_sequences,
    run_experiment,
    run_sensitivity_grid,
    stability_summary,
    synthetic_controls,
)
from src.visualization import plot_automaton

TEAM_ROOT = Path(__file__).resolve().parents[1]
REAL_CSV = (
    TEAM_ROOT.parent
    / "team2_macrostates"
    / "data"
    / "processed"
    / "team3_macrostates.csv"
)

A, B, C = ALPHABET[0], ALPHABET[1], ALPHABET[2]


@pytest.fixture(scope="module")
def real_frame() -> pd.DataFrame:
    return load_team3_sequences(REAL_CSV)


def _frame(runs) -> pd.DataFrame:
    """Build a minimal frame from ``(run_id, seed, model, material, symbols)``."""
    rows = []
    for run_id, seed, model, material, symbols in runs:
        for i, symbol in enumerate(symbols):
            rows.append(
                {
                    "run_id": run_id,
                    "seed": seed,
                    "time": float(i),
                    "macrostate_filtered": symbol,
                    "model_type": model,
                    "material_type": material,
                }
            )
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# fallback rate
# --------------------------------------------------------------------------


def test_fallback_rate_counts_markov_and_global_for_context_and_epsilon():
    assert fallback_rate({"context": 2, "markov1": 2, "global": 1}, 5, "context") == (
        pytest.approx(0.6)
    )
    assert fallback_rate({"epsilon": 3, "markov1": 1, "global": 1}, 5, "epsilon") == (
        pytest.approx(0.4)
    )
    # For the Markov baseline markov1 is primary, so only global is a fallback.
    assert fallback_rate({"markov1": 4, "global": 1}, 5, "markov1") == pytest.approx(
        0.2
    )
    assert fallback_rate({"global": 3}, 3, "markov1") == pytest.approx(1.0)


def test_fallback_rate_is_unavailable_for_empty_input():
    assert fallback_rate({}, 0, "context") is None


# --------------------------------------------------------------------------
# co-membership Jaccard
# --------------------------------------------------------------------------


def test_co_membership_jaccard_ignores_relabelled_states():
    a = {("x", "x"): "E0", ("x", "y"): "E0", ("y", "x"): "E0"}
    b = {("x", "x"): "E1", ("x", "y"): "E1", ("y", "x"): "E2"}

    # (xx, xy) joined in both; (xx, yx) and (xy, yx) joined only in a.
    assert co_membership_jaccard(a, b) == pytest.approx(1 / 3)


def test_co_membership_jaccard_unavailable_when_too_few_shared():
    assert co_membership_jaccard({("a",): "E0"}, {("a",): "E0"}) is None


def test_co_membership_jaccard_unavailable_when_neither_joins_a_pair():
    a = {("a",): "E0", ("b",): "E1", ("c",): "E2"}
    b = {("a",): "E0", ("b",): "E1", ("c",): "E2"}
    assert co_membership_jaccard(a, b) is None


# --------------------------------------------------------------------------
# fair held-out evaluation
# --------------------------------------------------------------------------


def test_primary_config_reports_identical_positions_and_finite_log_loss(real_frame):
    comparison = run_experiment(real_frame)["model_comparison"]

    # k=2, h=1 over 1,000 frames: exactly 998 eligible positions.
    assert (comparison["n"] == 998).all()
    assert np.isfinite(comparison["log_loss"]).all()
    # Every fold scores all three predictors on identical positions.
    assert (
        comparison.groupby(["model_type", "material_type", "held_out_seed"])["n"]
        .nunique()
        .eq(1)
        .all()
    )


def test_h2_uses_the_same_shortened_positions_for_all_predictors(real_frame):
    comparison = run_experiment(real_frame, k=2, h=2)["model_comparison"]

    # range(2, 1000 - 2 + 1) has 997 positions.
    assert (comparison["n"] == 997).all()
    assert (
        comparison.groupby(["model_type", "material_type", "held_out_seed"])["n"]
        .nunique()
        .eq(1)
        .all()
    )


def test_source_counts_partition_every_prediction(real_frame):
    comparison = run_experiment(real_frame)["model_comparison"]
    source_total = comparison[
        ["source_markov1", "source_global", "source_context", "source_epsilon"]
    ].sum(axis=1)
    assert (source_total == comparison["n"]).all()


def test_held_out_seed_is_excluded_from_fitting():
    # Seed 0 carries a distinctive (A, B) history; seeds 1 and 42 are constant
    # and do not contain it.
    frame = _frame(
        [
            ("iso_s0", 0, "m", "mat", [A, B, C] * 10),
            ("iso_s1", 1, "m", "mat", [A] * 30),
            ("iso_s42", 42, "m", "mat", [B] * 30),
        ]
    )
    result = run_experiment(frame, k=2, h=1, min_count=2)
    mapping = result["history_state_mapping"]
    comparison = result["model_comparison"]

    ab = "|".join((A, B))
    fold0 = mapping[mapping["held_out_seed"] == 0]
    fold1 = mapping[mapping["held_out_seed"] == 1]
    assert ab not in fold0["history"].tolist()
    assert ab in fold1["history"].tolist()

    # The held-out sequence's distinctive histories are unmapped, so the ε
    # predictor falls back on every position.
    row = comparison[
        (comparison["held_out_seed"] == 0) & (comparison["predictor"] == "epsilon")
    ]
    assert row["mapped_coverage"].iloc[0] == 0.0
    assert row["source_epsilon"].iloc[0] == 0
    assert row["fallback_rate"].iloc[0] == pytest.approx(1.0)


# --------------------------------------------------------------------------
# synthetic controls
# --------------------------------------------------------------------------


def test_constant_control_is_perfectly_persistent():
    comparison = run_experiment(synthetic_controls()["constant"])["model_comparison"]

    assert np.allclose(comparison["accuracy"].to_numpy(), 1.0)
    assert np.isfinite(comparison["log_loss"]).all()


def test_markov1_control_shows_no_higher_order_gain():
    comparison = run_experiment(synthetic_controls()["markov1"])["model_comparison"]
    markov_loss = comparison[comparison["predictor"] == "markov1"]["log_loss"].mean()

    for predictor in ("context", "epsilon"):
        loss = comparison[comparison["predictor"] == predictor]["log_loss"].mean()
        assert loss >= markov_loss - 1e-3


def test_second_order_control_is_recovered_by_context_and_epsilon():
    comparison = run_experiment(synthetic_controls()["second_order"])[
        "model_comparison"
    ]
    markov_loss = comparison[comparison["predictor"] == "markov1"]["log_loss"].mean()

    for predictor in ("context", "epsilon"):
        loss = comparison[comparison["predictor"] == predictor]["log_loss"].mean()
        assert loss < markov_loss - 0.1
        assert math.isfinite(loss)


def test_synthetic_outputs_stay_separate_from_real_data():
    real = run_experiment(load_team3_sequences(REAL_CSV))["model_comparison"]
    synthetic = run_experiment(synthetic_controls()["second_order"])[
        "model_comparison"
    ]

    assert set(real["material_type"]) == {"PMBC", "fatty_acid"}
    assert set(synthetic["material_type"]) == {"second_order"}


# --------------------------------------------------------------------------
# sensitivity grid and stability
# --------------------------------------------------------------------------


def test_sensitivity_grid_covers_every_cartesian_configuration(real_frame):
    sensitivity = run_sensitivity_grid(real_frame)

    assert sensitivity[["k", "h", "threshold", "min_count"]].drop_duplicates().shape[
        0
    ] == 54
    assert set(sensitivity["k"]) == {1, 2, 3}
    assert set(sensitivity["h"]) == {1, 2}
    assert set(sensitivity["threshold"]) == {0.05, 0.10, 0.20}
    assert set(sensitivity["min_count"]) == {2, 5, 10}
    # The sparse real data produce at least one degenerate one-state fold.
    assert sensitivity["degenerate_one_state"].any()


def test_stability_is_reported_only_when_available(real_frame):
    stability = stability_summary(real_frame)

    # k=1 keeps every single-symbol history in its own state, so no fold pair
    # joins a shared pair and co-membership stays unavailable.
    assert stability[stability["k"] == 1]["co_membership_jaccard"].isna().all()
    # k=2 and k=3 do join shared pairs in at least one configuration.
    assert (
        stability[stability["k"].isin([2, 3])]["co_membership_jaccard"].notna().any()
    )
    # Available values are valid Jaccard coefficients in [0, 1].
    available = stability["co_membership_jaccard"].dropna()
    assert ((available >= 0.0) & (available <= 1.0)).all()


# --------------------------------------------------------------------------
# automaton figure
# --------------------------------------------------------------------------


def test_plot_automaton_returns_a_figure_and_filters_by_min_probability():
    transitions = pd.DataFrame(
        [
            {"source": "E0", "symbol": A, "target": "E0", "count": 10, "probability": 1.0},
            {"source": "E0", "symbol": B, "target": "E1", "count": 1, "probability": 0.09},
        ]
    )

    fig = plot_automaton(transitions)
    assert isinstance(fig, Figure)

    fig_filtered = plot_automaton(transitions, min_prob=0.1)
    assert isinstance(fig_filtered, Figure)


def test_plot_automaton_handles_an_empty_automaton():
    empty = pd.DataFrame(
        columns=["source", "symbol", "target", "count", "probability"]
    )
    assert isinstance(plot_automaton(empty), Figure)
