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
import matplotlib.patches as mpatches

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
from src.visualization import _self_loop_geometry, automaton_graph, plot_automaton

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


def test_predictions_target_exact_eligible_indices_and_symbols():
    # Two constant-A training seeds; the held-out sequence is [A, A, B, C].
    # Eligible indices are exactly range(2, 4) = [2, 3], targeting seq[2]=B and
    # seq[3]=C.  Both B and C are absent from training, so this also pins finite
    # log loss for a *retained* history (A, A) whose held-out next symbol (B)
    # was never seen as a future of that history during training.
    frame = _frame(
        [
            ("t_s0", 0, "m", "mat", [A, A, B, C]),
            ("t_s1", 1, "m", "mat", [A] * 4),
            ("t_s42", 42, "m", "mat", [A] * 4),
        ]
    )
    comparison = run_experiment(frame, k=2, h=1, min_count=1)["model_comparison"]
    fold = comparison[comparison["held_out_seed"] == 0]

    assert (fold["n"] == 2).all()  # exactly indices [2, 3]

    markov = fold[fold["predictor"] == "markov1"].iloc[0]
    context = fold[fold["predictor"] == "context"].iloc[0]
    epsilon = fold[fold["predictor"] == "epsilon"].iloc[0]

    # Markov-1: index 2 uses the smoothed A row {A: 6.5/7.5, B: 0.5/7.5, ...};
    # index 3 uses the global fallback {B: 0.5/9.5, C: 0.5/9.5, ...} because the
    # current symbol B has no outgoing row.
    expected_markov = (-math.log(0.5 / 7.5) - math.log(0.5 / 9.5)) / 2
    assert markov["log_loss"] == pytest.approx(expected_markov)
    assert markov["source_markov1"] == 1
    assert markov["source_global"] == 1
    assert markov["source_context"] == 0
    assert markov["source_epsilon"] == 0

    # Context/ε hit the retained (A, A) history at index 2 (support 4, future
    # A), so P(B) = 0.5 / 5.5; the (A, B) history at index 3 is unmapped, so it
    # falls back to global.
    expected_context = (-math.log(0.5 / 5.5) - math.log(0.5 / 9.5)) / 2
    assert context["log_loss"] == pytest.approx(expected_context)
    assert context["source_context"] == 1
    assert context["source_global"] == 1
    assert context["source_markov1"] == 0
    assert context["source_epsilon"] == 0
    assert epsilon["log_loss"] == pytest.approx(expected_context)
    assert epsilon["source_epsilon"] == 1
    assert epsilon["source_global"] == 1
    assert epsilon["source_markov1"] == 0
    assert epsilon["source_context"] == 0

    for predictor in (markov, context, epsilon):
        assert math.isfinite(predictor["log_loss"])


def test_class_count_is_distinct_states_not_mapped_histories(real_frame):
    # At threshold=0.05, min_count=2 some histories merge into a shared state,
    # so class_count (distinct states) must be <= retained_histories (mapped
    # histories), and compression must actually occur somewhere.
    result = run_experiment(real_frame, k=2, h=1, threshold=0.05, min_count=2)
    comparison = result["model_comparison"]
    mapping = result["history_state_mapping"]

    for (model, material, seed), group in mapping.groupby(
        ["model_type", "material_type", "held_out_seed"]
    ):
        row = comparison[
            (comparison["model_type"] == model)
            & (comparison["material_type"] == material)
            & (comparison["held_out_seed"] == seed)
            & (comparison["predictor"] == "epsilon")
        ]
        assert row["class_count"].iloc[0] == group["state"].nunique()
        assert row["retained_histories"].iloc[0] == len(group)

    eps = comparison[comparison["predictor"] == "epsilon"]
    assert (eps["class_count"] < eps["retained_histories"]).any()


def test_run_experiment_is_reproducible(real_frame):
    first = run_experiment(real_frame)
    second = run_experiment(real_frame)

    assert set(first) == set(second)
    for name in first:
        pd.testing.assert_frame_equal(first[name], second[name])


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


def test_automaton_graph_preserves_parallel_transitions_and_filters():
    transitions = pd.DataFrame(
        [
            {"source": "E0", "symbol": A, "target": "E1", "count": 5, "probability": 0.5},
            {"source": "E0", "symbol": B, "target": "E1", "count": 5, "probability": 0.5},
            {"source": "E0", "symbol": C, "target": "E2", "count": 1, "probability": 0.09},
        ]
    )

    graph = automaton_graph(transitions)
    # Two distinct symbols on the same source/target pair stay separate.
    assert graph.number_of_edges("E0", "E1") == 2
    symbols = sorted(data["symbol"] for data in graph["E0"]["E1"].values())
    assert symbols == [A, B]

    filtered = automaton_graph(transitions, min_prob=0.1)
    assert filtered.number_of_edges("E0", "E1") == 2
    assert filtered.number_of_edges("E0", "E2") == 0

    # The drawn figure is a valid Figure and draws the parallel edges.
    assert isinstance(plot_automaton(transitions), Figure)


def test_plot_automaton_handles_an_empty_automaton():
    empty = pd.DataFrame(
        columns=["source", "symbol", "target", "count", "probability"]
    )
    assert isinstance(plot_automaton(empty), Figure)


def test_self_loop_geometry_is_nonzero_and_label_is_offset():
    x, y = 0.5, -0.5
    start, end, label_xy = _self_loop_geometry(x, y)

    # A self-loop needs distinct start/end points, otherwise the arc3 connection
    # collapses to a zero-length (invisible) path.
    assert start != end
    # The edge label must not sit on the node centre (where the node label is).
    assert label_xy != (x, y)
    # The label sits above the loop apex, not inside the node.
    assert label_xy[1] > max(start[1], end[1])


def test_plot_automaton_renders_a_visible_self_loop():
    transitions = pd.DataFrame(
        [
            {"source": "E0", "symbol": A, "target": "E0", "count": 10, "probability": 1.0},
        ]
    )

    fig = plot_automaton(transitions)
    ax = fig.axes[0]

    arrows = [p for p in ax.patches if isinstance(p, mpatches.FancyArrowPatch)]
    assert arrows, "expected at least one self-loop FancyArrowPatch"

    for arrow in arrows:
        vertices = arrow.get_path().vertices
        extent = vertices.max(axis=0) - vertices.min(axis=0)
        assert extent.max() > 1e-6, (
            "self-loop geometry must be visible (non-degenerate); a zero-length "
            "arc cannot render a loop"
        )
