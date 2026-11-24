"""Tests for the standalone Team 3 experiment-data exporter."""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path

import pandas as pd
import pytest

from interactive.export_data import (
    BLOCK_START,
    BLOCK_END,
    _nan_to_none,
    build_interactive_data,
    replace_data_block,
)

TEAM_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = TEAM_ROOT.parent
PROCESSED = TEAM_ROOT / "data" / "processed"

EXPECTED_MODELS = {"vdw_only", "dlvo_classic", "cl_retarded"}
EXPECTED_MATERIALS = {"PMBC", "fatty_acid"}
EXPECTED_SEEDS = [0, 1, 42]
EXPECTED_ALPHABET = ["large_cluster", "loose_four_cluster", "tetra_like"]
EXPECTED_GRID = {
    (k, h, threshold, min_count, 0.5)
    for k in (1, 2, 3)
    for h in (1, 2)
    for threshold in (0.05, 0.1, 0.2)
    for min_count in (2, 5, 10)
}
PRIMARY = (2, 1, 0.1, 5, 0.5)
PREDICTORS = {"markov1", "context", "epsilon"}
SOURCE_FILES = [
    "clean_sequences.csv",
    "data_audit.csv",
    "experiment_grid.json",
    "model_comparison.csv",
    "sensitivity_results.csv",
    "stability.csv",
    "synthetic_validation.csv",
]

HTML_SHELL = (
    "<!doctype html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">\n"
    + BLOCK_START
    + "\n{}\n"
    + BLOCK_END
    + "\n</head><body><h1>page</h1></body></html>\n"
)


@pytest.fixture(scope="module")
def payload():
    return build_interactive_data(REPO_ROOT)


def _decode_runs(encoded):
    decoded = {}
    for run_id, run in encoded["runs"].items():
        symbols = []
        for symbol, count in zip(run["symbols"], run["counts"]):
            assert count > 0
            symbols.extend([symbol] * int(count))
        decoded[run_id] = symbols
    return decoded


def _config_key(config_or_row):
    if isinstance(config_or_row, dict):
        return (
            config_or_row["k"],
            config_or_row["h"],
            config_or_row["threshold"],
            config_or_row["minCount"],
            config_or_row["alpha"],
        )
    return (
        config_or_row.k,
        config_or_row.h,
        config_or_row.threshold,
        config_or_row.min_count,
        config_or_row.alpha,
    )


def _mutated_repo(tmp_path, filename, writer):
    repo = tmp_path / "repo"
    processed = repo / "team3_epsilon_machine" / "data" / "processed"
    processed.mkdir(parents=True)
    for name in SOURCE_FILES:
        if name != filename:
            (processed / name).symlink_to((PROCESSED / name).resolve())
    writer(processed / filename)
    return repo


def test_exact_18_run_selection_and_n50_exclusion(payload):
    runs = payload["runs"]
    assert len(runs) == 18
    assert len({run["runId"] for run in runs}) == 18
    combinations = {(run["model"], run["material"], run["seed"]) for run in runs}
    assert combinations == {
        (model, material, seed)
        for model in EXPECTED_MODELS
        for material in EXPECTED_MATERIALS
        for seed in EXPECTED_SEEDS
    }
    assert all(run["frames"] == 1000 for run in runs)
    assert not any("N50" in run["runId"] for run in runs)
    assert "N50" not in json.dumps(payload)

    audit = payload["audit"]
    assert len(audit) == 18
    assert {row["runId"] for row in audit} == {run["runId"] for run in runs}
    assert all(row["frames"] == 1000 for row in audit)
    assert all(sum(row["counts"].values()) == 1000 for row in audit)
    assert sum(row["filteredChanges"] for row in audit) == 22


def test_encoded_runs_round_trip_to_filtered_sequences(payload):
    assert payload["encodedRuns"]["encoding"] == "run-length"
    decoded = _decode_runs(payload["encodedRuns"])

    sequences = pd.read_csv(PROCESSED / "clean_sequences.csv")
    expected = {}
    for run_id, group in sequences.groupby("run_id", sort=True):
        ordered = group.sort_values("frame_index", kind="mergesort")
        expected[run_id] = ordered["macrostate_filtered"].astype(str).tolist()
        assert len(expected[run_id]) == 1000

    assert decoded == expected
    for encoded in payload["encodedRuns"]["runs"].values():
        assert len(encoded["symbols"]) == len(encoded["counts"]) > 0
        assert sum(encoded["counts"]) == 1000
        assert set(encoded["symbols"]) <= set(EXPECTED_ALPHABET)


def test_payload_has_complete_grid_keys_and_availability(payload):
    required = {
        "schemaVersion",
        "provenance",
        "alphabet",
        "seeds",
        "models",
        "materials",
        "availability",
        "encodedRuns",
        "runs",
        "audit",
        "configurations",
        "modelComparison",
        "sensitivity",
        "stability",
        "syntheticValidation",
    }
    assert required <= set(payload)
    assert payload["schemaVersion"] == 1
    assert payload["alphabet"] == EXPECTED_ALPHABET
    assert payload["seeds"] == EXPECTED_SEEDS
    assert set(payload["models"]) == EXPECTED_MODELS
    assert set(payload["materials"]) == EXPECTED_MATERIALS

    configurations = payload["configurations"]
    assert len(configurations) == 54
    keys = [_config_key(config) for config in configurations]
    assert len(set(keys)) == 54
    assert set(keys) == EXPECTED_GRID

    availability = payload["availability"]
    assert availability["heldOutSeeds"] == EXPECTED_SEEDS
    assert [_config_key(config) for config in availability["configurations"]] == keys

    expected_folds = {
        (model, material, seed)
        for model in EXPECTED_MODELS
        for material in EXPECTED_MATERIALS
        for seed in EXPECTED_SEEDS
    }
    for config in configurations:
        assert {"k", "h", "threshold", "minCount", "alpha", "folds"} <= set(config)
        assert len(config["folds"]) == 18
        assert {
            (fold["model"], fold["material"], fold["heldOutSeed"])
            for fold in config["folds"]
        } == expected_folds
        for fold in config["folds"]:
            assert {
                "model",
                "material",
                "heldOutSeed",
                "markovMatrix",
                "contexts",
                "distances",
                "mapping",
                "automaton",
                "scores",
            } <= set(fold)


def test_probabilities_are_normalized_and_artifacts_are_coherent(payload):
    alphabet = set(payload["alphabet"])
    for config in payload["configurations"]:
        k = config["k"]
        h = config["h"]
        for fold in config["folds"]:
            assert fold["heldOutSeed"] in payload["seeds"]
            assert (fold["model"], fold["material"]) in {
                (model, material)
                for model in EXPECTED_MODELS
                for material in EXPECTED_MATERIALS
            }

            markov_sums = {}
            seen_edges = set()
            for row in fold["markovMatrix"]:
                assert row["source"] in alphabet
                assert row["target"] in alphabet
                assert (row["source"], row["target"]) not in seen_edges
                seen_edges.add((row["source"], row["target"]))
                assert row["count"] >= 0
                assert 0.0 <= row["probability"] <= 1.0
                markov_sums[row["source"]] = (
                    markov_sums.get(row["source"], 0.0) + row["probability"]
                )
            assert markov_sums
            assert all(math.isclose(total, 1.0, abs_tol=1e-9) for total in markov_sums.values())

            context_sums = {}
            context_histories = set()
            for row in fold["contexts"]:
                assert len(row["history"]) == k
                assert len(row["future"]) == h
                assert set(row["history"]) <= alphabet
                assert set(row["future"]) <= alphabet
                assert row["support"] >= 1
                history = tuple(row["history"])
                context_histories.add("|".join(row["history"]))
                context_sums[history] = context_sums.get(history, 0.0) + row["probability"]
            assert all(math.isclose(total, 1.0, abs_tol=1e-9) for total in context_sums.values())
            assert context_histories == set(fold["mapping"])

            states = set(fold["mapping"].values())
            assert states == {f"E{index}" for index in range(len(states))}
            for key in fold["mapping"]:
                assert len(key.split("|")) == k
                assert set(key.split("|")) <= alphabet
            for row in fold["distances"]:
                assert len(row["historyA"]) == k
                assert len(row["historyB"]) == k
                assert 0.0 <= row["distance"] <= 1.0

            automaton_sums = {}
            for row in fold["automaton"]:
                assert row["source"] in states
                assert row["target"] in states
                assert row["symbol"] in alphabet
                assert row["count"] >= 1
                automaton_sums[row["source"]] = (
                    automaton_sums.get(row["source"], 0.0) + row["probability"]
                )
            assert all(math.isclose(total, 1.0, abs_tol=1e-9) for total in automaton_sums.values())

            assert {score["predictor"] for score in fold["scores"]} == PREDICTORS
            for score in fold["scores"]:
                assert score["n"] >= 1
                assert 0.0 <= score["accuracy"] <= 1.0
                assert score["logLoss"] >= 0.0
                assert 0.0 <= score["fallbackRate"] <= 1.0
                assert sum(score["sourceCounts"].values()) == score["n"]


def test_primary_scores_and_sensitivity_reference_existing_folds(payload):
    configs = {
        _config_key(config): config for config in payload["configurations"]
    }
    assert len(configs) == 54

    primary = configs[PRIMARY]
    primary_folds = {
        (fold["model"], fold["material"], fold["heldOutSeed"]): fold
        for fold in primary["folds"]
    }
    assert len(primary_folds) == 18

    comparison = payload["modelComparison"]
    assert len(comparison) == 54
    assert {
        (row["model"], row["material"], row["heldOutSeed"], row["predictor"])
        for row in comparison
    } == {
        (model, material, seed, predictor)
        for model in EXPECTED_MODELS
        for material in EXPECTED_MATERIALS
        for seed in EXPECTED_SEEDS
        for predictor in PREDICTORS
    }
    for row in comparison:
        assert _config_key(row) == PRIMARY
        fold = primary_folds[(row["model"], row["material"], row["heldOutSeed"])]
        score = next(
            item for item in fold["scores"] if item["predictor"] == row["predictor"]
        )
        assert row["n"] == score["n"]
        assert math.isclose(row["accuracy"], score["accuracy"], abs_tol=1e-12)
        assert math.isclose(row["logLoss"], score["logLoss"], abs_tol=1e-12)
        assert row["classCount"] == len(set(fold["mapping"].values()))
        assert row["retainedHistories"] == len(fold["mapping"])

    sensitivity = payload["sensitivity"]
    assert len(sensitivity) == 2916
    seen = set()
    for row in sensitivity:
        key = _config_key(row)
        assert key in configs
        identity = (key, row["model"], row["material"], row["heldOutSeed"], row["predictor"])
        assert identity not in seen
        seen.add(identity)
        fold = next(
            item
            for item in configs[key]["folds"]
            if (item["model"], item["material"], item["heldOutSeed"])
            == (row["model"], row["material"], row["heldOutSeed"])
        )
        score = next(
            item for item in fold["scores"] if item["predictor"] == row["predictor"]
        )
        assert row["n"] == score["n"]
        assert math.isclose(row["logLoss"], score["logLoss"], abs_tol=1e-12)

    stability = payload["stability"]
    assert len(stability) == 972
    assert {
        (row["k"], row["h"], row["threshold"], row["minCount"])
        for row in stability
    } == {
        (config["k"], config["h"], config["threshold"], config["minCount"])
        for config in payload["configurations"]
    }
    for row in stability:
        assert row["pair"] in {"0-1", "0-42", "1-42"}
        assert row["model"] in EXPECTED_MODELS
        assert row["material"] in EXPECTED_MATERIALS
        if row["jaccard"] is not None:
            assert 0.0 <= row["jaccard"] <= 1.0


def test_missing_column_is_rejected(tmp_path):
    def writer(path):
        frame = pd.read_csv(PROCESSED / "clean_sequences.csv")
        frame.drop(columns=["macrostate_filtered"]).to_csv(path, index=False)

    repo = _mutated_repo(tmp_path, "clean_sequences.csv", writer)
    with pytest.raises(ValueError, match="missing column"):
        build_interactive_data(repo)


def test_duplicate_configuration_is_rejected(tmp_path):
    def writer(path):
        grid = json.loads((PROCESSED / "experiment_grid.json").read_text())
        grid["configs"].append(copy.deepcopy(grid["configs"][0]))
        path.write_text(json.dumps(grid))

    repo = _mutated_repo(tmp_path, "experiment_grid.json", writer)
    with pytest.raises(ValueError, match="duplicate configuration"):
        build_interactive_data(repo)


def test_unavailable_numerics_become_json_null(payload):
    assert _nan_to_none(float("nan")) is None
    assert _nan_to_none(float("inf")) is None
    assert _nan_to_none(0.0) == 0.0
    assert _nan_to_none(1) == 1

    unavailable = [
        row
        for row in payload["stability"]
        if row["model"] == "cl_retarded"
        and row["material"] == "PMBC"
        and (row["k"], row["h"], row["threshold"], row["minCount"]) == (1, 1, 0.05, 2)
        and row["pair"] == "0-1"
    ]
    assert len(unavailable) == 1
    assert unavailable[0]["jaccard"] is None

    empty_change = [row for row in payload["modelComparison"] if row["changeN"] == 0]
    assert empty_change
    assert all(
        row["changeAccuracy"] is None and row["changeLogLoss"] is None
        for row in empty_change
    )

    text = json.dumps(payload, allow_nan=False)
    assert "NaN" not in text
    assert "Infinity" not in text


def test_synthetic_validation_is_separate_from_real_results(payload):
    synthetic = payload["syntheticValidation"]
    assert synthetic["controls"] == ["constant", "markov1", "second_order"]
    rows = synthetic["rows"]
    assert len(rows) == 27
    assert {row["control"] for row in rows} == set(synthetic["controls"])
    assert {row["predictor"] for row in rows} == PREDICTORS
    assert all(row["model"] == "synthetic" for row in rows)
    assert all(row["heldOutSeed"] in payload["seeds"] for row in rows)
    assert {
        (row["control"], row["heldOutSeed"], row["predictor"]) for row in rows
    } == {
        (control, seed, predictor)
        for control in synthetic["controls"]
        for seed in EXPECTED_SEEDS
        for predictor in PREDICTORS
    }

    real_models = {row["model"] for row in payload["modelComparison"]}
    assert "synthetic" not in real_models
    assert real_models == EXPECTED_MODELS
    assert not any("synthetic" in run["runId"] for run in payload["runs"])
    assert not any(
        "synthetic" in fold["model"]
        for config in payload["configurations"]
        for fold in config["folds"]
    )


def test_replace_data_block_is_safe_and_byte_stable():
    original = {"text": "</script><script>alert(1)</script>", "missing": None, "n": 1}
    updated = replace_data_block(HTML_SHELL, original)

    assert updated.count("</script>") == 1
    assert "<\\/script>" in updated
    assert updated.startswith(HTML_SHELL[: HTML_SHELL.index(BLOCK_START)])
    start = updated.index(BLOCK_START) + len(BLOCK_START)
    end = updated.index(BLOCK_END, start)
    assert json.loads(updated[start:end]) == original
    assert replace_data_block(updated, original) == updated


def test_replace_data_block_rejects_missing_or_duplicate_blocks():
    with pytest.raises(ValueError, match="data block"):
        replace_data_block("<html><body>no block</body></html>", {"a": 1})
    with pytest.raises(ValueError, match="data block"):
        replace_data_block(HTML_SHELL + HTML_SHELL, {"a": 1})


def test_replace_data_block_rejects_non_finite_numbers():
    with pytest.raises(ValueError):
        replace_data_block(HTML_SHELL, {"value": float("nan")})
    with pytest.raises(ValueError):
        replace_data_block(HTML_SHELL, {"value": float("inf")})


def test_embedded_page_payload_matches_fresh_export(payload):
    html = (TEAM_ROOT / "interactive" / "index.html").read_text(encoding="utf-8")
    assert html.count(BLOCK_START) == 1
    start = html.index(BLOCK_START) + len(BLOCK_START)
    end = html.index(BLOCK_END, start)
    embedded = json.loads(html[start:end])
    assert embedded == payload
    assert embedded["schemaVersion"] == 1
    assert "http://" not in html
    assert "https://" not in html
