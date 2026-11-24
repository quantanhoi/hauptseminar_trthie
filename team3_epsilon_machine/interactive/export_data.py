"""Build the validated JSON payload embedded in ``interactive/index.html``.

The exporter never fits a model and never recomputes an experiment statistic.
It reads the committed Task 1 and Task 6 artifacts, checks their contracts, and
serialises the precomputed results for the standalone page.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

TEAM_DIR = "team3_epsilon_machine"
BLOCK_START = '<script id="team3-data" type="application/json">'
BLOCK_END = "</script>"

SOURCE_FILES = {
    "cleanSequences": "data/processed/clean_sequences.csv",
    "audit": "data/processed/data_audit.csv",
    "experimentGrid": "data/processed/experiment_grid.json",
    "modelComparison": "data/processed/model_comparison.csv",
    "sensitivity": "data/processed/sensitivity_results.csv",
    "stability": "data/processed/stability.csv",
    "syntheticValidation": "data/processed/synthetic_validation.csv",
}

MODELS = ("vdw_only", "dlvo_classic", "cl_retarded")
MATERIALS = ("PMBC", "fatty_acid")
SEEDS = (0, 1, 42)
ALPHABET = ("large_cluster", "loose_four_cluster", "tetra_like")
PREDICTORS = ("markov1", "context", "epsilon")
SOURCE_LABELS = ("markov1", "global", "context", "epsilon")

GRID_KS = (1, 2, 3)
GRID_HS = (1, 2)
GRID_THRESHOLDS = (0.05, 0.1, 0.2)
GRID_MIN_COUNTS = (2, 5, 10)
GRID_ALPHA = 0.5
PRIMARY = (2, 1, 0.1, 5, GRID_ALPHA)

EXPECTED_RUNS = 18
EXPECTED_FRAMES = 1000
EXPECTED_CHANGES = 22
SAMPLING_INTERVAL_S = 5e-6
STATE_PATTERN = re.compile(r"^E\d+$")

SEQUENCE_COLUMNS = (
    "run_id",
    "seed",
    "model_type",
    "material_type",
    "frame_index",
    "macrostate_filtered",
)
AUDIT_COLUMNS = (
    "run_id",
    "seed",
    "model_type",
    "material_type",
    "A_H",
    "salt_mM",
    "noise",
    "frames",
    "sampling_interval_s",
    "duration_s",
    "filtered_changes",
    "raw_changes",
    "raw_filtered_differences",
    "constant",
    "large_cluster",
    "loose_four_cluster",
    "tetra_like",
)
COMPARISON_COLUMNS = (
    "model_type",
    "material_type",
    "held_out_seed",
    "predictor",
    "k",
    "h",
    "threshold",
    "min_count",
    "alpha",
    "n",
    "accuracy",
    "log_loss",
    "self_n",
    "self_accuracy",
    "self_log_loss",
    "change_n",
    "change_accuracy",
    "change_log_loss",
    "source_markov1",
    "source_global",
    "source_context",
    "source_epsilon",
    "fallback_rate",
    "class_count",
    "retained_histories",
    "mapped_coverage",
    "degenerate_one_state",
    "degenerate_no_mapped_history",
)
STABILITY_COLUMNS = (
    "k",
    "h",
    "threshold",
    "min_count",
    "model_type",
    "material_type",
    "pair",
    "co_membership_jaccard",
)
SYNTHETIC_COLUMNS = ("control",) + COMPARISON_COLUMNS
GRID_KEYS = {"schema_version", "alphabet", "seeds", "configs"}
CONFIG_KEYS = {"k", "h", "threshold", "min_count", "alpha", "folds"}
FOLD_KEYS = {
    "model_type",
    "material_type",
    "held_out_seed",
    "markov_matrix",
    "contexts",
    "distances",
    "mapping",
    "automaton",
    "scores",
}
EXPECTED_CONFIGS = {
    (k, h, threshold, min_count, GRID_ALPHA)
    for k in GRID_KS
    for h in GRID_HS
    for threshold in GRID_THRESHOLDS
    for min_count in GRID_MIN_COUNTS
}
EXPECTED_FOLDS = {
    (model, material, seed)
    for model in MODELS
    for material in MATERIALS
    for seed in SEEDS
}


def _require_columns(frame: pd.DataFrame, columns, label: str) -> None:
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise ValueError(f"{label} missing column(s): {', '.join(missing)}")


def _require_keys(mapping, keys, label: str) -> None:
    missing = sorted(set(keys) - set(mapping))
    if missing:
        raise ValueError(f"{label} missing key(s): {', '.join(missing)}")


def _nan_to_none(value: Any) -> Any:
    """Keep missing evidence missing instead of coercing it to zero."""
    if value is None:
        return None
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        number = float(value)
        return number if math.isfinite(number) else None
    try:
        missing = pd.isna(value)
    except (TypeError, ValueError):
        missing = False
    if isinstance(missing, (bool, np.bool_)) and missing:
        return None
    return value


def _json_ready(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): _json_ready(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_ready(item) for item in value]
    if isinstance(value, str):
        return value
    return _nan_to_none(value)


def _read_csv(path: Path, columns, label: str) -> pd.DataFrame:
    if not path.is_file():
        raise ValueError(f"missing source file: {path}")
    frame = pd.read_csv(path)
    _require_columns(frame, columns, label)
    return frame


def _config_key(config) -> tuple[int, int, float, int, float]:
    return (
        int(config["k"]),
        int(config["h"]),
        float(config["threshold"]),
        int(config["min_count"]),
        float(config["alpha"]),
    )


def _comparison_key(row) -> tuple[int, int, float, int, float]:
    return (
        int(row.k),
        int(row.h),
        float(row.threshold),
        int(row.min_count),
        float(row.alpha),
    )


def _stability_key(row) -> tuple[int, int, float, int, float]:
    return (
        int(row.k),
        int(row.h),
        float(row.threshold),
        int(row.min_count),
        GRID_ALPHA,
    )


def _validate_runs(sequences: pd.DataFrame) -> dict[str, dict]:
    sequences = sequences.copy()
    sequences["seed"] = pd.to_numeric(sequences["seed"], errors="raise").astype(int)
    sequences["frame_index"] = pd.to_numeric(
        sequences["frame_index"], errors="raise"
    ).astype(int)
    if sequences.duplicated(["run_id", "frame_index"]).any():
        raise ValueError("clean_sequences.csv has duplicate (run_id, frame_index) rows")
    if sequences["macrostate_filtered"].isna().any():
        raise ValueError("clean_sequences.csv has missing macrostate_filtered labels")

    run_ids = sorted(sequences["run_id"].astype(str).unique())
    if len(run_ids) != EXPECTED_RUNS:
        raise ValueError(
            f"expected exactly {EXPECTED_RUNS} N=20 runs, found {len(run_ids)}"
        )
    if any("N50" in run_id for run_id in run_ids):
        raise ValueError("the separate N=50 run must be excluded from the export")

    runs = {}
    for run_id, group in sequences.groupby("run_id", sort=True):
        group = group.sort_values("frame_index", kind="mergesort")
        metadata = {}
        for column in ("seed", "model_type", "material_type"):
            values = group[column].unique()
            if len(values) != 1:
                raise ValueError(f"{run_id}: inconsistent {column}")
            metadata[column] = values[0]
        model = str(metadata["model_type"])
        material = str(metadata["material_type"])
        seed = int(metadata["seed"])
        if model not in MODELS:
            raise ValueError(f"{run_id}: unknown model_type {model!r}")
        if material not in MATERIALS:
            raise ValueError(f"{run_id}: unknown material_type {material!r}")
        if seed not in SEEDS:
            raise ValueError(f"{run_id}: seed {seed} outside {SEEDS}")
        if group["frame_index"].tolist() != list(range(EXPECTED_FRAMES)):
            raise ValueError(
                f"{run_id}: frame_index must be contiguous 0..{EXPECTED_FRAMES - 1}"
            )
        labels = group["macrostate_filtered"].astype(str).tolist()
        unknown = sorted(set(labels) - set(ALPHABET))
        if unknown:
            raise ValueError(f"{run_id}: unknown macrostate label(s): {unknown}")
        changes = sum(
            1 for previous, current in zip(labels, labels[1:]) if previous != current
        )
        runs[str(run_id)] = {
            "runId": str(run_id),
            "model": model,
            "material": material,
            "seed": seed,
            "frames": len(labels),
            "labels": labels,
            "filteredChanges": changes,
        }

    if {(run["model"], run["material"], run["seed"]) for run in runs.values()} != EXPECTED_FOLDS:
        raise ValueError("run selection differs from the 18-run contract")
    return runs


def _validate_audit(audit: pd.DataFrame, runs: dict[str, dict]) -> list[dict]:
    if len(audit) != EXPECTED_RUNS:
        raise ValueError(f"expected {EXPECTED_RUNS} audit rows, found {len(audit)}")
    if audit["run_id"].duplicated().any():
        raise ValueError("data_audit.csv has duplicate run_id rows")
    if set(audit["run_id"].astype(str)) != set(runs):
        raise ValueError("data_audit.csv run ids differ from clean_sequences.csv")

    rows = []
    for row in audit.itertuples(index=False):
        run = runs[str(row.run_id)]
        if str(row.model_type) != run["model"]:
            raise ValueError(f"{row.run_id}: audit model_type disagrees with sequences")
        if str(row.material_type) != run["material"]:
            raise ValueError(f"{row.run_id}: audit material_type disagrees with sequences")
        if int(row.seed) != run["seed"]:
            raise ValueError(f"{row.run_id}: audit seed disagrees with sequences")
        if int(row.frames) != EXPECTED_FRAMES:
            raise ValueError(f"{row.run_id}: audit frames must be {EXPECTED_FRAMES}")
        if int(row.filtered_changes) != run["filteredChanges"]:
            raise ValueError(f"{row.run_id}: audit filtered_changes disagrees with sequences")
        if not math.isclose(
            float(row.sampling_interval_s),
            SAMPLING_INTERVAL_S,
            rel_tol=1e-6,
            abs_tol=0.0,
        ):
            raise ValueError(f"{row.run_id}: unexpected sampling interval")
        counts = {symbol: int(getattr(row, symbol)) for symbol in ALPHABET}
        if sum(counts.values()) != int(row.frames):
            raise ValueError(f"{row.run_id}: audit state counts do not sum to frames")
        rows.append(
            {
                "runId": str(row.run_id),
                "model": str(row.model_type),
                "material": str(row.material_type),
                "seed": int(row.seed),
                "aH": _nan_to_none(row.A_H),
                "saltMm": _nan_to_none(row.salt_mM),
                "noise": _nan_to_none(row.noise),
                "frames": int(row.frames),
                "samplingIntervalS": _nan_to_none(row.sampling_interval_s),
                "durationS": _nan_to_none(row.duration_s),
                "filteredChanges": int(row.filtered_changes),
                "rawChanges": int(row.raw_changes),
                "rawFilteredDifferences": int(row.raw_filtered_differences),
                "constant": _nan_to_none(row.constant),
                "counts": counts,
            }
        )
    if sum(row["filteredChanges"] for row in rows) != EXPECTED_CHANGES:
        raise ValueError(
            f"expected exactly {EXPECTED_CHANGES} filtered state changes, found "
            f"{sum(row['filteredChanges'] for row in rows)}"
        )
    return sorted(rows, key=lambda row: (row["model"], row["material"], row["seed"]))


def _validate_markov(rows, fold_label: str) -> None:
    seen = set()
    targets = {}
    sums = {}
    for row in rows:
        _require_keys(row, {"source", "target", "count", "probability"}, f"{fold_label} markov row")
        source, target = str(row["source"]), str(row["target"])
        if source not in ALPHABET or target not in ALPHABET:
            raise ValueError(f"{fold_label}: markov symbol outside the fixed alphabet")
        if (source, target) in seen:
            raise ValueError(f"{fold_label}: duplicate markov edge {source}->{target}")
        seen.add((source, target))
        count = int(row["count"])
        probability = _nan_to_none(row["probability"])
        if count < 0:
            raise ValueError(f"{fold_label}: markov count must be non-negative")
        if probability is None or not 0.0 <= probability <= 1.0:
            raise ValueError(f"{fold_label}: invalid markov probability")
        targets.setdefault(source, set()).add(target)
        sums[source] = sums.get(source, 0.0) + probability
    if not seen:
        raise ValueError(f"{fold_label}: markov matrix is empty")
    for source, source_targets in targets.items():
        if source_targets != set(ALPHABET):
            raise ValueError(f"{fold_label}: markov row {source} lacks an alphabet target")
    for source, total in sums.items():
        if not math.isclose(total, 1.0, abs_tol=1e-9):
            raise ValueError(f"{fold_label}: markov row {source} does not sum to 1")


def _validate_contexts(rows, k: int, h: int, fold_label: str) -> None:
    seen = set()
    sums = {}
    supports = {}
    for row in rows:
        _require_keys(
            row,
            {"history", "future", "probability", "support"},
            f"{fold_label} context row",
        )
        history = tuple(str(symbol) for symbol in row["history"])
        future = tuple(str(symbol) for symbol in row["future"])
        if len(history) != k or len(future) != h:
            raise ValueError(f"{fold_label}: context history/future length mismatch")
        if set(history) - set(ALPHABET) or set(future) - set(ALPHABET):
            raise ValueError(f"{fold_label}: context symbol outside the fixed alphabet")
        if (history, future) in seen:
            raise ValueError(f"{fold_label}: duplicate context future")
        seen.add((history, future))
        probability = _nan_to_none(row["probability"])
        support = int(row["support"])
        if probability is None or not 0.0 <= probability <= 1.0:
            raise ValueError(f"{fold_label}: invalid context probability")
        if support < 1:
            raise ValueError(f"{fold_label}: context support must be positive")
        if supports.setdefault(history, support) != support:
            raise ValueError(f"{fold_label}: inconsistent context support")
        sums[history] = sums.get(history, 0.0) + probability
    for history, total in sums.items():
        if not math.isclose(total, 1.0, abs_tol=1e-9):
            raise ValueError(f"{fold_label}: context history {history} does not sum to 1")


def _validate_mapping(mapping, k: int, fold_label: str) -> set[str]:
    if not isinstance(mapping, dict):
        raise ValueError(f"{fold_label}: mapping must be an object")
    states = set()
    for key, state in mapping.items():
        parts = str(key).split("|")
        if len(parts) != k or set(parts) - set(ALPHABET):
            raise ValueError(f"{fold_label}: mapping key is not a k-history")
        if not STATE_PATTERN.match(str(state)):
            raise ValueError(f"{fold_label}: invalid state label {state!r}")
        states.add(str(state))
    if states != {f"E{index}" for index in range(len(states))}:
        raise ValueError(f"{fold_label}: state labels are not contiguous E0..En")
    return states


def _validate_distances(rows, k: int, fold_label: str) -> None:
    seen = set()
    for row in rows:
        _require_keys(row, {"history_a", "history_b", "distance"}, f"{fold_label} distance row")
        history_a = tuple(str(symbol) for symbol in row["history_a"])
        history_b = tuple(str(symbol) for symbol in row["history_b"])
        if len(history_a) != k or len(history_b) != k:
            raise ValueError(f"{fold_label}: distance history length mismatch")
        if set(history_a) - set(ALPHABET) or set(history_b) - set(ALPHABET):
            raise ValueError(f"{fold_label}: distance symbol outside the fixed alphabet")
        pair = tuple(sorted((history_a, history_b)))
        if pair in seen:
            raise ValueError(f"{fold_label}: duplicate distance pair")
        seen.add(pair)
        distance = _nan_to_none(row["distance"])
        if distance is None or not 0.0 <= distance <= 1.0:
            raise ValueError(f"{fold_label}: invalid total-variation distance")


def _validate_automaton(rows, states: set[str], fold_label: str) -> None:
    seen = set()
    sums = {}
    for row in rows:
        _require_keys(
            row,
            {"source", "symbol", "target", "count", "probability"},
            f"{fold_label} automaton row",
        )
        source, symbol, target = (
            str(row["source"]),
            str(row["symbol"]),
            str(row["target"]),
        )
        if source not in states or target not in states:
            raise ValueError(f"{fold_label}: automaton endpoint is not a mapped state")
        if symbol not in ALPHABET:
            raise ValueError(f"{fold_label}: automaton symbol outside the fixed alphabet")
        if (source, symbol, target) in seen:
            raise ValueError(f"{fold_label}: duplicate automaton edge")
        seen.add((source, symbol, target))
        count = int(row["count"])
        probability = _nan_to_none(row["probability"])
        if count < 1:
            raise ValueError(f"{fold_label}: automaton count must be positive")
        if probability is None or not 0.0 <= probability <= 1.0:
            raise ValueError(f"{fold_label}: invalid automaton probability")
        sums[source] = sums.get(source, 0.0) + probability
    for source, total in sums.items():
        if not math.isclose(total, 1.0, abs_tol=1e-9):
            raise ValueError(f"{fold_label}: automaton source {source} does not sum to 1")


def _validate_scores(rows, fold_label: str) -> None:
    if {str(row["predictor"]) for row in rows} != set(PREDICTORS):
        raise ValueError(f"{fold_label}: expected exactly the three predictors")
    if len(rows) != len(PREDICTORS):
        raise ValueError(f"{fold_label}: duplicate predictor score")
    for row in rows:
        _require_keys(
            row,
            {"predictor", "n", "accuracy", "log_loss", "fallback_rate", "source_counts"},
            f"{fold_label} score row",
        )
        n = int(row["n"])
        accuracy = _nan_to_none(row["accuracy"])
        log_loss = _nan_to_none(row["log_loss"])
        fallback = _nan_to_none(row["fallback_rate"])
        sources = row["source_counts"]
        if n < 0:
            raise ValueError(f"{fold_label}: score n must be non-negative")
        if accuracy is None or not 0.0 <= accuracy <= 1.0:
            raise ValueError(f"{fold_label}: invalid accuracy")
        if log_loss is None or log_loss < 0.0:
            raise ValueError(f"{fold_label}: invalid log loss")
        if fallback is None or not 0.0 <= fallback <= 1.0:
            raise ValueError(f"{fold_label}: invalid fallback rate")
        if not isinstance(sources, dict) or set(sources) - set(SOURCE_LABELS):
            raise ValueError(f"{fold_label}: invalid prediction source counts")
        if sum(int(value) for value in sources.values()) != n:
            raise ValueError(f"{fold_label}: prediction source counts do not sum to n")


def _validate_grid(grid: dict) -> tuple[dict, dict, dict, dict]:
    if not isinstance(grid, dict):
        raise ValueError("experiment_grid.json must contain an object")
    _require_keys(grid, GRID_KEYS, "experiment_grid.json")
    if int(grid["schema_version"]) != 1:
        raise ValueError("experiment_grid.json has an unsupported schema version")
    if [str(symbol) for symbol in grid["alphabet"]] != list(ALPHABET):
        raise ValueError("experiment_grid.json alphabet differs from the fixed alphabet")
    if [int(seed) for seed in grid["seeds"]] != list(SEEDS):
        raise ValueError("experiment_grid.json seeds differ from the fixed seeds")

    configs = {}
    config_order = []
    fold_index = {}
    score_index = {}
    for config in grid["configs"]:
        _require_keys(config, CONFIG_KEYS, "experiment grid configuration")
        key = _config_key(config)
        if key in configs:
            raise ValueError(f"duplicate configuration in experiment_grid.json: {key}")
        if key not in EXPECTED_CONFIGS:
            raise ValueError(f"configuration outside the fixed grid: {key}")
        configs[key] = config
        config_order.append(key)
        if len(config["folds"]) != EXPECTED_RUNS:
            raise ValueError(f"configuration {key} must contain {EXPECTED_RUNS} folds")

        fold_keys = set()
        for fold in config["folds"]:
            _require_keys(fold, FOLD_KEYS, f"configuration {key} fold")
            model = str(fold["model_type"])
            material = str(fold["material_type"])
            seed = int(fold["held_out_seed"])
            if (model, material, seed) not in EXPECTED_FOLDS:
                raise ValueError(f"configuration {key}: unexpected fold {(model, material, seed)}")
            if (model, material, seed) in fold_keys:
                raise ValueError(f"configuration {key}: duplicate fold {(model, material, seed)}")
            fold_keys.add((model, material, seed))
            fold_label = f"{key}/{model}/{material}/{seed}"

            _validate_markov(fold["markov_matrix"], fold_label)
            _validate_contexts(fold["contexts"], key[0], key[1], fold_label)
            states = _validate_mapping(fold["mapping"], key[0], fold_label)
            context_histories = {
                "|".join(str(symbol) for symbol in row["history"])
                for row in fold["contexts"]
            }
            if context_histories != set(fold["mapping"]):
                raise ValueError(f"{fold_label}: contexts and mapping histories disagree")
            _validate_distances(fold["distances"], key[0], fold_label)
            _validate_automaton(fold["automaton"], states, fold_label)
            _validate_scores(fold["scores"], fold_label)

            fold_index[(key, model, material, seed)] = fold
            for score in fold["scores"]:
                score_index[(key, model, material, seed, str(score["predictor"]))] = score
        if fold_keys != EXPECTED_FOLDS:
            raise ValueError(f"configuration {key}: incomplete fold selection")
    if set(configs) != EXPECTED_CONFIGS:
        raise ValueError("experiment_grid.json does not contain the complete 54-configuration grid")
    return configs, config_order, fold_index, score_index


def _validate_comparison(
    frame: pd.DataFrame, fold_index: dict, score_index: dict
) -> None:
    if len(frame) != 54:
        raise ValueError(f"model_comparison.csv must contain 54 rows, found {len(frame)}")
    seen = set()
    for row in frame.itertuples(index=False):
        key = _comparison_key(row)
        if key != PRIMARY:
            raise ValueError("model_comparison.csv is not the primary configuration")
        identity = (key, str(row.model_type), str(row.material_type), int(row.held_out_seed))
        predictor = str(row.predictor)
        if identity + (predictor,) in seen:
            raise ValueError("model_comparison.csv has a duplicate score row")
        seen.add(identity + (predictor,))
        fold = fold_index.get(identity)
        score = score_index.get(identity + (predictor,))
        if fold is None or score is None:
            raise ValueError("model_comparison.csv references an absent experiment result")
        if int(row.n) != int(score["n"]):
            raise ValueError("model_comparison.csv n disagrees with the experiment grid")
        if not math.isclose(
            float(row.log_loss),
            _nan_to_none(score["log_loss"]),
            rel_tol=0.0,
            abs_tol=1e-12,
        ):
            raise ValueError("model_comparison.csv log loss disagrees with the grid")
        if not math.isclose(
            float(row.accuracy),
            _nan_to_none(score["accuracy"]),
            rel_tol=0.0,
            abs_tol=1e-12,
        ):
            raise ValueError("model_comparison.csv accuracy disagrees with the grid")
        if int(row.class_count) != len(set(fold["mapping"].values())):
            raise ValueError("model_comparison.csv class_count disagrees with the mapping")
        if int(row.retained_histories) != len(fold["mapping"]):
            raise ValueError("model_comparison.csv retained_histories disagrees with the mapping")


def _validate_sensitivity(
    frame: pd.DataFrame, fold_index: dict, score_index: dict
) -> None:
    if len(frame) != 54 * EXPECTED_RUNS * len(PREDICTORS):
        raise ValueError("sensitivity_results.csv row count differs from the grid")
    seen = set()
    for row in frame.itertuples(index=False):
        key = _comparison_key(row)
        identity = (key, str(row.model_type), str(row.material_type), int(row.held_out_seed))
        predictor = str(row.predictor)
        if identity + (predictor,) in seen:
            raise ValueError("sensitivity_results.csv has a duplicate score row")
        seen.add(identity + (predictor,))
        score = score_index.get(identity + (predictor,))
        if score is None:
            raise ValueError("sensitivity_results.csv references an absent experiment result")
        if int(row.n) != int(score["n"]):
            raise ValueError("sensitivity_results.csv n disagrees with the experiment grid")
        if not math.isclose(
            float(row.log_loss),
            _nan_to_none(score["log_loss"]),
            rel_tol=0.0,
            abs_tol=1e-12,
        ):
            raise ValueError("sensitivity_results.csv log loss disagrees with the grid")
        if not math.isclose(
            float(row.accuracy),
            _nan_to_none(score["accuracy"]),
            rel_tol=0.0,
            abs_tol=1e-12,
        ):
            raise ValueError("sensitivity_results.csv accuracy disagrees with the grid")


def _validate_stability(frame: pd.DataFrame, configs: dict) -> None:
    expected = len(EXPECTED_CONFIGS) * len(MODELS) * len(MATERIALS) * 3
    if len(frame) != expected:
        raise ValueError(f"stability.csv must contain {expected} rows, found {len(frame)}")
    seen = set()
    for row in frame.itertuples(index=False):
        key = _stability_key(row)
        if key not in configs:
            raise ValueError("stability.csv references an absent configuration")
        if str(row.model_type) not in MODELS or str(row.material_type) not in MATERIALS:
            raise ValueError("stability.csv references an unknown model/material")
        pair = str(row.pair)
        if pair not in {"0-1", "0-42", "1-42"}:
            raise ValueError(f"stability.csv has an invalid fold pair {pair!r}")
        identity = (key, str(row.model_type), str(row.material_type), pair)
        if identity in seen:
            raise ValueError("stability.csv has a duplicate fold-pair row")
        seen.add(identity)
        value = _nan_to_none(row.co_membership_jaccard)
        if value is not None and not 0.0 <= value <= 1.0:
            raise ValueError("stability.csv has an invalid Jaccard value")


def _validate_synthetic(frame: pd.DataFrame) -> None:
    controls = ("constant", "markov1", "second_order")
    if len(frame) != len(controls) * len(SEEDS) * len(PREDICTORS):
        raise ValueError("synthetic_validation.csv row count differs from the controls")
    seen = set()
    for row in frame.itertuples(index=False):
        control = str(row.control)
        if control not in controls:
            raise ValueError(f"synthetic_validation.csv has an unknown control {control!r}")
        if str(row.model_type) != "synthetic" or str(row.material_type) != control:
            raise ValueError("synthetic_validation.csv control metadata is inconsistent")
        if _comparison_key(row) != PRIMARY:
            raise ValueError("synthetic_validation.csv is not the primary configuration")
        predictor = str(row.predictor)
        identity = (control, int(row.held_out_seed), predictor)
        if predictor not in PREDICTORS or int(row.held_out_seed) not in SEEDS:
            raise ValueError("synthetic_validation.csv has an unknown seed or predictor")
        if identity in seen:
            raise ValueError("synthetic_validation.csv has a duplicate score row")
        seen.add(identity)
    if seen != {
        (control, seed, predictor)
        for control in controls
        for seed in SEEDS
        for predictor in PREDICTORS
    }:
        raise ValueError("synthetic_validation.csv is incomplete")


def _run_length_encode(symbols: list[str]) -> dict:
    encoded_symbols = []
    counts = []
    for symbol in symbols:
        if encoded_symbols and encoded_symbols[-1] == symbol:
            counts[-1] += 1
        else:
            encoded_symbols.append(symbol)
            counts.append(1)
    return {"symbols": encoded_symbols, "counts": counts}


def _score_fields(row) -> dict:
    sources = {}
    for label in SOURCE_LABELS:
        value = getattr(row, f"source_{label}")
        if not pd.isna(value):
            sources[label] = int(value)
    return {
        "n": int(row.n),
        "accuracy": _nan_to_none(row.accuracy),
        "logLoss": _nan_to_none(row.log_loss),
        "selfN": int(row.self_n),
        "selfAccuracy": _nan_to_none(row.self_accuracy),
        "selfLogLoss": _nan_to_none(row.self_log_loss),
        "changeN": int(row.change_n),
        "changeAccuracy": _nan_to_none(row.change_accuracy),
        "changeLogLoss": _nan_to_none(row.change_log_loss),
        "sources": sources,
        "fallbackRate": _nan_to_none(row.fallback_rate),
        "classCount": int(row.class_count),
        "retainedHistories": int(row.retained_histories),
        "mappedCoverage": _nan_to_none(row.mapped_coverage),
        "degenerateOneState": _nan_to_none(row.degenerate_one_state),
        "degenerateNoMappedHistory": _nan_to_none(row.degenerate_no_mapped_history),
    }


def _config_fields(row) -> dict:
    return {
        "k": int(row.k),
        "h": int(row.h),
        "threshold": float(row.threshold),
        "minCount": int(row.min_count),
        "alpha": float(row.alpha),
    }


def _fold_payload(fold: dict) -> dict:
    return {
        "model": str(fold["model_type"]),
        "material": str(fold["material_type"]),
        "heldOutSeed": int(fold["held_out_seed"]),
        "markovMatrix": [
            {
                "source": str(row["source"]),
                "target": str(row["target"]),
                "count": int(row["count"]),
                "probability": _nan_to_none(row["probability"]),
            }
            for row in sorted(
                fold["markov_matrix"], key=lambda item: (item["source"], item["target"])
            )
        ],
        "contexts": [
            {
                "history": [str(symbol) for symbol in row["history"]],
                "future": [str(symbol) for symbol in row["future"]],
                "probability": _nan_to_none(row["probability"]),
                "support": int(row["support"]),
            }
            for row in sorted(
                fold["contexts"],
                key=lambda item: (
                    "|".join(item["history"]),
                    "|".join(item["future"]),
                ),
            )
        ],
        "distances": [
            {
                "historyA": [str(symbol) for symbol in row["history_a"]],
                "historyB": [str(symbol) for symbol in row["history_b"]],
                "distance": _nan_to_none(row["distance"]),
            }
            for row in sorted(
                fold["distances"],
                key=lambda item: (
                    "|".join(item["history_a"]),
                    "|".join(item["history_b"]),
                ),
            )
        ],
        "mapping": {
            key: str(value) for key, value in sorted(fold["mapping"].items())
        },
        "automaton": [
            {
                "source": str(row["source"]),
                "symbol": str(row["symbol"]),
                "target": str(row["target"]),
                "count": int(row["count"]),
                "probability": _nan_to_none(row["probability"]),
            }
            for row in sorted(
                fold["automaton"],
                key=lambda item: (item["source"], item["symbol"], item["target"]),
            )
        ],
        "scores": [
            {
                "predictor": str(score["predictor"]),
                "n": int(score["n"]),
                "accuracy": _nan_to_none(score["accuracy"]),
                "logLoss": _nan_to_none(score["log_loss"]),
                "fallbackRate": _nan_to_none(score["fallback_rate"]),
                "sourceCounts": {
                    key: int(value)
                    for key, value in sorted(score["source_counts"].items())
                },
            }
            for score in sorted(
                fold["scores"],
                key=lambda item: PREDICTORS.index(str(item["predictor"])),
            )
        ],
    }


def build_interactive_data(repo_root: Path) -> dict:
    """Validate the committed artifacts and return the page payload."""
    repo_root = Path(repo_root)
    if not repo_root.is_dir():
        raise ValueError(f"repository root does not exist: {repo_root}")
    processed = repo_root / TEAM_DIR / "data" / "processed"

    sequences = _read_csv(
        processed / "clean_sequences.csv", SEQUENCE_COLUMNS, "clean_sequences.csv"
    )
    audit = _read_csv(processed / "data_audit.csv", AUDIT_COLUMNS, "data_audit.csv")
    comparison = _read_csv(
        processed / "model_comparison.csv",
        COMPARISON_COLUMNS,
        "model_comparison.csv",
    )
    sensitivity = _read_csv(
        processed / "sensitivity_results.csv",
        COMPARISON_COLUMNS,
        "sensitivity_results.csv",
    )
    stability = _read_csv(
        processed / "stability.csv", STABILITY_COLUMNS, "stability.csv"
    )
    synthetic = _read_csv(
        processed / "synthetic_validation.csv",
        SYNTHETIC_COLUMNS,
        "synthetic_validation.csv",
    )

    grid_path = processed / "experiment_grid.json"
    if not grid_path.is_file():
        raise ValueError(f"missing source file: {grid_path}")
    try:
        grid = json.loads(grid_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        raise ValueError(f"experiment_grid.json is not valid JSON: {error}") from error

    runs = _validate_runs(sequences)
    audit_rows = _validate_audit(audit, runs)
    configs, config_order, fold_index, score_index = _validate_grid(grid)
    _validate_comparison(comparison, fold_index, score_index)
    _validate_sensitivity(sensitivity, fold_index, score_index)
    _validate_stability(stability, configs)
    _validate_synthetic(synthetic)

    encoded_runs = {
        run_id: _run_length_encode(runs[run_id]["labels"])
        for run_id in sorted(runs)
    }
    audit_by_run = {row["runId"]: row for row in audit_rows}
    run_rows = [
        {
            "runId": run["runId"],
            "model": run["model"],
            "material": run["material"],
            "seed": run["seed"],
            "frames": run["frames"],
            "filteredChanges": audit_by_run[run["runId"]]["filteredChanges"],
        }
        for run in sorted(
            runs.values(), key=lambda item: (item["model"], item["material"], item["seed"])
        )
    ]

    config_payloads = []
    for key in sorted(config_order):
        config = configs[key]
        folds = sorted(
            config["folds"],
            key=lambda fold: (
                str(fold["model_type"]),
                str(fold["material_type"]),
                int(fold["held_out_seed"]),
            ),
        )
        config_payloads.append(
            {
                "k": key[0],
                "h": key[1],
                "threshold": key[2],
                "minCount": key[3],
                "alpha": key[4],
                "folds": [_fold_payload(fold) for fold in folds],
            }
        )

    comparison_rows = []
    for row in comparison.itertuples(index=False):
        comparison_rows.append(
            {
                "model": str(row.model_type),
                "material": str(row.material_type),
                "heldOutSeed": int(row.held_out_seed),
                "predictor": str(row.predictor),
                **_config_fields(row),
                **_score_fields(row),
            }
        )
    comparison_rows.sort(
        key=lambda row: (
            row["model"],
            row["material"],
            row["heldOutSeed"],
            PREDICTORS.index(row["predictor"]),
        )
    )

    sensitivity_rows = []
    for row in sensitivity.itertuples(index=False):
        sensitivity_rows.append(
            {
                "model": str(row.model_type),
                "material": str(row.material_type),
                "heldOutSeed": int(row.held_out_seed),
                "predictor": str(row.predictor),
                **_config_fields(row),
                **_score_fields(row),
            }
        )
    sensitivity_rows.sort(
        key=lambda row: (
            row["k"],
            row["h"],
            row["threshold"],
            row["minCount"],
            row["model"],
            row["material"],
            row["heldOutSeed"],
            PREDICTORS.index(row["predictor"]),
        )
    )

    stability_rows = [
        {
            "k": int(row.k),
            "h": int(row.h),
            "threshold": float(row.threshold),
            "minCount": int(row.min_count),
            "model": str(row.model_type),
            "material": str(row.material_type),
            "pair": str(row.pair),
            "jaccard": _nan_to_none(row.co_membership_jaccard),
        }
        for row in stability.itertuples(index=False)
    ]
    stability_rows.sort(
        key=lambda row: (
            row["k"],
            row["h"],
            row["threshold"],
            row["minCount"],
            row["model"],
            row["material"],
            row["pair"],
        )
    )

    synthetic_rows = []
    for row in synthetic.itertuples(index=False):
        synthetic_rows.append(
            {
                "control": str(row.control),
                "model": str(row.model_type),
                "material": str(row.material_type),
                "heldOutSeed": int(row.held_out_seed),
                "predictor": str(row.predictor),
                **_config_fields(row),
                **_score_fields(row),
            }
        )
    synthetic_rows.sort(
        key=lambda row: (
            row["control"],
            row["heldOutSeed"],
            PREDICTORS.index(row["predictor"]),
        )
    )

    payload = {
        "schemaVersion": 1,
        "provenance": {
            "team": 3,
            "generatedBy": "interactive/export_data.py",
            "sourceFiles": dict(SOURCE_FILES),
            "primaryTarget": "macrostate_filtered",
            "primaryConfiguration": {
                "k": PRIMARY[0],
                "h": PRIMARY[1],
                "threshold": PRIMARY[2],
                "minCount": PRIMARY[3],
                "alpha": PRIMARY[4],
            },
            "samplingIntervalS": SAMPLING_INTERVAL_S,
            "framesPerRun": EXPECTED_FRAMES,
            "runCount": EXPECTED_RUNS,
            "excludedRun": "The separate N=50 run is excluded from every fit, score, figure, selector, and aggregate.",
            "syntheticNote": "Synthetic controls are stored separately and are never pooled with real results.",
        },
        "alphabet": list(ALPHABET),
        "seeds": list(SEEDS),
        "models": list(MODELS),
        "materials": list(MATERIALS),
        "availability": {
            "heldOutSeeds": list(SEEDS),
            "configurations": [
                {
                    "k": key[0],
                    "h": key[1],
                    "threshold": key[2],
                    "minCount": key[3],
                    "alpha": key[4],
                }
                for key in sorted(config_order)
            ],
        },
        "encodedRuns": {
            "encoding": "run-length",
            "runs": encoded_runs,
        },
        "runs": run_rows,
        "audit": audit_rows,
        "configurations": config_payloads,
        "modelComparison": comparison_rows,
        "sensitivity": sensitivity_rows,
        "stability": stability_rows,
        "syntheticValidation": {
            "note": "Synthetic controls; never pooled with real experimental results.",
            "controls": ["constant", "markov1", "second_order"],
            "rows": synthetic_rows,
        },
    }
    return _json_ready(payload)


def replace_data_block(html: str, payload: dict) -> str:
    """Replace the single marked JSON block, preserving every other byte."""
    if not isinstance(html, str):
        raise TypeError("html must be a string")
    if html.count(BLOCK_START) != 1:
        raise ValueError("page must contain exactly one team3 data block")
    start = html.index(BLOCK_START) + len(BLOCK_START)
    end = html.find(BLOCK_END, start)
    if end == -1:
        raise ValueError("team3 data block is not closed")
    body = json.dumps(
        payload, allow_nan=False, separators=(",", ":"), ensure_ascii=False
    )
    # Keep the block closed where HTML tokenisation would otherwise reopen it.
    body = body.replace("</", "<\\/").replace("<!", "<\\u0021")
    return html[:start] + body + html[end:]


def main() -> None:
    repo_root = Path(__file__).resolve().parents[2]
    page = repo_root / TEAM_DIR / "interactive" / "index.html"
    if not page.is_file():
        raise ValueError(f"missing page to update: {page}")
    payload = build_interactive_data(repo_root)
    updated = replace_data_block(page.read_text(encoding="utf-8"), payload)
    temporary = page.with_name(page.name + ".tmp")
    temporary.write_text(updated, encoding="utf-8")
    temporary.replace(page)
    print(
        f"embedded {len(payload['runs'])} runs, "
        f"{len(payload['configurations'])} configurations, "
        f"{len(payload['sensitivity'])} sensitivity rows in {page} "
        f"({page.stat().st_size / 1e6:.1f} MB)"
    )


if __name__ == "__main__":
    main()
