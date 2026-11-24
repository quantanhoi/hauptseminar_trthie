"""Validated real-data input, audit, and independent-run extraction.

The Team 3 handoff CSV contains the fair N=20 ensemble plus one separate
N=50 run.  Only the 18 fair N=20 runs are analysed here.  Runs are kept as
independent sequences: nothing in this module concatenates them.
"""

from __future__ import annotations

import argparse
import json
import re
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from .baselines import (
    fit_global,
    fit_markov1,
    markov_transition_counts,
    predict_markov1,
)
from .epsilon_features import (
    estimate_future_counts,
    estimate_future_distributions,
    total_variation_distance,
)
from .epsilon_grouping import (
    aggregate_group_distributions,
    aggregate_group_supports,
    build_state_mapping,
    merge_histories_by_distance,
    predict_context,
    predict_epsilon,
)
from .epsilon_machine import epsilon_state_sequence, labelled_epsilon_transitions
from .evaluation import fallback_rate, prediction_metrics, split_self_change_metrics

TEAM_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = TEAM_ROOT.parent
DEFAULT_INPUT = (
    REPO_ROOT / "team2_macrostates" / "data" / "processed" / "team3_macrostates.csv"
)
DEFAULT_OUTPUT = TEAM_ROOT / "data" / "processed"

SAMPLING_INTERVAL_S = 5e-6
EXPECTED_FRAMES = 1000
SEEDS = (0, 1, 42)
MODELS = ("vdw_only", "dlvo_classic", "cl_retarded")
MATERIALS = ("PMBC", "fatty_acid")
ALPHABET = ("large_cluster", "loose_four_cluster", "tetra_like")

MODEL_ALIASES = {
    "vdw": "vdw_only",
    "vdw_only": "vdw_only",
    "dlvo": "dlvo_classic",
    "dlvo_classic": "dlvo_classic",
    "cl_retarded": "cl_retarded",
}

REQUIRED_COLUMNS = (
    "run_id",
    "seed",
    "time",
    "macrostate_raw",
    "macrostate_filtered",
    "model_type",
    "material_type",
    "A_H",
    "salt_mM",
    "noise",
)

RUN_PATTERN = re.compile(
    r"^(?P<model>vdw|dlvo|cl_retarded)"
    r"_A(?P<a>[0-9.eE+-]+)"
    r"_I(?P<salt>[0-9.eE+-]+)"
    r"_N(?P<n>\d+)"
    r"_s(?P<seed>\d+)$"
)


def _require_columns(frame: pd.DataFrame, columns=REQUIRED_COLUMNS) -> None:
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise ValueError(f"frame is missing required column(s): {', '.join(missing)}")


def _parse_run_ids(run_ids: pd.Series) -> pd.DataFrame:
    parsed = run_ids.astype(str).str.extract(RUN_PATTERN)
    bad = run_ids[parsed.isna().any(axis=1)].astype(str).unique().tolist()
    if bad:
        raise ValueError(
            "run_id does not match the expected "
            "<model>_A<A_H>_I<ionic>_N<particles>_s<seed> contract: "
            f"{bad[:5]}"
        )
    return parsed


def _canonical_models(values: pd.Series) -> pd.Series:
    mapped = values.astype(str).map(MODEL_ALIASES)
    unknown = values[mapped.isna()].astype(str).unique().tolist()
    if unknown:
        raise ValueError(f"unknown model_type value(s): {unknown}")
    return mapped


def load_team3_sequences(path: Path) -> pd.DataFrame:
    """Load only the fair N=20 runs, ordered by ``run_id, time``.

    The particle count in the run ID, not an inferred value, selects the
    ensemble.  The separate N=50 run is therefore excluded.  Model names are
    canonicalised to ``vdw_only``, ``dlvo_classic``, and ``cl_retarded``.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"input CSV does not exist: {path}")

    frame = pd.read_csv(path)
    _require_columns(frame)

    parsed = _parse_run_ids(frame["run_id"])
    particle_count = pd.to_numeric(parsed["n"], errors="raise").astype(int)
    keep = particle_count.eq(20).to_numpy()
    if not keep.any():
        raise ValueError("input CSV contains no N=20 runs")

    frame = frame.loc[keep].copy()
    frame["seed"] = pd.to_numeric(frame["seed"], errors="raise").astype(int)
    frame["time"] = pd.to_numeric(frame["time"], errors="raise")
    frame["model_type"] = _canonical_models(frame["model_type"])

    return frame.sort_values(["run_id", "time"], kind="mergesort").reset_index(
        drop=True
    )


def validate_sequences(
    frame: pd.DataFrame,
    expected_frames: int = EXPECTED_FRAMES,
    require_full_ensemble: bool = True,
) -> None:
    """Validate the handoff contract, raising ``ValueError`` on any violation.

    ``require_full_ensemble=False`` keeps small test fixtures usable while
    still enforcing frame count, metadata consistency, time order, the fixed
    sampling interval, and the fixed three-symbol alphabet.
    """
    if not isinstance(frame, pd.DataFrame):
        raise TypeError("frame must be a pandas.DataFrame")
    _require_columns(frame)
    if frame.empty:
        raise ValueError("frame is empty")
    if expected_frames < 1:
        raise ValueError("expected_frames must be positive")

    working = frame.copy()
    parsed = _parse_run_ids(working["run_id"])

    if working[list(REQUIRED_COLUMNS)].isna().any(axis=None):
        raise ValueError("required columns contain missing values")

    times = pd.to_numeric(working["time"], errors="coerce")
    if not np.isfinite(times).all():
        raise ValueError("time must be finite numeric values")
    working["time"] = times

    seeds = pd.to_numeric(working["seed"], errors="coerce")
    if not np.isfinite(seeds).all():
        raise ValueError("seed must be numeric")
    working["seed"] = seeds.astype(int)

    unknown_models = sorted(set(working["model_type"].astype(str)) - set(MODELS))
    if unknown_models:
        raise ValueError(
            "model_type must use canonical names "
            f"{MODELS}; found {unknown_models}"
        )

    for column in ("macrostate_filtered", "macrostate_raw"):
        unknown = sorted(set(working[column].astype(str)) - set(ALPHABET))
        if unknown:
            raise ValueError(
                f"{column} contains symbol(s) outside the fixed alphabet "
                f"{ALPHABET}: {unknown}"
            )

    # The run ID and the row metadata must describe the same experiment.
    contract_model = parsed["model"].map(MODEL_ALIASES).to_numpy()
    if not np.array_equal(contract_model, working["model_type"].to_numpy()):
        raise ValueError("run_id model token disagrees with model_type metadata")

    contract_seed = pd.to_numeric(parsed["seed"], errors="raise").astype(int)
    if not np.array_equal(contract_seed.to_numpy(), working["seed"].to_numpy()):
        raise ValueError("run_id seed token disagrees with seed metadata")

    contract_a = pd.to_numeric(parsed["a"], errors="raise").to_numpy(dtype=float)
    metadata_a = pd.to_numeric(working["A_H"], errors="raise").to_numpy(dtype=float)
    if not np.allclose(contract_a, metadata_a, rtol=1e-12, atol=0.0):
        raise ValueError("run_id A_H token disagrees with A_H metadata")

    contract_salt = pd.to_numeric(parsed["salt"], errors="raise").to_numpy(
        dtype=float
    )
    metadata_salt = pd.to_numeric(working["salt_mM"], errors="raise").to_numpy(
        dtype=float
    )
    if not np.allclose(contract_salt, metadata_salt, rtol=1e-12, atol=0.0):
        raise ValueError("run_id ionic-strength token disagrees with salt_mM metadata")

    if require_full_ensemble:
        particle_count = pd.to_numeric(parsed["n"], errors="raise").astype(int)
        if (particle_count != 20).any():
            raise ValueError("the full ensemble requires only N=20 runs")

    metadata_columns = (
        "seed",
        "model_type",
        "material_type",
        "A_H",
        "salt_mM",
        "noise",
    )
    for run_id, group in working.groupby("run_id", sort=True):
        if len(group) != expected_frames:
            raise ValueError(
                f"run {run_id!r} has {len(group)} frames; expected {expected_frames}"
            )
        for column in metadata_columns:
            if group[column].nunique(dropna=False) != 1:
                raise ValueError(
                    f"run {run_id!r} has inconsistent metadata in {column!r}"
                )

        run_times = group["time"].to_numpy(dtype=float)
        if len(run_times) > 1:
            diffs = np.diff(run_times)
            if np.any(diffs <= 0):
                raise ValueError(
                    f"run {run_id!r} time values must be strictly increasing "
                    "(duplicate or non-monotonic timestamps)"
                )
            if not np.allclose(
                diffs, SAMPLING_INTERVAL_S, rtol=1e-9, atol=1e-12
            ):
                raise ValueError(
                    f"run {run_id!r} sampling interval is not the fixed "
                    f"{SAMPLING_INTERVAL_S} s within floating-point tolerance"
                )

    # A physical condition must not silently collect different metadata.
    for material, group in working.groupby("material_type", sort=True):
        for column in ("A_H", "salt_mM", "noise"):
            if group[column].nunique(dropna=False) != 1:
                raise ValueError(
                    f"material {material!r} has inconsistent {column!r} metadata"
                )
    for a_h, group in working.groupby("A_H", sort=True):
        if group["material_type"].nunique(dropna=False) != 1:
            raise ValueError(
                f"A_H {a_h!r} is associated with multiple material types"
            )

    if require_full_ensemble:
        expected = {
            (model, material, seed)
            for model, material, seed in product(MODELS, MATERIALS, SEEDS)
        }
        actual = set(
            zip(
                working["model_type"],
                working["material_type"],
                working["seed"],
            )
        )
        if (
            len(working["run_id"].unique()) != 18
            or len(working) != 18 * expected_frames
            or actual != expected
        ):
            raise ValueError(
                "the full ensemble must contain exactly the 18 "
                "model/material/seed combinations "
                "(three models x two materials x seeds 0, 1, 42)"
            )


def audit_sequences(frame: pd.DataFrame) -> pd.DataFrame:
    """Return one audit row per run with metadata and state-change counts."""
    _require_columns(frame)
    if frame.empty:
        raise ValueError("frame is empty")

    working = frame.copy()
    working["time"] = pd.to_numeric(working["time"], errors="raise")
    for column in ("macrostate_filtered", "macrostate_raw"):
        unknown = sorted(set(working[column].astype(str)) - set(ALPHABET))
        if unknown:
            raise ValueError(
                f"{column} contains symbol(s) outside the fixed alphabet: {unknown}"
            )

    records = []
    for run_id, group in working.groupby("run_id", sort=True):
        group = group.sort_values("time", kind="mergesort")
        filtered = group["macrostate_filtered"].to_numpy()
        raw = group["macrostate_raw"].to_numpy()
        times = group["time"].to_numpy(dtype=float)

        if len(times) > 1:
            sampling_interval = float(np.median(np.diff(times)))
            # 1,000 frames at 5e-6 s each cover 5 ms; the sample timestamps
            # span 999 intervals, so report covered time rather than the gap.
            duration = float(len(times) * sampling_interval)
        else:
            # A single frame provides no interval evidence; keep it unavailable.
            sampling_interval = np.nan
            duration = np.nan

        filtered_changes = int(np.sum(filtered[1:] != filtered[:-1]))
        raw_changes = int(np.sum(raw[1:] != raw[:-1]))

        record = {
            "run_id": run_id,
            "seed": int(group["seed"].iloc[0]),
            "model_type": group["model_type"].iloc[0],
            "material_type": group["material_type"].iloc[0],
            "A_H": group["A_H"].iloc[0],
            "salt_mM": group["salt_mM"].iloc[0],
            "noise": group["noise"].iloc[0],
            "frames": len(group),
            "sampling_interval_s": sampling_interval,
            "duration_s": duration,
            "filtered_changes": filtered_changes,
            "raw_changes": raw_changes,
            "raw_filtered_differences": int(np.sum(raw != filtered)),
            "constant": filtered_changes == 0,
        }
        for symbol in ALPHABET:
            record[symbol] = int(np.sum(filtered == symbol))
        records.append(record)

    return pd.DataFrame(records)


def run_sequences(
    frame: pd.DataFrame, column: str = "macrostate_filtered"
) -> dict[str, list[str]]:
    """Return one independent ordered symbol list per run.

    Each list is freshly constructed and truncated at its own run boundary;
    no history, transition, or prediction ever crosses runs.
    """
    if column not in frame.columns:
        raise ValueError(f"frame is missing required column {column!r}")

    sequences: dict[str, list[str]] = {}
    for run_id, group in frame.groupby("run_id", sort=True):
        group = group.sort_values("time", kind="mergesort")
        values = group[column]
        if values.isna().any():
            raise ValueError(f"run {run_id!r} contains missing {column!r} values")
        unknown = sorted(set(values.astype(str)) - set(ALPHABET))
        if unknown:
            raise ValueError(
                f"run {run_id!r} contains symbol(s) outside the fixed alphabet: "
                f"{unknown}"
            )
        sequences[str(run_id)] = values.astype(str).tolist()
    return sequences


def write_processed(
    frame: pd.DataFrame, output_dir: Path = DEFAULT_OUTPUT
) -> pd.DataFrame:
    """Validate ``frame`` and write the three Task-1 processed CSV artifacts."""
    validate_sequences(frame)

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    audit = audit_sequences(frame)
    audit.to_csv(output_dir / "data_audit.csv", index=False)

    symbol_map = pd.DataFrame(
        {
            "symbol_id": range(len(ALPHABET)),
            "symbol": list(ALPHABET),
            "filtered_count": [
                int((frame["macrostate_filtered"] == symbol).sum())
                for symbol in ALPHABET
            ],
            "raw_count": [
                int((frame["macrostate_raw"] == symbol).sum())
                for symbol in ALPHABET
            ],
        }
    )
    symbol_map.to_csv(output_dir / "symbol_map.csv", index=False)

    clean = frame.copy()
    clean["time"] = pd.to_numeric(clean["time"], errors="raise")
    clean = clean.sort_values(["run_id", "time"], kind="mergesort")
    clean["frame_index"] = clean.groupby("run_id", sort=False).cumcount()
    clean = clean.rename(columns={"time": "time_s"})[
        [
            "run_id",
            "seed",
            "model_type",
            "material_type",
            "A_H",
            "salt_mM",
            "noise",
            "frame_index",
            "time_s",
            "macrostate_raw",
            "macrostate_filtered",
        ]
    ]
    clean.to_csv(output_dir / "clean_sequences.csv", index=False)

    return audit


# ---------------------------------------------------------------------------
# Task 6: leave-one-seed-out experiment, sensitivity, and deliverables
# ---------------------------------------------------------------------------

GRID_KS = (1, 2, 3)
GRID_HS = (1, 2)
GRID_THRESHOLDS = (0.05, 0.10, 0.20)
GRID_MIN_COUNTS = (2, 5, 10)
GRID_ALPHA = 0.5

PREDICTORS = ("markov1", "context", "epsilon")

MC_COLUMNS = [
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
]


def _join(symbols) -> str:
    """Serialize a history/future tuple as a pipe-joined string."""
    return "|".join(symbols)


def _run_meta(frame: pd.DataFrame) -> dict[str, tuple[str, str, int]]:
    """Map every run id to ``(model_type, material_type, seed)``."""
    meta: dict[str, tuple[str, str, int]] = {}
    for run_id, group in frame.groupby("run_id", sort=False):
        meta[str(run_id)] = (
            str(group["model_type"].iloc[0]),
            str(group["material_type"].iloc[0]),
            int(group["seed"].iloc[0]),
        )
    return meta


def _fit_fold(
    train_sequences: list[list[str]],
    k: int,
    h: int,
    threshold: float,
    min_count: int,
    alpha: float,
) -> dict:
    """Fit one leave-one-seed-out fold and return every fitted artifact."""
    alphabet = list(ALPHABET)
    counts = estimate_future_counts(train_sequences, k, h)
    distributions = estimate_future_distributions(counts, min_count)
    supports = {
        history: sum(counter.values())
        for history, counter in counts.items()
        if history in distributions
    }
    groups = merge_histories_by_distance(distributions, supports, threshold)
    return {
        "global": fit_global(train_sequences, alphabet, alpha),
        "markov": fit_markov1(train_sequences, alphabet, alpha),
        "markov_counts": markov_transition_counts(train_sequences),
        "counts": counts,
        "distributions": distributions,
        "supports": supports,
        "groups": groups,
        "mapping": build_state_mapping(groups),
        "class_distributions": aggregate_group_distributions(groups, counts),
        "class_supports": aggregate_group_supports(groups, counts),
    }


def _evaluate_fold(
    fit: dict, test_sequence: list[str], k: int, h: int, alpha: float
) -> dict:
    """Score all three predictors on identical eligible held-out positions."""
    alphabet = list(ALPHABET)
    eligible = list(range(k, len(test_sequence) - h + 1))
    markov_preds: list[tuple[int, dict, str]] = []
    context_preds: list[tuple[int, dict, str]] = []
    epsilon_preds: list[tuple[int, dict, str]] = []
    mapped = 0
    for t in eligible:
        history = tuple(test_sequence[t - k : t])
        if history in fit["mapping"]:
            mapped += 1
        markov_preds.append(
            (t, *predict_markov1(fit["markov"], test_sequence[t - 1], fit["global"]))
        )
        context_preds.append(
            (
                t,
                *predict_context(
                    history,
                    fit["distributions"],
                    fit["supports"],
                    fit["markov"],
                    fit["global"],
                    alphabet,
                    alpha,
                ),
            )
        )
        epsilon_preds.append(
            (
                t,
                *predict_epsilon(
                    history,
                    fit["mapping"],
                    fit["class_distributions"],
                    fit["class_supports"],
                    fit["markov"],
                    fit["global"],
                    alphabet,
                    alpha,
                ),
            )
        )

    n = len(eligible)
    result: dict = {
        "n": n,
        "mapped": mapped,
        "class_count": len(fit["mapping"]),
        "retained_histories": len(fit["distributions"]),
        "mapped_coverage": mapped / n if n else None,
    }
    for name, preds, primary in (
        ("markov1", markov_preds, "markov1"),
        ("context", context_preds, "context"),
        ("epsilon", epsilon_preds, "epsilon"),
    ):
        samples = [(test_sequence[t], dist, source) for t, dist, source in preds]
        metrics = prediction_metrics(samples)
        split = split_self_change_metrics(test_sequence, preds)
        result[name] = {
            "n": metrics["n"],
            "accuracy": metrics["accuracy"],
            "log_loss": metrics["log_loss"],
            "source_counts": metrics["source_counts"],
            "fallback_rate": fallback_rate(
                metrics["source_counts"], metrics["n"], primary
            ),
            "self": split["self"],
            "change": split["change"],
        }
    return result


def _folds(
    frame: pd.DataFrame,
    k: int,
    h: int,
    threshold: float,
    min_count: int,
    alpha: float,
) -> list[dict]:
    """Fit and evaluate every leave-one-seed-out fold in ``frame``."""
    sequences = run_sequences(frame)
    meta = _run_meta(frame)
    groups: dict[tuple[str, str], list[str]] = {}
    for rid in sequences:
        groups.setdefault(meta[rid][:2], []).append(rid)

    records: list[dict] = []
    for (model, material), rids in sorted(groups.items()):
        rids_sorted = sorted(rids, key=lambda r: meta[r][2])
        for rid in rids_sorted:
            held_seed = meta[rid][2]
            train_ids = [r for r in rids_sorted if meta[r][2] != held_seed]
            train_sequences = [sequences[r] for r in train_ids]
            fit = _fit_fold(train_sequences, k, h, threshold, min_count, alpha)
            records.append(
                {
                    "model_type": model,
                    "material_type": material,
                    "held_out_seed": held_seed,
                    "train_ids": train_ids,
                    "test_id": rid,
                    "train_sequences": train_sequences,
                    "test_sequence": sequences[rid],
                    "fit": fit,
                    "scores": _evaluate_fold(fit, sequences[rid], k, h, alpha),
                }
            )
    return records


def _comparison_row(
    record: dict, predictor: str, k: int, h: int, threshold: float,
    min_count: int, alpha: float,
) -> dict:
    """Flatten one fold/predictor into a ``model_comparison`` row."""
    scores = record["scores"]
    p = scores[predictor]
    return {
        "model_type": record["model_type"],
        "material_type": record["material_type"],
        "held_out_seed": record["held_out_seed"],
        "predictor": predictor,
        "k": k,
        "h": h,
        "threshold": threshold,
        "min_count": min_count,
        "alpha": alpha,
        "n": p["n"],
        "accuracy": p["accuracy"],
        "log_loss": p["log_loss"],
        "self_n": p["self"]["n"],
        "self_accuracy": p["self"]["accuracy"],
        "self_log_loss": p["self"]["log_loss"],
        "change_n": p["change"]["n"],
        "change_accuracy": p["change"]["accuracy"],
        "change_log_loss": p["change"]["log_loss"],
        "source_markov1": p["source_counts"].get("markov1", 0),
        "source_global": p["source_counts"].get("global", 0),
        "source_context": p["source_counts"].get("context", 0),
        "source_epsilon": p["source_counts"].get("epsilon", 0),
        "fallback_rate": p["fallback_rate"],
        "class_count": scores["class_count"],
        "retained_histories": scores["retained_histories"],
        "mapped_coverage": scores["mapped_coverage"],
        "degenerate_one_state": scores["class_count"] == 1,
        "degenerate_no_mapped_history": scores["retained_histories"] == 0,
    }


def _fold_prefix(
    record: dict, k: int, h: int, threshold: float, min_count: int, alpha: float
) -> dict:
    return {
        "model_type": record["model_type"],
        "material_type": record["material_type"],
        "held_out_seed": record["held_out_seed"],
        "k": k,
        "h": h,
        "threshold": threshold,
        "min_count": min_count,
        "alpha": alpha,
    }


def run_experiment(
    frame: pd.DataFrame,
    k: int = 2,
    h: int = 1,
    threshold: float = 0.1,
    min_count: int = 5,
    alpha: float = 0.5,
) -> dict[str, pd.DataFrame]:
    """Fit within each model/material group on two seeds, evaluate the third.

    Returns DataFrames keyed by ``model_comparison``, ``markov_matrices``,
    ``context_distributions``, ``context_distances``, ``history_state_mapping``,
    ``epsilon_states``, ``epsilon_transitions``, and ``epsilon_state_sequence``.
    """
    records = _folds(frame, k, h, threshold, min_count, alpha)

    comparison_rows = [
        _comparison_row(record, predictor, k, h, threshold, min_count, alpha)
        for record in records
        for predictor in PREDICTORS
    ]

    markov_rows: list[dict] = []
    context_dist_rows: list[dict] = []
    context_distance_rows: list[dict] = []
    mapping_rows: list[dict] = []
    state_rows: list[dict] = []
    transition_rows: list[dict] = []
    sequence_rows: list[dict] = []

    for record in records:
        prefix = _fold_prefix(record, k, h, threshold, min_count, alpha)
        fit = record["fit"]

        for source in sorted(fit["markov_counts"]):
            probability_row = fit["markov"][source]
            for target in ALPHABET:
                markov_rows.append(
                    {
                        **prefix,
                        "source": source,
                        "target": target,
                        "count": fit["markov_counts"][source].get(target, 0),
                        "probability": probability_row[target],
                    }
                )

        for history in sorted(fit["distributions"]):
            support = fit["supports"][history]
            for future in sorted(fit["distributions"][history]):
                context_dist_rows.append(
                    {
                        **prefix,
                        "history": _join(history),
                        "future": _join(future),
                        "probability": fit["distributions"][history][future],
                        "support": support,
                    }
                )

        histories = sorted(fit["distributions"])
        for i, history_a in enumerate(histories):
            for history_b in histories[i + 1 :]:
                context_distance_rows.append(
                    {
                        **prefix,
                        "history_a": _join(history_a),
                        "history_b": _join(history_b),
                        "distance": total_variation_distance(
                            fit["distributions"][history_a],
                            fit["distributions"][history_b],
                        ),
                    }
                )

        for history in sorted(fit["mapping"]):
            mapping_rows.append(
                {
                    **prefix,
                    "history": _join(history),
                    "state": fit["mapping"][history],
                    "support": fit["supports"][history],
                }
            )

        for index, group in enumerate(fit["groups"]):
            state = f"E{index}"
            support = fit["class_supports"].get(state)
            for future in sorted(fit["class_distributions"].get(state, {})):
                state_rows.append(
                    {
                        **prefix,
                        "state": state,
                        "member_count": len(group),
                        "support": support,
                        "future": _join(future),
                        "probability": fit["class_distributions"][state][future],
                    }
                )

        for row in labelled_epsilon_transitions(
            record["train_sequences"], k, fit["mapping"]
        ).itertuples(index=False, name=None):
            transition_rows.append(
                {
                    **prefix,
                    "source": row[0],
                    "symbol": row[1],
                    "target": row[2],
                    "count": row[3],
                    "probability": row[4],
                }
            )

        for row in epsilon_state_sequence(
            record["test_sequence"], k, fit["mapping"]
        ).itertuples(index=False, name=None):
            sequence_rows.append(
                {
                    **prefix,
                    "run_id": record["test_id"],
                    "index": row[0],
                    "history": _join(row[1]),
                    "state": row[2],
                    "symbol": row[3],
                    "mapped": row[4],
                }
            )

    return {
        "model_comparison": pd.DataFrame(comparison_rows, columns=MC_COLUMNS),
        "markov_matrices": pd.DataFrame(markov_rows),
        "context_distributions": pd.DataFrame(context_dist_rows),
        "context_distances": pd.DataFrame(context_distance_rows),
        "history_state_mapping": pd.DataFrame(mapping_rows),
        "epsilon_states": pd.DataFrame(state_rows),
        "epsilon_transitions": pd.DataFrame(transition_rows),
        "epsilon_state_sequence": pd.DataFrame(sequence_rows),
    }


def co_membership_jaccard(mapping_a: dict, mapping_b: dict) -> float | None:
    """Co-membership Jaccard over unordered pairs of shared histories.

    ``same_class_in_both / same_class_in_either`` is insensitive to renamed
    ``E`` labels.  Returns ``None`` (unavailable) when fewer than two histories
    are shared or neither mapping joins any shared pair.
    """
    shared = [history for history in mapping_a if history in mapping_b]
    if len(shared) < 2:
        return None
    same_in_both = 0
    same_in_either = 0
    for i in range(len(shared)):
        for j in range(i + 1, len(shared)):
            a_same = mapping_a[shared[i]] == mapping_a[shared[j]]
            b_same = mapping_b[shared[i]] == mapping_b[shared[j]]
            same_in_both += a_same and b_same
            same_in_either += a_same or b_same
    if same_in_either == 0:
        return None
    return same_in_both / same_in_either


def run_sensitivity_grid(frame: pd.DataFrame) -> pd.DataFrame:
    """Evaluate every Cartesian-grid configuration of the fixed sensitivity grid."""
    rows: list[dict] = []
    for k in GRID_KS:
        for h in GRID_HS:
            for threshold in GRID_THRESHOLDS:
                for min_count in GRID_MIN_COUNTS:
                    for record in _folds(frame, k, h, threshold, min_count, GRID_ALPHA):
                        for predictor in PREDICTORS:
                            rows.append(
                                _comparison_row(
                                    record, predictor, k, h, threshold, min_count,
                                    GRID_ALPHA,
                                )
                            )
    return pd.DataFrame(rows, columns=MC_COLUMNS)


def stability_summary(frame: pd.DataFrame) -> pd.DataFrame:
    """Co-membership Jaccard for every fold pair of every grid configuration."""
    rows: list[dict] = []
    for k in GRID_KS:
        for h in GRID_HS:
            for threshold in GRID_THRESHOLDS:
                for min_count in GRID_MIN_COUNTS:
                    by_group: dict[tuple[str, str], dict[int, dict]] = {}
                    for record in _folds(frame, k, h, threshold, min_count, GRID_ALPHA):
                        by_group.setdefault(
                            (record["model_type"], record["material_type"]), {}
                        )[record["held_out_seed"]] = record["fit"]["mapping"]
                    for (model, material), seed_maps in sorted(by_group.items()):
                        seeds = sorted(seed_maps)
                        for i in range(len(seeds)):
                            for j in range(i + 1, len(seeds)):
                                a, b = seeds[i], seeds[j]
                                rows.append(
                                    {
                                        "k": k,
                                        "h": h,
                                        "threshold": threshold,
                                        "min_count": min_count,
                                        "model_type": model,
                                        "material_type": material,
                                        "pair": f"{a}-{b}",
                                        "co_membership_jaccard": co_membership_jaccard(
                                            seed_maps[a], seed_maps[b]
                                        ),
                                    }
                                )
    return pd.DataFrame(rows)


def synthetic_controls() -> dict[str, pd.DataFrame]:
    """Three synthetic controls, each three independent 1,000-frame runs.

    Constant, first-order Markov, and second-order sequences use the real
    three-symbol alphabet so every downstream function sees the same fixed
    alphabet.  They are keyed by control name and never mixed with real data.
    """
    frames: dict[str, pd.DataFrame] = {}
    for control, generator in (
        ("constant", _constant_sequence),
        ("markov1", _markov1_sequence),
        ("second_order", _second_order_sequence),
    ):
        runs = []
        for seed in SEEDS:
            symbols = generator(seed)
            run_id = f"synthetic_{control}_N20_s{seed}"
            times = [float((i + 1) * SAMPLING_INTERVAL_S) for i in range(len(symbols))]
            for symbol, time in zip(symbols, times):
                runs.append(
                    {
                        "run_id": run_id,
                        "seed": seed,
                        "time": time,
                        "macrostate_raw": symbol,
                        "macrostate_filtered": symbol,
                        "model_type": "synthetic",
                        "material_type": control,
                        "A_H": "0.0",
                        "salt_mM": 0,
                        "noise": "0.0",
                    }
                )
        frames[control] = pd.DataFrame(runs, columns=list(REQUIRED_COLUMNS))
    return frames


def _constant_sequence(seed: int) -> list[str]:
    return [ALPHABET[0]] * EXPECTED_FRAMES


def _markov1_sequence(seed: int) -> list[str]:
    # A pure first-order chain: P(next | current) only, no higher-order memory.
    rng = np.random.default_rng(seed)
    transition = {
        ALPHABET[0]: {ALPHABET[0]: 0.90, ALPHABET[1]: 0.05, ALPHABET[2]: 0.05},
        ALPHABET[1]: {ALPHABET[0]: 0.50, ALPHABET[1]: 0.45, ALPHABET[2]: 0.05},
        ALPHABET[2]: {ALPHABET[0]: 0.05, ALPHABET[1]: 0.05, ALPHABET[2]: 0.90},
    }
    symbols = [ALPHABET[0]]
    for _ in range(EXPECTED_FRAMES - 1):
        row = transition[symbols[-1]]
        symbols.append(ALPHABET[int(rng.choice(len(ALPHABET), p=list(row.values())))])
    return symbols


def _second_order_sequence(seed: int) -> list[str]:
    # X_t = XOR(X_{t-2}, X_{t-1}) over {A, B}: the first-order conditional after
    # B is uniform (50/50) while the second-order conditional is deterministic,
    # so only a k=2 model can recover the structure.
    a, b = ALPHABET[0], ALPHABET[2]
    symbols = [a, b]
    for _ in range(EXPECTED_FRAMES - 2):
        symbols.append(a if symbols[-1] == symbols[-2] else b)
    return symbols


def build_experiment_grid(frame: pd.DataFrame) -> dict:
    """Per-configuration, per-held-out-seed JSON payload for the exporter."""
    configs: list[dict] = []
    for k in GRID_KS:
        for h in GRID_HS:
            for threshold in GRID_THRESHOLDS:
                for min_count in GRID_MIN_COUNTS:
                    fold_payloads: list[dict] = []
                    for record in _folds(frame, k, h, threshold, min_count, GRID_ALPHA):
                        fit = record["fit"]
                        markov_matrix = [
                            {
                                "source": source,
                                "target": target,
                                "count": int(
                                    fit["markov_counts"][source].get(target, 0)
                                ),
                                "probability": fit["markov"][source][target],
                            }
                            for source in sorted(fit["markov_counts"])
                            for target in ALPHABET
                        ]
                        contexts = [
                            {
                                "history": list(history),
                                "future": list(future),
                                "probability": fit["distributions"][history][future],
                                "support": fit["supports"][history],
                            }
                            for history in sorted(fit["distributions"])
                            for future in sorted(fit["distributions"][history])
                        ]
                        histories = sorted(fit["distributions"])
                        distances = [
                            {
                                "history_a": list(history_a),
                                "history_b": list(history_b),
                                "distance": total_variation_distance(
                                    fit["distributions"][history_a],
                                    fit["distributions"][history_b],
                                ),
                            }
                            for i, history_a in enumerate(histories)
                            for history_b in histories[i + 1 :]
                        ]
                        automaton = [
                            {
                                "source": row[0],
                                "symbol": row[1],
                                "target": row[2],
                                "count": row[3],
                                "probability": row[4],
                            }
                            for row in labelled_epsilon_transitions(
                                record["train_sequences"], k, fit["mapping"]
                            ).itertuples(index=False, name=None)
                        ]
                        scores = [
                            {
                                "predictor": predictor,
                                "n": record["scores"][predictor]["n"],
                                "accuracy": record["scores"][predictor]["accuracy"],
                                "log_loss": record["scores"][predictor]["log_loss"],
                                "fallback_rate": record["scores"][predictor][
                                    "fallback_rate"
                                ],
                                "source_counts": record["scores"][predictor][
                                    "source_counts"
                                ],
                            }
                            for predictor in PREDICTORS
                        ]
                        fold_payloads.append(
                            {
                                "model_type": record["model_type"],
                                "material_type": record["material_type"],
                                "held_out_seed": record["held_out_seed"],
                                "markov_matrix": markov_matrix,
                                "contexts": contexts,
                                "distances": distances,
                                "mapping": {
                                    _join(history): fit["mapping"][history]
                                    for history in sorted(fit["mapping"])
                                },
                                "automaton": automaton,
                                "scores": scores,
                            }
                        )
                    configs.append(
                        {
                            "k": k,
                            "h": h,
                            "threshold": threshold,
                            "min_count": min_count,
                            "alpha": GRID_ALPHA,
                            "folds": fold_payloads,
                        }
                    )
    return {
        "schema_version": 1,
        "alphabet": list(ALPHABET),
        "seeds": list(SEEDS),
        "configs": configs,
    }


def write_experiment_artifacts(
    frame: pd.DataFrame,
    output_dir: Path = DEFAULT_OUTPUT,
    figures_dir: Path | None = None,
) -> dict:
    """Run the primary experiment, sensitivity grid, and synthetic controls,
    then write every Task-6 CSV, JSON, and figure artifact."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    if figures_dir is None:
        figures_dir = TEAM_ROOT / "figures"
    figures_dir = Path(figures_dir)
    figures_dir.mkdir(parents=True, exist_ok=True)

    primary = run_experiment(frame)
    for name, table in primary.items():
        table.to_csv(output_dir / f"{name}.csv", index=False)

    sensitivity = run_sensitivity_grid(frame)
    sensitivity.to_csv(output_dir / "sensitivity_results.csv", index=False)

    stability = stability_summary(frame)
    stability.to_csv(output_dir / "stability.csv", index=False)

    synthetic_parts = []
    for control, control_frame in synthetic_controls().items():
        part = run_experiment(control_frame)["model_comparison"].copy()
        part.insert(0, "control", control)
        synthetic_parts.append(part)
    synthetic = pd.concat(synthetic_parts, ignore_index=True)
    synthetic.to_csv(output_dir / "synthetic_validation.csv", index=False)

    with open(output_dir / "experiment_grid.json", "w", encoding="utf-8") as handle:
        json.dump(build_experiment_grid(frame), handle, allow_nan=False, indent=2)

    from . import visualization

    figure_paths = visualization.generate_figures(
        frame, primary, sensitivity, stability, synthetic, figures_dir
    )

    return {
        "comparison_rows": len(primary["model_comparison"]),
        "sensitivity_rows": len(sensitivity),
        "stability_rows": len(stability),
        "synthetic_rows": len(synthetic),
        "figures": figure_paths,
    }


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Validate the Team 3 handoff CSV and write processed artifacts."
    )
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--figures", type=Path, default=None)
    parser.add_argument(
        "--experiment",
        action="store_true",
        help="also run the Task 6 experiment, sensitivity grid, synthetic "
        "controls, and write every CSV/JSON/figure artifact",
    )
    args = parser.parse_args(argv)

    frame = load_team3_sequences(args.input)
    audit = write_processed(frame, args.output)
    changes = int(audit["filtered_changes"].sum())
    print(
        f"Validated {len(audit)} runs / {len(frame)} frames "
        f"({changes} filtered changes) -> {args.output}"
    )

    if args.experiment:
        summary = write_experiment_artifacts(frame, args.output, args.figures)
        print(
            f"Experiment: {summary['comparison_rows']} comparison rows, "
            f"{summary['sensitivity_rows']} sensitivity rows, "
            f"{summary['stability_rows']} stability rows, "
            f"{summary['synthetic_rows']} synthetic rows -> {args.output}"
        )


if __name__ == "__main__":
    main()
