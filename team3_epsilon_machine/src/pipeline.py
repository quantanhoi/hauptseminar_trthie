"""Validated real-data input, audit, and independent-run extraction.

The Team 3 handoff CSV contains the fair N=20 ensemble plus one separate
N=50 run.  Only the 18 fair N=20 runs are analysed here.  Runs are kept as
independent sequences: nothing in this module concatenates them.
"""

from __future__ import annotations

import argparse
import re
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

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


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Validate the Team 3 handoff CSV and write processed artifacts."
    )
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args(argv)

    frame = load_team3_sequences(args.input)
    audit = write_processed(frame, args.output)
    changes = int(audit["filtered_changes"].sum())
    print(
        f"Validated {len(audit)} runs / {len(frame)} frames "
        f"({changes} filtered changes) -> {args.output}"
    )


if __name__ == "__main__":
    main()
