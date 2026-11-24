"""Strict input-contract and audit tests for the Team 3 handoff data."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.pipeline import (
    DEFAULT_OUTPUT,
    SAMPLING_INTERVAL_S,
    audit_sequences,
    load_team3_sequences,
    main,
    run_sequences,
    validate_sequences,
)

TEAM_ROOT = Path(__file__).resolve().parents[1]
REAL_CSV = (
    TEAM_ROOT.parent
    / "team2_macrostates"
    / "data"
    / "processed"
    / "team3_macrostates.csv"
)

DT = SAMPLING_INTERVAL_S
ALPHABET = ("large_cluster", "loose_four_cluster", "tetra_like")
CANONICAL = {"vdw": "vdw_only", "dlvo": "dlvo_classic", "cl_retarded": "cl_retarded"}
COLUMNS = [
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
]


def _run_id(model: str = "vdw", a: str = "5.0e-21", seed: int = 0, n: int = 20) -> str:
    return f"{model}_A{a}_I100_N{n}_s{seed}"


def _material(a: str) -> str:
    return "PMBC" if a == "5.0e-21" else "fatty_acid"


def make_frame(runs) -> pd.DataFrame:
    """Build a small frame from ``(run_id, symbols[, overrides])`` tuples."""
    rows = []
    for item in runs:
        run_id, symbols = item[0], item[1]
        overrides = item[2] if len(item) > 2 else {}
        model_token, a = run_id.split("_A", 1)
        a = a.split("_", 1)[0]
        seed = overrides.get("seed", int(run_id.rsplit("_s", 1)[1]))
        model_type = overrides.get("model_type", CANONICAL[model_token])
        raw = overrides.get("raw", symbols)
        times = overrides.get(
            "times", [float((i + 1) * DT) for i in range(len(symbols))]
        )
        assert len(raw) == len(symbols) == len(times)
        for symbol, raw_symbol, time in zip(symbols, raw, times):
            rows.append(
                {
                    "run_id": run_id,
                    "seed": seed,
                    "time": time,
                    "macrostate_raw": raw_symbol,
                    "macrostate_filtered": symbol,
                    "model_type": model_type,
                    "material_type": overrides.get("material_type", _material(a)),
                    "A_H": overrides.get("A_H", a.replace(".0e", "e")),
                    "salt_mM": overrides.get("salt_mM", 100),
                    "noise": overrides.get("noise", "1e-16"),
                }
            )
    return pd.DataFrame(rows, columns=COLUMNS)


def full_fixture(frames: int = 2) -> pd.DataFrame:
    runs = []
    for model in ("vdw", "dlvo", "cl_retarded"):
        for a in ("5.0e-21", "5.0e-22"):
            for seed in (0, 1, 42):
                runs.append((_run_id(model, a, seed), ["large_cluster"] * frames))
    return make_frame(runs)


@pytest.fixture(scope="module")
def real_frame() -> pd.DataFrame:
    return load_team3_sequences(REAL_CSV)


# ---------------------------------------------------------------- loading


def test_real_loader_selects_only_the_18_fair_n20_runs(real_frame):
    assert len(real_frame) == 18_000
    assert real_frame["run_id"].nunique() == 18
    assert not real_frame["run_id"].str.contains("_N50_").any()
    assert set(real_frame["model_type"]) == {
        "vdw_only",
        "dlvo_classic",
        "cl_retarded",
    }
    assert set(real_frame["seed"]) == {0, 1, 42}
    assert set(real_frame["material_type"]) == {"PMBC", "fatty_acid"}
    assert (real_frame.groupby("run_id").size() == 1000).all()


def test_loader_output_is_ordered_by_run_and_time(real_frame):
    ordered = real_frame.sort_values(["run_id", "time"], kind="mergesort")
    pd.testing.assert_frame_equal(
        real_frame.reset_index(drop=True),
        ordered.reset_index(drop=True),
        check_dtype=False,
    )


def test_loader_excludes_n50_and_canonicalizes_model_aliases(tmp_path):
    path = tmp_path / "small.csv"
    frame = make_frame(
        [
            (_run_id("vdw", "5.0e-21", 0), ["large_cluster"] * 3),
            (_run_id("dlvo", "5.0e-22", 1), ["tetra_like"] * 3),
            (_run_id("cl_retarded", "5.0e-21", 42, n=50), ["large_cluster"] * 3),
        ]
    )
    frame.to_csv(path, index=False)

    loaded = load_team3_sequences(path)

    assert list(loaded["run_id"].unique()) == [
        _run_id("dlvo", "5.0e-22", 1),
        _run_id("vdw", "5.0e-21", 0),
    ]
    assert set(loaded["model_type"]) == {"vdw_only", "dlvo_classic"}
    assert len(loaded) == 6


def test_loader_rejects_malformed_run_ids(tmp_path):
    path = tmp_path / "bad.csv"
    frame = make_frame([(_run_id(), ["large_cluster"] * 2)])
    frame.loc[0, "run_id"] = "not-a-run-id"
    frame.to_csv(path, index=False)

    with pytest.raises(ValueError, match="run_id"):
        load_team3_sequences(path)


# ------------------------------------------------------------- validation


def test_real_ensemble_passes_strict_validation(real_frame):
    validate_sequences(real_frame)


def test_required_columns_are_pinned():
    frame = make_frame([(_run_id(), ["large_cluster"] * 2)]).drop(
        columns=["macrostate_filtered"]
    )
    with pytest.raises(ValueError, match="macrostate_filtered"):
        validate_sequences(frame, expected_frames=2, require_full_ensemble=False)


def test_duplicate_run_time_is_rejected():
    frame = make_frame([(_run_id(), ["large_cluster", "tetra_like", "tetra_like"])])
    frame.loc[1, "time"] = frame.loc[0, "time"]
    with pytest.raises(ValueError, match="strictly increasing|duplicate"):
        validate_sequences(frame, expected_frames=3, require_full_ensemble=False)


def test_non_monotonic_time_is_rejected():
    frame = make_frame([(_run_id(), ["large_cluster", "tetra_like", "tetra_like"])])
    frame["time"] = frame["time"].to_numpy()[::-1]
    with pytest.raises(ValueError, match="strictly increasing|sampling interval"):
        validate_sequences(frame, expected_frames=3, require_full_ensemble=False)


def test_wrong_sampling_interval_is_rejected():
    frame = make_frame(
        [
            (
                _run_id(),
                ["large_cluster"] * 4,
                {"times": [DT, 2 * DT, 3.2 * DT, 4.2 * DT]},
            )
        ]
    )
    with pytest.raises(ValueError, match="sampling interval"):
        validate_sequences(frame, expected_frames=4, require_full_ensemble=False)


def test_floating_point_noise_in_sampling_interval_is_tolerated():
    times = np.cumsum(np.full(4, DT)).tolist()
    frame = make_frame(
        [(_run_id(), ["large_cluster"] * 4, {"times": times})]
    )
    validate_sequences(frame, expected_frames=4, require_full_ensemble=False)


def test_inconsistent_within_run_metadata_is_rejected():
    frame = make_frame([(_run_id(), ["large_cluster", "tetra_like"])])
    frame.loc[1, "seed"] = 7
    with pytest.raises(ValueError, match="metadata|seed"):
        validate_sequences(frame, expected_frames=2, require_full_ensemble=False)


def test_run_id_and_metadata_must_agree():
    frame = make_frame(
        [
            (
                _run_id(seed=0),
                ["large_cluster"] * 2,
                {"seed": 42},
            )
        ]
    )
    with pytest.raises(ValueError, match="run_id|metadata|seed"):
        validate_sequences(frame, expected_frames=2, require_full_ensemble=False)


def test_material_must_not_be_reused_with_different_metadata():
    frame = make_frame(
        [
            (_run_id("vdw", "5.0e-21", 0), ["large_cluster"] * 2),
            (
                _run_id("vdw", "5.0e-22", 1),
                ["large_cluster"] * 2,
                {"material_type": "PMBC"},
            ),
        ]
    )
    with pytest.raises(ValueError, match="material"):
        validate_sequences(frame, expected_frames=2, require_full_ensemble=False)


def test_unknown_symbol_is_rejected():
    frame = make_frame([(_run_id(), ["large_cluster", "merged_label"])])
    with pytest.raises(ValueError, match="symbol|alphabet"):
        validate_sequences(frame, expected_frames=2, require_full_ensemble=False)


def test_missing_symbol_is_rejected():
    frame = make_frame([(_run_id(), ["large_cluster", None])])
    with pytest.raises(ValueError, match="missing"):
        validate_sequences(frame, expected_frames=2, require_full_ensemble=False)


def test_full_ensemble_requires_all_18_combinations():
    frame = full_fixture(frames=2)
    validate_sequences(frame, expected_frames=2)

    with pytest.raises(ValueError, match="18|combinations|ensemble"):
        validate_sequences(frame.iloc[:-2], expected_frames=2)


def test_full_ensemble_rejects_missing_combination():
    frame = full_fixture(frames=2)
    # Turn the final cl_retarded/fatty_acid/seed-42 run into a duplicate
    # vdw/PMBC/seed-0 run.
    target = _run_id("cl_retarded", "5.0e-22", 42)
    duplicate = _run_id("vdw", "5.0e-21", 0)
    mask = frame["run_id"] == target
    frame.loc[mask, "run_id"] = duplicate
    frame.loc[mask, "model_type"] = "vdw_only"
    frame.loc[mask, "material_type"] = "PMBC"
    frame.loc[mask, "A_H"] = "5e-21"
    with pytest.raises(ValueError):
        validate_sequences(frame, expected_frames=2)


def test_small_fixtures_can_skip_the_full_ensemble():
    frame = make_frame([(_run_id(), ["large_cluster", "tetra_like"])])
    validate_sequences(frame, expected_frames=2, require_full_ensemble=False)


def test_single_frame_run_has_unavailable_sampling_interval():
    frame = make_frame([(_run_id(), ["large_cluster"])])
    validate_sequences(frame, expected_frames=1, require_full_ensemble=False)

    audit = audit_sequences(frame)

    assert len(audit) == 1
    assert np.isnan(audit.loc[0, "sampling_interval_s"])
    assert np.isnan(audit.loc[0, "duration_s"])
    assert audit.loc[0, "frames"] == 1


# ----------------------------------------------------------------- audit


def test_real_audit_matches_the_pinned_counts(real_frame):
    audit = audit_sequences(real_frame)

    assert len(audit) == 18
    assert audit["frames"].sum() == 18_000
    assert audit["large_cluster"].sum() == 8_724
    assert audit["tetra_like"].sum() == 9_253
    assert audit["loose_four_cluster"].sum() == 23
    assert audit["filtered_changes"].sum() == 22
    assert audit["raw_changes"].sum() == 22
    assert audit["raw_filtered_differences"].sum() == 0
    assert np.allclose(audit["sampling_interval_s"], DT, rtol=1e-9, atol=1e-12)
    assert np.allclose(audit["duration_s"], 0.005, rtol=1e-9, atol=1e-12)

    dlvo = audit[audit["model_type"] == "dlvo_classic"]
    assert len(dlvo) == 6
    assert dlvo["constant"].all()
    assert audit["constant"].sum() == 6


def test_audit_reports_raw_and_filtered_changes_separately():
    frame = make_frame(
        [
            (
                _run_id(),
                ["large_cluster", "large_cluster", "tetra_like"],
                {"raw": ["large_cluster", "tetra_like", "large_cluster"]},
            )
        ]
    )
    audit = audit_sequences(frame)
    assert audit.loc[0, "filtered_changes"] == 1
    assert audit.loc[0, "raw_changes"] == 2
    assert audit.loc[0, "raw_filtered_differences"] == 2


# -------------------------------------------------------------- sequences


def test_real_run_sequences_are_independent_and_complete(real_frame):
    sequences = run_sequences(real_frame)

    assert len(sequences) == 18
    assert sum(len(seq) for seq in sequences.values()) == 18_000
    assert all(len(seq) == 1000 for seq in sequences.values())
    assert all(set(seq) <= set(ALPHABET) for seq in sequences.values())
    assert (
        sum(
            sum(left != right for left, right in zip(seq, seq[1:]))
            for seq in sequences.values()
        )
        == 22
    )

    first_id, second_id = sorted(sequences)[:2]
    first, second = sequences[first_id], sequences[second_id]
    assert first is not second
    second_before = list(second)
    first[0] = "mutated"
    assert second == second_before


def test_two_run_fixture_would_create_a_forbidden_cross_run_transition():
    first_id = _run_id("vdw", "5.0e-21", 0)
    second_id = _run_id("vdw", "5.0e-21", 1)
    frame = make_frame(
        [
            (first_id, ["large_cluster"] * 3),
            (second_id, ["tetra_like"] * 3),
        ]
    )

    sequences = run_sequences(frame)

    assert sequences[first_id] == ["large_cluster"] * 3
    assert sequences[second_id] == ["tetra_like"] * 3
    per_run_changes = sum(
        sum(left != right for left, right in zip(seq, seq[1:]))
        for seq in sequences.values()
    )
    assert per_run_changes == 0
    joined = sequences[first_id] + sequences[second_id]
    assert sum(left != right for left, right in zip(joined, joined[1:])) == 1


def test_run_sequences_rejects_missing_columns():
    frame = make_frame([(_run_id(), ["large_cluster"])])
    with pytest.raises(ValueError, match="absent"):
        run_sequences(frame, column="absent")


# ------------------------------------------------------------------- CLI


def test_default_output_is_beneath_the_team3_data_directory():
    assert DEFAULT_OUTPUT == TEAM_ROOT / "data" / "processed"


def test_cli_writes_all_processed_artifacts(tmp_path):
    main(["--input", str(REAL_CSV), "--output", str(tmp_path)])

    audit = pd.read_csv(tmp_path / "data_audit.csv")
    symbols = pd.read_csv(tmp_path / "symbol_map.csv")
    clean = pd.read_csv(tmp_path / "clean_sequences.csv")

    assert len(audit) == 18
    assert set(symbols["symbol"]) == set(ALPHABET)
    assert symbols["filtered_count"].sum() == 18_000
    assert len(clean) == 18_000
    assert not clean["run_id"].str.contains("_N50_").any()
    assert clean.groupby("run_id")["frame_index"].max().eq(999).all()
