# Team 3 ε-Machine Experiment

Approximate an ε-machine from Team 2's real meso-graph macrostate sequences and
compare it fairly with Markov-1 and finite-context baselines. Python is the
authoritative implementation; the interactive page only renders precomputed
results.

## Input and fixed scope

Primary input (read-only):

```
../team2_macrostates/data/processed/team3_macrostates.csv
```

The handoff contains 19 N=20/N=50 runs. This project uses exactly the 18 fair
N=20 runs:

- models `vdw_only`, `dlvo_classic`, `cl_retarded` (canonicalised from
  `vdw`, `dlvo`, `cl_retarded`),
- materials `PMBC` and `fatty_acid`,
- seeds `{0, 1, 42}`,
- 1,000 frames per run, 18,000 rows total.

The separate N=50 run is excluded from every analysis. The primary target is
`macrostate_filtered`; `macrostate_raw` is retained for audit. The fixed
three-symbol alphabet is `large_cluster`, `loose_four_cluster`,
`tetra_like`; the rare label is never merged or dropped.

Samples are fixed at a `5e-6` s interval (200,000 frames/s), validated within
floating-point tolerance. No resampling is performed. A 1,000-frame run covers
5 ms. Runs are always kept independent: histories, transitions, and predictions
never cross a run boundary.

Current fair-data audit, pinned by tests: 18,000 frames; `large_cluster=8724`,
`tetra_like=9253`, `loose_four_cluster=23`; 22 within-run filtered state
changes; all six DLVO runs are constant. Raw and filtered labels currently
coincide, so the raw/filtered difference count is zero.

## Local environment

From `team3_epsilon_machine/`:

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r requirements.txt
```

## Validate the data and write processed artifacts

```bash
.venv/bin/python -m src.pipeline
```

This validates the full ensemble and writes:

- `data/processed/data_audit.csv` — one row per run with metadata, frame count,
  sampling interval, covered duration, state counts, filtered/raw change
  counts, raw/filtered differences, and a constant-run flag.
- `data/processed/symbol_map.csv` — the three stable symbol IDs and their
  filtered/raw counts.
- `data/processed/clean_sequences.csv` — tidy long-form sequences with
  `frame_index` starting at 0 and `time_s` in seconds.

Missing evidence (for example a sampling interval for a one-frame fixture) is
written as an unavailable value, never as a measured zero.

Use `--input` and `--output` to override the default paths.

## Tests

```bash
.venv/bin/python -m pytest tests/test_pipeline.py -q
.venv/bin/python -m pytest -q
```

The focused tests include small fixtures validated with
`require_full_ensemble=False` plus the strict real CSV. They pin run selection,
canonical model names, required columns, duplicate/non-monotonic timestamp
rejection, the fixed sampling interval, inconsistent metadata, the full
18-run ensemble, independent run arrays (including a two-run fixture that would
otherwise create a forbidden cross-run transition), the exact audit counts, and
the CLI artifacts.
