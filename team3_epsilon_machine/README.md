# Team 3 ε-Machine Experiment

Approximate an ε-machine from Team 2's real meso-graph macrostate sequences and
compare it fairly with Markov-1 and finite-context baselines. Python is the
authoritative implementation; the standalone [interactive page](interactive/index.html)
only renders precomputed results. The full analysis is in
[`report/report.md`](report/report.md).

## Headline result

This is an **ε-machine approximation**, never an exact ε-machine. The honest
scientific result is a **null result for higher-order structure**: 18,000 real
frames contain only **22 within-run filtered state changes**, so every history
is essentially its own self-persistent macrostate. At the primary configuration
the fitted machine collapses to one to three disconnected self-loops, with no
cross-state transition. There is **no measurable predictive gain over
Markov-1** and **no compression** of histories into shared classes at
`min_count=5`. A separate second-order synthetic control is recovered, so the
pipeline can detect one specific higher-order process when it is present; that
control does not prove the real-data null result is caused only by the data.

No physical causal states, attractor basins, or statistical significance are
claimed.

## Input and fixed scope

Primary input (read-only):

```text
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

Current fair-data audit, pinned by tests: 18,000 frames;
`large_cluster=8724`, `tetra_like=9253`, `loose_four_cluster=23`; 22 within-run
filtered state changes; all six DLVO runs are constant. Raw and filtered labels
currently coincide, so the raw/filtered difference count is zero.

## Method

### Primary configuration

`k=2`, `h=1`, total-variation distance, threshold `0.1`, `min_count=5`, additive
prediction smoothing `alpha=0.5`, evaluated leave-one-seed-out.

### Sensitivity grid

The Cartesian product `k={1,2,3} × h={1,2} × threshold={0.05,0.10,0.20} ×
min_count={2,5,10}` gives **54 configurations** at fixed `alpha=0.5`. Every
configuration is fitted for all 18 folds, producing 972 fold results.

### Leave-one-seed-out protocol

Within each of the six model/material groups, each seed (0, 1, 42) is held out
in turn: the other two seeds fit the model and the held-out seed is scored.
Every mapping, context/class distribution, Markov matrix, automaton, and score
is keyed by its held-out seed. No fold sees its own held-out sequence during
fitting.

### Scoring and fallback

All three predictors score the **next symbol** on identical eligible positions
`range(k, len(sequence) - h + 1)`. One shared additive smoothing
`(count + alpha) / (total + alpha·|alphabet|)` is applied once at the single
`next_symbol_distribution` choke point. Fallback order is **context/ε →
Markov-1 → global**; a seen history whose held-out next symbol was absent still
receives a positive smoothed probability. Fallback rates count both Markov-1
and global as fallback for context/ε, and only global for the Markov baseline.
Missing evidence is `Unavailable`/`null`, never a measured zero.

### Grouping and automaton

Retained histories (support ≥ `min_count`) are greedily merged by representative
total-variation distance `< threshold`; representatives are chosen by
descending support with lexicographic tie-break. Edges are symbol-labelled
`(E_t, Z_t) -> E_{t+1}`. Unmapped positions stay in the state sequence but
emit/receive no edge, and unobserved edges are omitted rather than fabricated as
zero.

## Results

Mean over 18 leave-one-seed-out folds (17,964 predictions):

| Predictor | Mean log loss (nats) | Accuracy | Fallback rate |
| --- | ---: | ---: | ---: |
| Markov-1 | 0.017584 | 0.997662 | 0.128 % |
| Context | 0.017590 | 0.997662 | 0.239 % |
| ε approximation | 0.017590 | 0.997662 | 0.239 % |

Class counts are 1 in 6 folds (all constant `dlvo_classic`), 2 in 8 folds, and 3
in 4 folds. At the primary configuration, retained-history count equals class
count in every fold, so **no compression occurs**. Compression appears only at
`min_count=2` (12 of 18 folds for `k=2,3`), never at `k=1` or
`min_count ∈ {5,10}`. Across the full 54-configuration grid, the largest
absolute context − Markov-1 log-loss gap is `0.0013` nats (ε:
`4.1e-5` nats), so no configuration yields a meaningful predictive gain.

The co-membership stability table has 972 rows: 144 available values, all
`1.0` (confined to `min_count=2`), and 828 `Unavailable` values. Available
values are not treated as zero, and unavailable values are not treated as
failure.

Synthetic controls, kept separate from real findings:

| Control | Markov-1 log loss / accuracy | Context | ε |
| --- | --- | --- | --- |
| Constant | 0.0005 / 1.00 | 0.0005 / 1.00 | 0.0005 / 1.00 |
| First-order Markov | 0.3997 / 0.877 | 0.4019 / 0.878 | 0.4017 / 0.878 |
| Second-order (XOR) | 0.4633 / 0.666 | 0.0015 / 1.00 | 0.0010 / 1.00 |

The second-order control is recovered by context and ε while Markov-1 cannot.
This confirms the pipeline can recover *this specific* higher-order process; it
does not establish that the real-data null is purely a property of the data.
Sparsity, the `min_count` support filter, and the finite `k`/`h` remain possible
contributors.

The primary automaton (richest fold, `vdw_only`/`fatty_acid`, held-out seed 1)
has three disconnected self-loops, one for each macrostate, with no
cross-state edge. At the primary configuration, the 22 changes across 18,000
frames never accumulate enough evidence within a two-seed training fold to form
a connecting transition. The result is descriptive of a sparse sample, not
evidence of physical causal states or attractor basins.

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

## Run the full experiment

```bash
.venv/bin/python -m src.pipeline --experiment
```

This adds the primary comparison, 54-configuration sensitivity grid, stability
analysis, synthetic controls, all figures, and `experiment_grid.json`. Optional
notebook views:

```bash
.venv/bin/jupyter nbconvert --to notebook --execute --inplace \
    --ExecutePreprocessor.timeout=3600 notebooks/0*.ipynb
```

## Output files

Analysis CSVs and JSON in `data/processed/`:

- `model_comparison.csv` — 54 primary-configuration score rows (18 folds × 3
  predictors).
- `sensitivity_results.csv` — 2,916 rows (54 configurations × 18 folds × 3
  predictors).
- `stability.csv` — 972 leave-one-seed-out co-membership rows.
- `synthetic_validation.csv` — 27 rows (3 controls × 3 seeds × 3 predictors).
- `experiment_grid.json` — 54 configurations × 18 folds, with Markov matrices,
  context distributions, distances, history mappings, automata, and scores.
- `markov_matrices.csv`, `context_distributions.csv`, `context_distances.csv`,
  `history_state_mapping.csv`, `epsilon_states.csv`,
  `epsilon_transitions.csv`, `epsilon_state_sequence.csv` — the same
  precomputed fold artifacts in long form.

Figures in `figures/`: `data_support.png`, `markov_heatmaps.png`,
`future_distributions.png`, `context_distances.png`, `primary_automaton.png`,
`model_comparison.png`, `sensitivity.png`, `synthetic_second_order.png`.

## Interactive page

The standalone page is `interactive/index.html`. Open it directly in a browser
from `team3_epsilon_machine/` with `xdg-open interactive/index.html`, or use its
absolute `file://` URL. It needs no server, network, CDN, build step, or runtime
dependency. The page embeds the validated results and only renders them.

The page supports all 18 run selections, all 54 parameter combinations, frame
history/future inspection, E-class and edge inspection, per-seed and grid score
views, constant-DLVO explanations, explicit fallback for unmapped histories,
`Unavailable` for missing values, and a separate synthetic-control section.
Its controls are native HTML selects and a range input, and every chart has a
text alternative.

Rebuild the embedded payload after regenerating the experiment artifacts:

```bash
.venv/bin/python interactive/export_data.py
```

The exporter validates the CSVs and `experiment_grid.json` against the exact
18-run and 54-configuration contract, then replaces only the marked JSON block.
It never fits a model or recomputes a statistic. Running it on unchanged
artifacts is idempotent. See [`interactive/README.md`](interactive/README.md)
for page-use details, reproduction commands, and browser QA results, including
one reported narrow-screen overflow issue in the detail tables.

## Tests

```bash
.venv/bin/python -m pytest tests/test_pipeline.py -q
.venv/bin/python -m pytest -q
node --test interactive/interactive.test.mjs
```

The focused pipeline tests include small fixtures validated with
`require_full_ensemble=False` plus the strict real CSV. They pin run selection,
canonical model names, required columns, duplicate/non-monotonic timestamp
rejection, the fixed sampling interval, inconsistent metadata, the full
18-run ensemble, independent run arrays (including a two-run fixture that would
otherwise create a forbidden cross-run transition), the exact audit counts, and
the CLI artifacts.

The full Python suite currently reports **131 passed**. The Node suite reports
**31 passed** and covers run-length decoding, selection/fold isolation,
unavailable-versus-zero semantics, history and automaton lookups, grid coverage,
synthetic separation, focus restoration, 44 px targets, text alternatives, and
the no-external-assets contract.
