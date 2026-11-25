# Team 3 ε-Machine Experiment and Interactive Page Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build a reproducible ε-machine approximation from Team 2's real macrostate sequences, evaluate it fairly against Markov-1 and context baselines, and present the precomputed experiment through a standalone interactive webpage.

**Architecture:** Python remains the single authoritative implementation for validation, fitting, grouping, prediction, evaluation, sensitivity analysis, and figure generation. A small exporter embeds the resulting real sequences and experiment grid into one HTML file; vanilla JavaScript only selects and renders precomputed results. The analysis must preserve independent runs, use leave-one-seed-out evaluation, and report sparse or degenerate machines honestly.

**Tech Stack:** Python 3.12 in a local `.venv` created with `uv`, NumPy, pandas, Matplotlib, NetworkX, Jupyter, pytest; HTML5, inline CSS, vanilla JavaScript, inline SVG, JSON, and Node.js built-in `node:test`.

**Spec:** `../hauptseminar_pdf/2026-04-22_Aufgabenblatt_Team-3.pdf`, especially §§4–16; the approved design decisions are recorded in this plan. Paths in task file lists are repository-root-relative.

## Global Constraints

- Primary input: `team2_macrostates/data/processed/team3_macrostates.csv`.
- Use exactly the 18 fair N=20 runs: three models × two materials × seeds `{0, 1, 42}`, with 1,000 frames per run. Exclude the separate N=50 run from every primary fit, score, figure, selector, and aggregate.
- Primary target is `macrostate_filtered` from the meso graph. Keep `macrostate_raw` for audit; do not duplicate the experiment merely to compare raw and filtered N=20 meso labels, which currently coincide.
- Current fair-data audit to pin in tests: 18,000 rows; labels `large_cluster=8724`, `tetra_like=9253`, `loose_four_cluster=23`; 22 within-run filtered state changes; all six DLVO runs constant.
- Preserve Team 2's fixed sampling interval of `5e-6` seconds (200,000 frames/s), subject only to floating-point tolerance; do not resample. Each 1,000-frame run covers 5 ms.
- Never extract histories, futures, transitions, or predictions across run boundaries.
- Primary configuration: `k=2`, `h=1`, total variation distance, threshold `0.1`, `min_count=5`, additive prediction smoothing `alpha=0.5`, leave-one-seed-out evaluation.
- Key every fitted mapping, context/class distribution, Markov matrix, automaton, and score by its held-out seed. Each fold uses only the other two seeds for fitting; the interactive seed selector chooses that complete fold rather than mixing a full-data automaton with held-out scores.
- Use the same fixed three-symbol alphabet and additive smoothing for Markov, context, and ε predictions. Keep unsmoothed empirical future distributions for grouping and plots, but smooth each model's next-symbol prediction over the full alphabet so a held-out symbol never receives probability zero.
- Every predictive comparison targets the next symbol, including configurations fitted with `h=2`: marginalize the first symbol of the estimated ordered-future distribution. Within each model/material/seed/configuration fold, all three models use identical eligible positions and report `n`; do not introduce a joint multi-step log loss.
- Sensitivity grid: `k={1,2,3}`, `h={1,2}`, TV threshold `{0.05,0.10,0.20}`, `min_count={2,5,10}`.
- Keep the full three-symbol real alphabet. Do not silently delete or merge the rare `loose_four_cluster` label.
- Call the result an **ε-machine approximation**, never an exactly reconstructed ε-machine. Predictive classes do not by themselves prove physical causation, invariant sets, attractor basins, or attractor memory.
- Use natural-log log loss in nats per prediction. Report per-held-out-seed results, mapped coverage, and fallback rates; do not claim statistical significance from three seeds.
- Python owns every statistical computation. The webpage performs no live clustering, model fitting, or parameter recomputation.
- Normal webpage use opens `team3_epsilon_machine/interactive/index.html` directly. No server, CDN, external asset, package install, or build step is required.
- Preserve missing evidence as unavailable/`None`/JSON `null`; never coerce it to measured zero.
- Keep synthetic controls separate from real experimental findings in data, figures, and page copy.
- Do not modify Team 1 or Team 2 source algorithms or processed CSVs.
- Do not commit, push, or mutate a PR without explicit user authorization at execution time.

## Preregistered hypotheses

- **H1 — compactness and stability:** predictive histories can be grouped into fewer ε-classes than retained histories; class counts and leave-one-seed-out co-membership show how stable that compression is for each `k` and threshold.
- **H2 — predictive value:** on identical held-out positions, lower next-symbol log loss than Markov-1 supports predictive value; accuracy, coverage, fallback rates, and per-seed variation must be reported alongside it rather than hidden by an aggregate winner claim.
- **H3 — interpretation:** ε-classes may correspond descriptively to Team-2 macrostates or cluster families; tabulate their member symbols and dominant macrostates without inferring physical causation or attractor basins.

These are evaluation questions, not conclusions to force from sparse data.

## Review Focus

- **Run-boundary leakage:** concatenating two seeds could invent histories and causal transitions that never occurred; Tasks 1, 3, 5, and 6 pin independent-sequence behavior.
- **Sparse, persistent data:** 18,000 frames contain only 22 changes, so overall scores can hide poor change prediction and high `k`/`h` can exhaust support; Tasks 2, 3, and 6 pin coverage, fallback, self/change stratification, and degenerate outcomes.
- **Unseen histories or symbols at test time:** an unseen or excluded history needs an explicit Markov-1 then smoothed-global fallback, while a seen history can still omit the held-out next symbol; Tasks 2, 4, and 6 pin fallback identity, common additive smoothing, and finite log loss without forced class membership.
- **False automaton semantics:** causal edges must include the emitted symbol and a valid updated history, with no edge across an unmapped gap; Task 5 pins symbol-labelled transitions and gap handling.
- **False visual confidence:** one-state automata, unavailable values, synthetic controls, and rare labels need distinct textual displays rather than attractive but misleading charts; Tasks 7–10 pin export and browser behavior.

---

### Task 1: Validated real-data input and audit

**Files:**
- Create: `team3_epsilon_machine/requirements.txt`
- Create: `team3_epsilon_machine/.gitignore`
- Create: `team3_epsilon_machine/src/pipeline.py`
- Create: `team3_epsilon_machine/tests/test_pipeline.py`
- Create: `team3_epsilon_machine/README.md`

**Interfaces:**
- Consumes: the existing Team-3 handoff CSV.
- Produces:
  - `load_team3_sequences(path: Path) -> pd.DataFrame`
  - `validate_sequences(frame: pd.DataFrame, expected_frames: int = 1000, require_full_ensemble: bool = True) -> None`
  - `audit_sequences(frame: pd.DataFrame) -> pd.DataFrame`
  - `run_sequences(frame: pd.DataFrame, column: str = "macrostate_filtered") -> dict[str, list[str]]`
- `load_team3_sequences` returns only fair N=20 rows, ordered by `run_id, time`, with canonical model names `vdw_only`, `dlvo_classic`, and `cl_retarded`.
- `audit_sequences` returns one row per run with metadata, frame count, sampling interval, state counts, filtered/raw change counts, and raw/filtered difference count.

- [ ] **Step 1: Write failing loader and audit tests**

Create `requirements.txt` with `numpy`, `pandas`, `matplotlib`, `networkx`, `jupyterlab`, `nbconvert`, `ipykernel`, and `pytest`; create `.gitignore` entries for `.venv/`, `__pycache__/`, `.pytest_cache/`, and `.ipynb_checkpoints/`. Use small fixtures with `require_full_ensemble=False` plus the strict real CSV. Pin required columns, duplicate `(run_id,time)` rejection, non-monotonic time rejection, the `5e-6`-second sampling interval within floating-point tolerance, inconsistent metadata rejection, canonical model aliases, N=50 exclusion, independent run arrays, and the exact 18-run/18,000-row/22-change audit above. Include a two-run fixture whose concatenation would create a forbidden cross-run transition.

- [ ] **Step 2: Create the local environment and confirm the expected test failure**

Run from `team3_epsilon_machine/`:

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r requirements.txt
.venv/bin/python -m pytest tests/test_pipeline.py -q
```

Expected: FAIL because `src/pipeline.py` does not exist.

- [ ] **Step 3: Implement validation, selection, and audit**

Use pandas and `pathlib`. Select N=20 from the run ID contract, require the exact 18 model/material/seed combinations and 1,000 ordered frames per run, canonicalize models, validate the fixed sampling interval without resampling, and construct each run's sequence independently. Write `data/processed/data_audit.csv`, `data/processed/symbol_map.csv`, and `data/processed/clean_sequences.csv` through a CLI entry point.

- [ ] **Step 4: Document setup and run the tests**

Document the input, fixed scope, sampling, local `uv` environment setup, and test command in `README.md`. Re-run the focused pytest command; expect PASS.

### Task 2: Markov-1 baseline and common prediction scoring

**Files:**
- Create: `team3_epsilon_machine/src/baselines.py`
- Create: `team3_epsilon_machine/src/evaluation.py`
- Create: `team3_epsilon_machine/tests/test_baselines.py`
- Create: `team3_epsilon_machine/tests/test_evaluation.py`

**Interfaces:**
- Produces:
  - `fit_global(sequences: list[list[str]], alphabet: list[str], alpha: float = 0.5) -> dict[str, float]`
  - `markov_transition_counts(sequences: list[list[str]]) -> dict[str, collections.Counter]`
  - `fit_markov1(sequences: list[list[str]], alphabet: list[str], alpha: float = 0.5) -> dict[str, dict[str, float]]`
  - `predict_markov1(model: dict, current_symbol: str, global_distribution: dict) -> tuple[dict[str, float], str]`
  - `prediction_metrics(samples: list[tuple[str, dict[str, float], str]]) -> dict`
  - `split_self_change_metrics(sequence: list[str], predictions: list[tuple[int, dict[str, float], str]]) -> dict`
- In `split_self_change_metrics`, each integer `t` is the predicted target index: the actual is `sequence[t]`, and `sequence[t] == sequence[t-1]` defines self versus change. Prediction source labels are `markov1` or `global`; metrics include `n`, `accuracy`, `log_loss`, and source/fallback counts.

- [ ] **Step 1: Write failing probability and metric tests**

Pin additive smoothing over the full alphabet, normalized rows, an unseen Markov symbol falling back to global, and no leakage between training sequences. For explicit predictions, verify accuracy, natural-log loss, deterministic tie-breaking by alphabet order, empty-input unavailable metrics, and separate self-versus-change denominators.

- [ ] **Step 2: Run the tests and confirm failure**

```bash
.venv/bin/python -m pytest tests/test_baselines.py tests/test_evaluation.py -q
```

Expected: FAIL because the modules are absent.

- [ ] **Step 3: Implement the baseline and scorers**

Fit from lists of independent sequences. Return smoothed distributions for predictions while retaining unsmoothed counts separately for plots. Compute log loss from the predicted probability of the actual next symbol and accuracy with deterministic alphabet-order tie-breaking. Preserve zero eligible samples as unavailable rather than zero.

- [ ] **Step 4: Verify the baseline**

Re-run both focused test files; expect PASS. Add a constant-sequence test showing a valid persistent baseline and a change-only metric with zero eligible samples reported as unavailable.

### Task 3: Finite histories, futures, distributions, and distances

**Files:**
- Create: `team3_epsilon_machine/src/epsilon_features.py`
- Create: `team3_epsilon_machine/tests/test_epsilon_features.py`

**Interfaces:**
- Produces:
  - `extract_histories_and_futures(sequence: list[str], history_len: int = 2, horizon: int = 1) -> list[tuple[tuple[str, ...], tuple[str, ...]]]`
  - `estimate_future_counts(sequences: list[list[str]], history_len: int, horizon: int) -> dict[tuple, collections.Counter]`
  - `estimate_future_distributions(counts: dict, min_count: int = 5) -> dict[tuple, dict[tuple, float]]`
  - `total_variation_distance(p: dict, q: dict) -> float`
- Counts retain all histories; distributions retain only histories with support at least `min_count`.

- [ ] **Step 1: Write failing extraction and distance tests**

For `["A","B","A","B"]`, `k=2,h=1`, assert exactly history `("A","B")` → future `("A",)` and `("B","A")` → future `("B",)`. Pin leading/trailing boundaries, `h=2` ordered futures, invalid `k/h`, no cross-run samples, `min_count`, normalization, TV identity/symmetry/range, and disjoint-support distance `1.0`.

- [ ] **Step 2: Run tests and confirm failure**

```bash
.venv/bin/python -m pytest tests/test_epsilon_features.py -q
```

Expected: FAIL because `epsilon_features.py` is absent.

- [ ] **Step 3: Implement the feature functions**

Use tuples as history/future keys and `Counter` for empirical counts. Iterate each sequence independently; include the union of future keys when calculating TV distance.

- [ ] **Step 4: Verify feature extraction**

Re-run the focused tests; expect PASS. Include a short-sequence case with no eligible samples returning an empty result rather than raising an indexing error.

### Task 4: Deterministic grouping and context/ε predictors

**Files:**
- Create: `team3_epsilon_machine/src/epsilon_grouping.py`
- Create: `team3_epsilon_machine/tests/test_epsilon_grouping.py`

**Interfaces:**
- Consumes: Task 3 counts/distributions and Task 2 Markov/global models.
- Produces:
  - `merge_histories_by_distance(hist_to_dist: dict, hist_to_support: dict, threshold: float = 0.1) -> list[list[tuple]]`
  - `build_state_mapping(groups: list[list[tuple]]) -> dict[tuple, str]`
  - `aggregate_group_distributions(groups: list[list[tuple]], hist_to_counts: dict) -> dict[str, dict[tuple, float]]`
  - `next_symbol_distribution(future_distribution: dict[tuple, float], support: int, alphabet: list[str], alpha: float = 0.5) -> dict[str, float]`
  - `predict_context(history: tuple, distributions: dict, supports: dict, markov: dict, global_distribution: dict, alphabet: list[str], alpha: float = 0.5) -> tuple[dict[str, float], str]`
  - `predict_epsilon(history: tuple, mapping: dict, class_distributions: dict, class_supports: dict, markov: dict, global_distribution: dict, alphabet: list[str], alpha: float = 0.5) -> tuple[dict[str, float], str]`
- `next_symbol_distribution` marginalizes the first future symbol, then computes `(support * marginal_probability + alpha) / (support + alpha * len(alphabet))` for each symbol; fallbacks use Task 2's already-smoothed Markov/global distributions without smoothing them twice. Prediction source labels distinguish `context`, `epsilon`, `markov1`, and `global`.

- [ ] **Step 1: Write failing deterministic grouping tests**

Use explicit distributions at distances below/above `0.1`. Assert representatives are chosen by descending support with lexicographic history tie-break, input dictionaries in different orders produce identical groups/mappings, and group futures are aggregated by counts rather than unweighted averages. Pin exact context hits, mapped ε hits, unseen-history Markov fallback, and final global fallback. For an `h=2` distribution containing only `("A","B")` with support `2`, alphabet `["A","B"]`, and `alpha=0.5`, assert next-symbol probabilities `A=5/6` and `B=1/6`; also assert a seen history with an unseen held-out symbol has finite log loss.

- [ ] **Step 2: Run tests and confirm failure**

```bash
.venv/bin/python -m pytest tests/test_epsilon_grouping.py -q
```

Expected: FAIL because the grouping module is absent.

- [ ] **Step 3: Implement representative-based grouping and prediction**

Sort histories by `(-support, history)`. Assign each history to the first representative with `TV < threshold`; otherwise create a group. Name final groups `E0`, `E1`, … in deterministic order. Document that this greedy representative rule is not a transitive equivalence relation and does not guarantee that every within-group pair is below the threshold. Do not map histories excluded by `min_count`; prediction uses the documented fallback chain instead of forcing membership. Compute class supports by summing member-history counts. On a context/ε hit, convert the raw ordered-future distribution to a smoothed next-symbol distribution with `next_symbol_distribution`; use Markov-1 and then global only on a miss.

- [ ] **Step 4: Verify grouping and fallback**

Re-run the tests; expect PASS. Add an empty-groups test returning an empty mapping and using fallback without fabricating `E0`.

### Task 5: Symbol-labelled automaton construction

**Files:**
- Create: `team3_epsilon_machine/src/epsilon_machine.py`
- Create: `team3_epsilon_machine/tests/test_epsilon_machine.py`

**Interfaces:**
- Produces:
  - `labelled_epsilon_transitions(sequences: list[list[str]], history_len: int, mapping: dict) -> pd.DataFrame`
  - `epsilon_state_sequence(sequence: list[str], history_len: int, mapping: dict) -> pd.DataFrame`
- Transition columns: `source,symbol,target,count,probability`; state-sequence columns: `index,history,state,symbol,mapped`.

- [ ] **Step 1: Write failing transition-semantics tests**

Use a short sequence with known history mappings to pin `(E_t, Z_t) -> E_{t+1}` after appending the observed symbol and truncating to length `k`. Verify source-row normalization over symbol/target counts, independent sequences, and no transition when either endpoint is unmapped. Include a mapped–unmapped–mapped sequence and assert no edge bridges the gap.

- [ ] **Step 2: Run tests and confirm failure**

```bash
.venv/bin/python -m pytest tests/test_epsilon_machine.py -q
```

Expected: FAIL because the automaton module is absent.

- [ ] **Step 3: Implement state and edge extraction**

Construct current and updated histories at each valid index, retain unmapped positions explicitly in the state-sequence table, and count only valid adjacent mapped transitions. Preserve zero-count absent edges by omission rather than inventing observations.

- [ ] **Step 4: Verify automaton behavior**

Re-run the focused tests; expect PASS. Include a constant mapped sequence yielding exactly one self-loop with probability `1.0`.

### Task 6: Leave-one-seed-out experiment, sensitivity, and deliverables

**Files:**
- Modify: `team3_epsilon_machine/src/evaluation.py`
- Modify: `team3_epsilon_machine/src/pipeline.py`
- Create: `team3_epsilon_machine/src/visualization.py`
- Create: `team3_epsilon_machine/tests/test_experiment.py`
- Create: `team3_epsilon_machine/notebooks/01_markov_baseline.ipynb`
- Create: `team3_epsilon_machine/notebooks/02_future_distributions.ipynb`
- Create: `team3_epsilon_machine/notebooks/03_grouping_and_states.ipynb`
- Create: `team3_epsilon_machine/notebooks/04_automaton_and_evaluation.ipynb`
- Create: `team3_epsilon_machine/report/report.md`

**Interfaces:**
- Consumes: all functions from Tasks 1–5.
- Produces:
  - `run_experiment(frame: pd.DataFrame, k: int = 2, h: int = 1, threshold: float = 0.1, min_count: int = 5, alpha: float = 0.5) -> dict[str, pd.DataFrame]`
  - `run_sensitivity_grid(frame: pd.DataFrame) -> pd.DataFrame`
  - `co_membership_jaccard(mapping_a: dict, mapping_b: dict) -> float | None`
  - `plot_automaton(transitions: pd.DataFrame, min_prob: float = 0.0) -> matplotlib.figure.Figure`
- `run_experiment` fits within each model/material group on two seeds and evaluates on the third, repeating for seeds 0, 1, and 42.

- [ ] **Step 1: Write failing end-to-end and synthetic-control tests**

Pin held-out seed isolation and identical eligible test positions for Markov/context/ε within each configuration, including `h=2`. Assert all models use the same fixed alphabet and smoothing and return finite log loss when a held-out next symbol was absent from a matched training history. Add three synthetic controls: constant sequence; first-order Markov sequence with no expected higher-order gain; second-order sequence where the previous two symbols determine different next-symbol distributions. Assert the second-order pipeline can recover predictive structure while keeping these outputs separate from real data.

- [ ] **Step 2: Run the experiment tests and confirm failure**

```bash
.venv/bin/python -m pytest tests/test_experiment.py -q
```

Expected: FAIL because the orchestration is incomplete.

- [ ] **Step 3: Implement fair held-out evaluation**

Use the same fixed alphabet, smoothing, fallback chain, and eligible positions for all three models. For each run and configuration, eligible target indices are exactly `range(k, len(sequence) - h + 1)`; the prediction target is always `sequence[t]`. For `h=2`, the extra future symbol affects context estimation and grouping, while Task 4's first-symbol marginal keeps the scored target identical across models. Record per-fold `n`, log loss, accuracy, self/change scores, class count, retained history count, mapped coverage, and prediction-source counts.

- [ ] **Step 4: Implement the fixed sensitivity grid and stability summary**

Evaluate every Cartesian-grid configuration. Record degenerate one-state/no-mapped-history outcomes explicitly. Within each model/material/configuration, compare every pair of leave-one-seed-out mappings using unordered pairs of histories shared by both folds; co-membership Jaccard is `same_class_in_both / same_class_in_either`, so renamed `E` labels do not matter. Return unavailable when fewer than two histories are shared or neither mapping joins any shared pair. Report all available fold-pair values and their count by `k`; do not average unavailable values as zero.

- [ ] **Step 5: Export primary and grid artifacts**

Write at least the following under `team3_epsilon_machine/data/processed/`:
- `model_comparison.csv`
- `sensitivity_results.csv`
- `markov_matrices.csv` with fold-specific training counts and probabilities
- `context_distributions.csv`
- `context_distances.csv`
- `history_state_mapping.csv`
- `epsilon_states.csv`
- `epsilon_transitions.csv`
- `epsilon_state_sequence.csv`
- `synthetic_validation.csv`
- `experiment_grid.json` with per-configuration, per-held-out-seed contexts, distances, mappings, Markov matrices, automata, and scores for the interactive exporter

Generate figures under `team3_epsilon_machine/figures/` for data support, Markov heatmaps, future distributions, context distances, the primary automaton, held-out model comparison, sensitivity, and the synthetic second-order control.

- [ ] **Step 6: Complete notebooks and scientific report**

Evaluate the preregistered H1–H3 without rewriting them to match the results. Keep notebooks as thin, reproducible views over `src/`. Answer all six mandatory report questions, including negative or unresolved answers; interpret main nodes, main paths, and self-loops; and document the sampling interval, common one-step scoring target, smoothing, and fallback rules. State prominently that 18,000 frames contain only 22 state changes and that no multi-state machine is required where the data do not support one.

- [ ] **Step 7: Run the full Team 3 Python verification**

```bash
.venv/bin/jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=3600 notebooks/0*.ipynb
.venv/bin/python -m pytest -q
```

Expected: all four notebooks execute in order and all Team 3 tests PASS; repeated pipeline execution produces identical data artifacts.

### Task 7: Standalone experiment-data exporter

**Files:**
- Create: `team3_epsilon_machine/interactive/export_data.py`
- Create: `team3_epsilon_machine/interactive/index.html` (minimal shell and marked JSON block)
- Create: `team3_epsilon_machine/tests/test_interactive_export.py`

**Interfaces:**
- Consumes: Task 1 and Task 6 processed outputs.
- Produces:
  - `build_interactive_data(repo_root: Path) -> dict`
  - `replace_data_block(html: str, payload: dict) -> str`
  - `main() -> None`
- JSON contains `schemaVersion`, source provenance, run-length-encoded filtered real sequences, audit rows, available configurations and held-out seeds, fold-specific Markov matrices, per-configuration/per-seed contexts/distances/mappings and automata, held-out scores, stability summaries, and separate synthetic validation.

- [ ] **Step 1: Write failing exporter tests**

Pin exact 18-run selection, N=50 absence, complete grid keys, normalized probabilities, run-length round trips, real/synthetic separation, missing-column rejection, duplicate configuration rejection, and unavailable numerics becoming JSON `null`. Verify `</script>` cannot terminate the data block and repeated export is byte-stable.

- [ ] **Step 2: Run tests and confirm failure**

```bash
.venv/bin/python -m pytest tests/test_interactive_export.py -q
```

Expected: FAIL because the exporter is absent.

- [ ] **Step 3: Implement validated compact export**

Use `json`, `pathlib`, and pandas. Serialize with `allow_nan=False`, compact separators, safe closing-tag escaping, and atomic replacement of exactly one `<script id="team3-data" type="application/json">` block. Do not recompute model results in the exporter.

- [ ] **Step 4: Generate and verify the real payload**

Run the exporter, parse the embedded JSON in a test, and verify every displayed configuration references an existing result. Expected: valid standalone data with no partial update on validation failure.

### Task 8: Accessible sequence explorer and Markov baseline page

**Files:**
- Modify: `team3_epsilon_machine/interactive/index.html`
- Create: `team3_epsilon_machine/interactive/interactive.test.mjs`

**Interfaces:**
- Produces browser-independent `globalThis.Team3Interactive` with:
  - `decodeRuns(encoded: object) -> Record<string, string[]>` mapping each run ID to its decoded 1,000-symbol sequence
  - `runsForSelection(data: object, selection: object) -> object[]`
  - `experimentFor(data: object, selection: object) -> object | null`
  - `metricText(value: number | null, digits?: number) -> string`
  - `initPage(): void`
- Shared selection state contains model, material, seed, `k`, `h`, threshold, `min_count`, selected history/state/edge, and active view. No statistical fitting functions are exposed.

- [ ] **Step 1: Write failing data-helper and structural tests**

Load the executable `<script id="team3-script">` with Node `vm` without a DOM. Pin run-length decoding, exact selection, absent-combination `null`, and `metricText(null)="Unavailable"` versus `metricText(0)="0.000"`. Require native selectors, semantic headings, visible data error, SVG titles/descriptions, text alternatives, no external runtime assets, and visible sparse-data/approximation caveats.

- [ ] **Step 2: Run tests and confirm failure**

```bash
node --test interactive/interactive.test.mjs
```

Expected: data tests may pass; helper and structure tests FAIL.

- [ ] **Step 3: Build orientation, real-sequence, and Markov sections**

Implement the pipeline explanation, model/material/seed selectors, 1,000-frame timeline, current history/future window, per-run support/change readouts, Markov count/probability heatmap, and textual table alternative. The displayed model-comparison baseline is the fold-specific Markov model trained without the selected seed and is labelled as such. Default to a transition-containing fatty-acid run; constant DLVO selections show a one-persistent-state explanation.

- [ ] **Step 4: Wire shared selection and accessible rendering**

Use native controls, visible focus, 44 px targets, non-color labels, and responsive cards. Changing model/material/seed updates the sequence and associated baseline without changing the selected experiment parameters. Invalid embedded data produces a visible error rather than zeroed charts.

- [ ] **Step 5: Run automated checks**

Run Node tests, freshly extract the executable inline script, and check its syntax:

```bash
node --test interactive/interactive.test.mjs
node -e 'const fs=require("fs"); const html=fs.readFileSync("interactive/index.html","utf8"); const match=html.match(/<script id="team3-script">([\s\S]*?)<\/script>/); if(!match) throw new Error("team3-script not found"); fs.writeFileSync("/tmp/opencode/team3-interactive.js",match[1]);'
node --check /tmp/opencode/team3-interactive.js
```

Expected: all current tests PASS and syntax is valid.

### Task 9: Linked histories, causal states, automaton, and evaluation views

**Files:**
- Modify: `team3_epsilon_machine/interactive/index.html`
- Modify: `team3_epsilon_machine/interactive/interactive.test.mjs`

**Interfaces:**
- Consumes: Task 7 payload and Task 8 shared selection.
- Produces pure selection/formatting helpers for history details, class membership, transitions, model scores, sensitivity rows, and stability; all operate only on precomputed data.

- [ ] **Step 1: Write failing linked-view tests**

Pin exact `(model,material,seed,k,h,threshold,min_count)` selection of one complete held-out fold; unavailable combinations; low-support/unmapped history copy; node and symbol-labelled edge lookup; matching per-seed score and automaton selection; one-state machines; zero versus unavailable scores; and separation of synthetic validation from real rankings.

- [ ] **Step 2: Run tests and confirm failure**

```bash
node --test interactive/interactive.test.mjs
```

Expected: earlier tests PASS and new linked-view tests FAIL.

- [ ] **Step 3: Implement history-to-class exploration**

Add native precomputed selectors for `k={1,2,3}`, `h={1,2}`, threshold `{0.05,0.10,0.20}`, and `min_count={2,5,10}`. Link the history support table, future-distribution bars, TV-distance heatmap, and `E`-class mapping. Selecting a real-sequence history reveals its class or explicit fallback status.

- [ ] **Step 4: Implement the automaton explorer**

Render an SVG directed graph with `E` nodes, self-loops, emitted macrostate symbols, counts, and probabilities. Node selection shows member histories, support, aggregate future distribution, dominant macrostate, and stability. Edge selection shows source, symbol, target, count, and probability. Provide a keyboard-accessible textual edge list.

- [ ] **Step 5: Implement model comparison and sensitivity**

Show Markov/context/ε held-out log loss and accuracy, per-seed values, class count, coverage, and fallback rate. Add grid views for class count, score, and co-membership stability. State that predictive quality, compactness, and interpretability are separate criteria; never declare a winner from unavailable evidence.

- [ ] **Step 6: Verify all interactive logic**

Repeat Task 8 Step 5, including fresh script extraction; expect PASS. Confirm the page contains no arbitrary live threshold slider or JavaScript fitting/grouping implementation.

### Task 10: Documentation, browser QA, and final verification

**Files:**
- Create: `team3_epsilon_machine/interactive/README.md`
- Modify: `team3_epsilon_machine/README.md`
- Modify: `README.md`
- Verify: every file created by Tasks 1–9

- [ ] **Step 1: Document reproduction and page use**

Document the real-data scope, primary configuration, grid, leave-one-seed-out protocol, fallback semantics, output files, report conclusions, direct page opening, exporter command, Python tests, and Node tests. Link the new Team 3 folder and interactive page from the repository README without changing Team 1/2 results.

- [ ] **Step 2: Run all automated verification**

From `team3_epsilon_machine/` run:

```bash
.venv/bin/python interactive/export_data.py
.venv/bin/python -m pytest -q
node --test interactive/interactive.test.mjs
node -e 'const fs=require("fs"); const html=fs.readFileSync("interactive/index.html","utf8"); const match=html.match(/<script id="team3-script">([\s\S]*?)<\/script>/); if(!match) throw new Error("team3-script not found"); fs.writeFileSync("/tmp/opencode/team3-interactive.js",match[1]);'
node --check /tmp/opencode/team3-interactive.js
```

Expected: all tests PASS, export is idempotent, JavaScript syntax is valid, and no source Team 1/2 CSV changes.

- [ ] **Step 3: Check documentation, assets, and diffs**

Check local Markdown links, `git diff --check`, absence of external runtime assets, and exact N=50 exclusion. Confirm the page says “ε-machine approximation” and displays the 22-change sparse-data limitation beside the results.

- [ ] **Step 4: Perform real-browser QA**

Open `index.html` directly. Exercise all 18 run selections, every precomputed parameter combination, history/class/edge inspection, constant DLVO runs, unmapped histories, unavailable scores, and synthetic/real separation. Verify keyboard operation, visible focus, text equivalents, 44 px targets, reduced motion, no console errors, and no page-wide overflow at desktop and 320 px. If no real browser is available, record QA as not run.

- [ ] **Step 5: Review scientific claims and completion evidence**

Check every headline against the generated CSVs. Do not claim an exact ε-machine, significant predictive improvement, physical causal states, or attractor basins unless the required evidence actually exists—and note that the assignment’s finite approximation cannot formally establish those stronger claims. Report test commands and actual results without inventing success.

## Execution boundary

Implementation should proceed task-by-task only after this plan is reviewed and an execution method is selected. Any git commit requires separate explicit authorization at that time.
