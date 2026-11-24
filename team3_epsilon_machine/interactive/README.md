# Team 3 Interactive Explorer

This folder contains the standalone page for the Team 3 ε-machine approximation
experiment, its validated data exporter, and the browser-independent Node tests.

The page renders **precomputed Python results only**. It performs no model
fitting, no grouping, no resampling, and no statistical recomputation. The
embedded payload is generated from committed processed CSVs and the experiment
grid JSON; the JavaScript only selects and displays those values.

## Open the page directly

No server, CDN, build step, package install, or network access is required.
Open the file directly in a modern browser:

```bash
cd team3_epsilon_machine
xdg-open interactive/index.html
```

Or navigate to the absolute `file://` URL, for example:

```text
file:///path/to/team3_epsilon_machine/interactive/index.html
```

The page loads its JSON from the single `<script id="team3-data">` block inside
`index.html`, so it works from `file://`. The executable script is the inline
`<script id="team3-script">` block. There are no external runtime assets.

## What the page shows

- **18 fair run selections** — model (`vdw_only`, `dlvo_classic`,
  `cl_retarded`) × material (`PMBC`, `fatty_acid`) × seed (`0`, `1`, `42`).
  Each selection displays the 1,000-frame filtered macrostate timeline, the
  selected history and future window, and the per-run support/change audit.
- **54 precomputed parameter combinations** — `k ∈ {1,2,3}`,
  `h ∈ {1,2}`, total-variation threshold `∈ {0.05, 0.10, 0.20}`, and
  `min_count ∈ {2,5,10}` with `alpha=0.5`. The linked views always use the
  exact matching held-out fold.
- **History and future inspection** — the frame slider selects a real k-history;
  the page reports whether that history is retained in the selected fold, its
  E-class and support if mapped, or an explicit fallback if it is not. The
  future bars show the precomputed h-step distribution with probability and
  support printed as text.
- **E-class automaton inspection** — graph nodes and symbol-labelled edges can be
  selected by mouse, keyboard, or native selectors. Node and edge panels show
  member histories, aggregate next-symbol distributions, counts, and
  probabilities from the same fold. A textual edge list repeats the graph.
- **Seed and stability views** — per-seed held-out scores, grid score views for
  Markov-1/context/ε, and co-membership Jaccard values for the selected seed
  pair. Missing evidence is printed as `Unavailable`, never as zero.
- **Synthetic controls** — stored and displayed in a separate section, never
  pooled with real results and never used in real rankings.

## Data scope and scientific result

The page covers exactly the 18 fair N=20 runs: 18,000 frames at a fixed
`5e-6` s sampling interval. The separate N=50 run is excluded from every fit,
score, figure, selector, and aggregate.

The honest headline is a **null result for higher-order structure**:

- There are only **22 within-run filtered state changes across 18,000 frames**;
  all six `dlvo_classic` runs are constant.
- The fixed alphabet is `large_cluster` (8,724 frames), `tetra_like` (9,253),
  and the rare `loose_four_cluster` (23, never merged or dropped).
- At the primary configuration (`k=2`, `h=1`, threshold `0.1`, `min_count=5`,
  `alpha=0.5`, leave-one-seed-out) each retained history is its own class. The
  fitted machines are one to three **disconnected self-loops** per fold, with
  no cross-state transition observed.
- Mean held-out log loss is `0.017584` nats for Markov-1 and `0.017590` nats for
  context/ε over 17,964 predictions, with identical accuracy `0.997662`.
  No predictive improvement is claimed.
- Compression appears only at the most permissive support filter
  (`min_count=2`), not at the primary `min_count=5`.
- The separate second-order synthetic control is recovered (ε log loss
  `0.001`, Markov-1 `0.463`), showing that the pipeline can recover that known
  higher-order process when it is present. It does not prove that the real-data
  null result is caused only by the data.

This is an **ε-machine approximation**, never an exact ε-machine. Finite
history length and horizon, additive smoothing, a greedy threshold grouping,
and a support filter prevent exact predictive-equivalence claims. The page does
not claim physical causal states, attractor basins, or statistical significance.

## Reproduction

From `team3_epsilon_machine/`:

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r requirements.txt

# 1. Validate the Team 2 handoff and write audit/sequence artifacts.
.venv/bin/python -m src.pipeline

# 2. Run the leave-one-seed-out experiment, sensitivity grid, stability,
#    synthetic controls, and write all analysis CSVs/JSON/figures.
.venv/bin/python -m src.pipeline --experiment

# 3. Rebuild the embedded page payload from the committed artifacts.
.venv/bin/python interactive/export_data.py
```

The exporter validates the source contracts before replacing the single JSON
block. It deliberately preserves every byte outside that block, so rerunning
it on unchanged artifacts is idempotent. Optional notebook walkthroughs:

```bash
.venv/bin/jupyter nbconvert --to notebook --execute --inplace \
    --ExecutePreprocessor.timeout=3600 notebooks/0*.ipynb
```

### Tests

```bash
# Python: data contracts, experiment, figures, and exporter.
.venv/bin/python -m pytest -q

# Browser-independent JavaScript behavior and accessibility contracts.
node --test interactive/interactive.test.mjs

# Syntax-check the extracted inline script.
node -e 'const fs=require("fs"); const html=fs.readFileSync("interactive/index.html","utf8"); const match=html.match(/<script id="team3-script">([\s\S]*?)<\/script>/); if(!match) throw new Error("team3-script not found"); fs.writeFileSync("/tmp/opencode/team3-interactive.js",match[1]);'
node --check /tmp/opencode/team3-interactive.js
```

Current results: **131 Python tests pass** and **31 Node tests pass**; the
exported JavaScript passes `node --check`.

## Output files

Processed data in `data/processed/`:

| File | Contents |
| --- | --- |
| `clean_sequences.csv` | Tidy per-frame filtered/raw macrostate sequences for the 18 fair runs |
| `data_audit.csv` | One audit row per run: frames, sampling interval, duration, state counts, changes, constant flag |
| `symbol_map.csv` | Fixed three-symbol alphabet and filtered/raw counts |
| `model_comparison.csv` | 54 rows: primary-configuration held-out scores for all 18 folds × 3 predictors |
| `sensitivity_results.csv` | 2,916 rows: all 54 configurations × 18 folds × 3 predictors |
| `stability.csv` | 972 rows: leave-one-seed-out co-membership Jaccard per configuration and fold pair |
| `synthetic_validation.csv` | 27 rows: three synthetic controls × 3 seeds × 3 predictors |
| `experiment_grid.json` | Full 54-configuration × 18-fold precomputed mapping, contexts, distances, automata, and scores |
| `markov_matrices.csv` | Fold-specific Markov-1 matrices |
| `context_distributions.csv` | Fold-specific history/future distributions and supports |
| `context_distances.csv` | Pairwise total-variation distances between retained histories |
| `history_state_mapping.csv` | Retained history → E-class mapping with supports |
| `epsilon_states.csv` | E-class member aggregates and future distributions |
| `epsilon_transitions.csv` | Symbol-labelled automaton edges |
| `epsilon_state_sequence.csv` | Per-position E-state/symbol trace, including unmapped positions |

Figures in `figures/`: `data_support.png`, `markov_heatmaps.png`,
`future_distributions.png`, `context_distances.png`, `primary_automaton.png`,
`model_comparison.png`, `sensitivity.png`, `synthetic_second_order.png`.

The human-readable analysis is in [`../report/report.md`](../report/report.md).
Notebooks `01`–`04` are thin executable views over `src/` and require no page
build.

## Verification and browser QA

Automated verification from `team3_epsilon_machine/`:

```text
.venv/bin/python interactive/export_data.py  -> idempotent; embedded payload unchanged
.venv/bin/python -m pytest -q                -> 131 passed
node --test interactive/interactive.test.mjs -> 31 passed
node --check /tmp/opencode/team3-interactive.js -> syntax OK
```

Browser QA was run against Firefox 154 with geckodriver 0.37.1, opening
`index.html` directly from `file://`. It exercised all 18 runs, all 54
parameter combinations for a representative fold (the Node suite checks all
972 fold/configuration results), seed switching, mapped and unmapped history
windows, node/edge inspection, all six constant DLVO runs, unavailable
co-membership values, synthetic/real separation, keyboard focus and activation,
text alternatives, 44 px targets, reduced motion, console output, and overflow
at 1280 px and 320 px. Of 551 browser assertions, 550 passed. Desktop checks
passed. Reduced motion was active and applied
(`transition-duration: 0.00001s`), and no page console errors or warnings were
recorded.

**Known narrow-screen issue:** at an emulated 320 px viewport the page-wide
scroll width is 381 px versus a 308 px client width. The overflow comes from
tables inside `#history-detail`, `#node-detail`, and `#edge-detail`, which are
not inside an `overflow-x` scroll wrapper. The automaton itself scrolls
internally as intended. This is a Task 9 page-layout defect found during Task
10 QA; it was reported rather than silently changing Task 9 code. Until it is
fixed, the page is fully usable at desktop widths and the affected tables remain
readable by horizontal page scrolling on narrow screens.
