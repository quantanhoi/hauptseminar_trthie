# Team 3 — ε-Machine Approximation from Simulated Macrostate Time Series

## Executive summary

We reconstructed a **data-driven ε-machine approximation** from Team 2's discrete
macrostate sequences (18 fair N=20 runs, 1,000 frames each) and compared it
fairly against a first-order Markov baseline and a finite-context predictor
under leave-one-seed-out evaluation.

The honest headline is a **null result for higher-order structure**: the data
contain only **22 within-run state changes across 18,000 frames**, so every
history is essentially its own self-persistent macrostate. The fitted machine
collapses to **one to three disconnected self-loops** — one per retained
macrostate — with **no cross-transitions in the primary configuration**. There is **no measurable predictive gain over
Markov-1**, and **no compression** of histories into shared causal classes at
the primary support filter (`min_count=5`); compression appears only at the
most permissive filter (`min_count=2`, §3.4). The second-order synthetic
control confirms the pipeline *does* recover one specific higher-order process
when it is present, but sparsity, the support filter, and other method choices
remain possible contributors to the real-data null result.

We call the result an **ε-machine approximation**, never an exact ε-machine.

---

## 1. Data and fixed scope

| Item | Value |
|------|-------|
| Input | `team2_macrostates/data/processed/team3_macrostates.csv` |
| Runs analysed | exactly the 18 fair N=20 runs (3 models × 2 materials × seeds {0, 1, 42}) |
| Excluded | the separate N=50 run (from every fit, score, figure, and aggregate) |
| Frames | 18,000 (1,000 per run) |
| Sampling interval | `5e-6` s (200,000 frames/s), validated within float tolerance; no resampling |
| Covered time per run | 5 ms |
| Primary target | `macrostate_filtered` (raw retained for audit only) |
| Fixed alphabet | `large_cluster`, `tetra_like`, `loose_four_cluster` |
| Symbol counts | `large_cluster` 8,724 · `tetra_like` 9,253 · `loose_four_cluster` 23 |
| Within-run filtered changes | **22** (six `dlvo_classic` runs are constant) |

The rare `loose_four_cluster` label (23 frames) is retained, never merged or
dropped. Runs are always kept independent: no history, transition, or
prediction ever crosses a run boundary.

---

## 2. Method

### 2.1 Leave-one-seed-out protocol

Within each of the six model/material groups, each seed (0, 1, 42) is held out
in turn: the other two seeds fit the model and the held-out seed is scored.
**Every fitted mapping, context/class distribution, Markov matrix, automaton,
and score is keyed by its held-out seed.** No fold ever sees its own held-out
sequence during fitting (pinned by `test_held_out_seed_is_excluded_from_fitting`).

### 2.2 Primary configuration

`k=2`, `h=1`, total-variation distance, threshold `0.1`, `min_count=5`,
additive prediction smoothing `alpha=0.5`.

The sensitivity grid is the Cartesian product
`k={1,2,3} × h={1,2} × threshold={0.05,0.10,0.20} × min_count={2,5,10}`
(54 configurations, `alpha=0.5` fixed).

### 2.3 Common one-step scoring target

All three predictors score the **next symbol** on **identical eligible
positions**. For each run and configuration the eligible target indices are
exactly `range(k, len(sequence) - h + 1)` and the target is always
`sequence[t]`. For `h=2` the extra future symbol affects context estimation and
grouping only; Task 4's first-symbol marginal keeps the scored target identical
across models. Per fold, all three predictors report the same `n` (998 for the
primary config over 1,000 frames; 997 for `h=2`).

### 2.4 Smoothing and fallback chain

- One shared additive smoothing over the full three-symbol alphabet,
  `(count + alpha) / (total + alpha·|alphabet|)`, `alpha=0.5`.
- `next_symbol_distribution` is the **single smoothing choke point**; the
  Markov-1 and global fallback rows are already smoothed and are returned
  unchanged (never smoothed twice).
- Fallback chain: **context/ε → Markov-1 → global**. A seen history whose
  held-out next symbol was absent still receives a positive (smoothed)
  probability, so log loss is always finite.
- Fallback rate counts **both** `markov1` and `global` as fallback predictions
  for the context/ε predictors, and `global` only for the Markov baseline;
  `source_counts` keeps the two fallback sources separate.

### 2.5 Grouping and automaton

Retained histories (support ≥ `min_count`) are greedily merged by
representative TV distance `< threshold`; representatives are chosen by
descending support with lexicographic tie-break. Groups are named `E0, E1, …`.
Class supports are summed over member histories (not zero-filled). The
automaton is symbol-labelled: an edge is `(E_t, Z_t) -> E_{t+1}` with the
emitted symbol and a valid truncated updated history; unmapped positions stay
in the state sequence but emit/receive no edge, and unobserved edges are
omitted (never fabricated as zero).

---

## 3. Results

### 3.1 Primary held-out model comparison (mean over 18 folds, 17,964 predictions)

| Predictor | log loss (nats) | accuracy | fallback rate |
|-----------|-----------------|----------|---------------|
| Markov-1  | 0.017584        | 0.997662 | 0.128 %       |
| Context   | 0.017590        | 0.997662 | 0.239 %       |
| ε         | 0.017590        | 0.997662 | 0.239 %       |

Prediction sources: Markov-1 used its own row on 17,941 positions and fell back
to the global distribution on 23 (the rare-symbol positions with no observed
outgoing transition). Context and ε hit their own class on 17,921 positions,
fell back to Markov-1 on 20, and to global on 23.

### 3.2 Class counts and compression

| class count | folds |
|-------------|-------|
| 1           | 6 (all `dlvo_classic`, constant) |
| 2           | 8 |
| 3           | 4 (fatty-acid `vdw_only`/`cl_retarded`) |

**At the primary configuration no compression occurs**: retained-history count
equals class count in every fold, so each retained history is its own class
(the six constant `dlvo_classic` folds collapse to one state). Across the grid
this is specific to `min_count≥5`: at `min_count=2` (§3.4) some low-support
histories do merge into shared classes.

### 3.3 The primary automaton

The richest fold (`vdw_only`/`fatty_acid`, held-out seed 1) is three
disconnected self-loops:

| State | History | Support | Dominant future |
|-------|---------|---------|-----------------|
| E0 | `tetra_like·tetra_like` | 1,544 | `tetra_like` 99.87 % |
| E1 | `large_cluster·large_cluster` | 435 | `large_cluster` 99.08 % |
| E2 | `loose_four_cluster·loose_four_cluster` | 10 | `loose_four_cluster` 90.0 % |

Each state has exactly one self-loop with probability 1.0 (the emitted symbol is
the state's own persistent macrostate). **In the primary configuration no
cross-state edge is observed in any fold** — the 22 changes across 18,000 frames
never accumulate enough evidence within a two-seed training fold to form a
connecting transition. This primary result does not extend to the full
sensitivity grid: across the 54 configurations the grid contains **636 non-self
automaton edges**, concentrated at `min_count=2` (324 edges; for `k≥2`, all 168
non-self edges occur at `min_count=2`). The remaining 312 non-self edges are
`k=1` transitions, which occur at every support filter.

### 3.4 Sensitivity and stability

- The full 54-configuration grid reproduces the same qualitative picture:
  the maximum `|context − Markov-1|` log-loss gap anywhere in the grid is
  **0.0013 nats** (ε: `4e-5`), i.e. no configuration yields a meaningful
  predictive gain.
- Class count (distinct ε-states) ranges **1–3** across the grid; retained
  histories range **1–7** (the high retained-history counts are low-support
  fragments at `k=3, min_count=2`). Compression — histories merged into a
  shared state — occurs **only at `min_count=2`**, in 12 of the 18 folds (all
  non-constant runs) for `k=2,3`; `k=1` and `min_count∈{5,10}` never merge.
- Degenerate outcomes are recorded explicitly: 324 of 972 grid folds are
  one-state, none are no-mapped-history.
- Co-membership stability (leave-one-seed-out Jaccard over shared history
  pairs): every available value is **1.0**. Available values are confined to
  `min_count=2` (144 of 972 fold-pairs), where merged pairs exist; at
  `min_count∈{5,10}` no pair is joined so the Jaccard is unavailable (not
  zero). Available values by `k`: `k=1 → 0`, `k=2 → 72`, `k=3 → 72`. The
  Jaccard of 1.0 means the same histories land in the same classes across all
  three held-out folds — the grouping is stable where it is non-trivial — but
  that stability is only exercised at the most permissive support filter.

### 3.5 Synthetic controls (separate from real findings)

| Control | Markov-1 | Context | ε | Interpretation |
|---------|----------|---------|---|----------------|
| Constant | 0.0005 nats, acc 1.00 | ≈ Markov-1 | ≈ Markov-1 | perfect persistence |
| First-order Markov | 0.3997 | 0.4019 | 0.4017 | no higher-order gain |
| Second-order (XOR) | 0.4633, acc 0.666 | 0.0015, acc 1.00 | 0.001, acc 1.00 | **structure recovered** |

The second-order control (where `X_t = X_{t-2} ⊕ X_{t-1}` makes the first-order
conditional uniform but the second-order conditional deterministic) is
recovered by context and ε (log loss ≈ 0) while Markov-1 cannot (log loss
0.463 nats ≈ ln 2 over two-thirds of positions). This pins that the pipeline
can recover *this* higher-order structure when it is present. It does **not**
by itself prove that the real-data null result is purely a property of the
data: sparsity, the `min_count` support filter, and the finite `k`/`h` remain
possible contributors.

---

## 4. Answers to the six mandatory questions

1. **Which history length gives the most stable structure?**
   The stability evidence does **not** discriminate `k=2` from `k=3`: both give
   identical availability counts (72 of 972 fold-pairs) and Jaccard 1.0 wherever
   available, while `k=1` yields no computable co-membership (every history is a
   singleton state). `k=2` is chosen as the primary configuration for its
   preregistration and interpretability (fewer, higher-support histories), not
   because it is measurably *more stable* than `k=3`.

2. **How many ε-classes arise?**
   One to three per fold at the primary configuration (1 for the six constant
   `dlvo_classic` runs, 2–3 elsewhere). At the primary support filter
   (`min_count=5`) no compression occurs — class count equals retained-history
   count. At `min_count=2` the same folds compress a few low-support histories,
   but the number of ε-states stays 1–3 across the whole grid.

3. **Are these classes predictively useful?**
   Only trivially. Each class is a self-persistent macrostate, so the "useful"
   prediction is "stay in the same state" — which Markov-1 already achieves
   (99.77 % accuracy). The classes add no information beyond the observed
   macrostate on this dataset.

4. **Does the ε-approximation beat the Markov-1 baseline?**
   **No.** Mean held-out log loss is 0.017590 nats (context/ε) versus 0.017584
   (Markov-1) — a 6·10⁻⁶-nat difference — with identical accuracy. Across the
   whole grid the largest gap is 0.0013 nats. No significance is claimed from
   three seeds, and none would survive the tiny effect size.

5. **Can the classes be traced to attractor roles or cluster families?**
   Descriptively yes, causally no. The classes correspond one-to-one to the
   three Team-2 macrostates (`large_cluster`, `tetra_like`,
   `loose_four_cluster`): each class *is* a persistent cluster identity. There
   is **no evidence** for attractor basins, reorganization paths, or
   latent causal roles — in the primary configuration no cross-state
   transition is observed. With 22 changes, the data cannot distinguish
   "persistent attractor" from "rare noise".

6. **In what sense is the result an ε-machine, and in what sense only an
   approximation?**
   It is an ε-machine **approximation**: finite history length `k` (not the
   infinite past), finite horizon `h`, empirically estimated distributions with
   additive smoothing, a greedy non-transitive representative grouping with a
   distance threshold (not an exact predictive-equivalence relation), and a
   `min_count` support filter. It is **not** an exact ε-machine (minimal,
   sufficient, equivalence-class representation), which would require infinite
   histories, exact distributions, and a true equivalence relation.

---

## 5. Preregistered hypotheses

- **H1 (compactness and stability) — not supported at the primary filter,
  weakly supported at the most permissive filter.** At `min_count=5` (primary)
  no two histories are ever merged (class count = retained-history count), so
  there is no compression. At `min_count=2`, 12 of 18 folds merge a few
  low-support histories (typically 3 histories → 2 states), and the
  leave-one-seed-out co-membership Jaccard is 1.0 wherever computable, meaning
  the grouping is stable across held-out folds where it is non-trivial. The
  compression gain is small (one state saved in a minority of folds) and
  limited to the most permissive support filter.
- **H2 (predictive value) — not supported.** No log-loss improvement over
  Markov-1; accuracy, coverage, fallback rates, and per-seed variation are
  reported alongside and show no separation. Across the 18 primary folds,
  ε per-fold log loss ranges `0.0005–0.1153` nats, accuracy and mapped coverage
  range `0.985–1.000`, and fallback rate ranges `0–1.50 %` (per-seed values are
  in `model_comparison.csv` and the page's seed table).
- **H3 (interpretation) — partially supported.** Classes correspond
  descriptively to the three macrostates, but there is no evidence of causal
  roles or attractor basins; interpretation is limited to naming the
  persistent cluster identities.

---

## 6. Limitations

The strongest limitation is stated up front and must not be hidden: **18,000
frames contain only 22 state changes**, so no multi-state machine is required
where the data do not support one. The machine is one to three disconnected
self-loops, one per retained macrostate. Additional limitations: three seeds preclude significance testing;
`h` only reaches 2; the greedy grouping is order-dependent by design; and the
additive smoothing and `min_count` filter are pragmatic choices that shrink
toward persistence. The report deliberately separates observation,
approximation, and interpretation.

---

## 7. Artifacts

Processed data (`data/processed/`): `model_comparison.csv`,
`sensitivity_results.csv`, `stability.csv`, `markov_matrices.csv`,
`context_distributions.csv`, `context_distances.csv`,
`history_state_mapping.csv`, `epsilon_states.csv`, `epsilon_transitions.csv`,
`epsilon_state_sequence.csv`, `synthetic_validation.csv`,
`experiment_grid.json`.

Figures (`figures/`): `data_support.png`, `markov_heatmaps.png`,
`future_distributions.png`, `context_distances.png`, `primary_automaton.png`,
`model_comparison.png`, `sensitivity.png`, `synthetic_second_order.png`.

Notebooks (`notebooks/`): `01_markov_baseline.ipynb`,
`02_future_distributions.ipynb`, `03_grouping_and_states.ipynb`,
`04_automaton_and_evaluation.ipynb` — thin, executable views over `src/`.

---

## 8. Review fixes

A review found one critical artifact inconsistency and several important
figure/notebook/test/report issues. All were fixed from a single code version,
and every derived artifact was regenerated from that version. Test counts and
test names in this section are historical records of the review round in which
they were written; the current verification is **131 Python tests and 32 Node
tests** (see §8.4 for current commands).

### 8.1 Critical — `class_count` counted histories, not states

`src/pipeline.py::_evaluate_fold` defined `class_count = len(fit["mapping"])`,
the number of *mapped histories* rather than the number of *distinct ε-states*.
This forced `class_count == retained_histories` everywhere, so the committed
`sensitivity_results.csv` disagreed with the mapping in `experiment_grid.json`.
Concretely, `cl_retarded/PMBC`, held-out seed 0,
`k=2,h=1,threshold=0.05,min_count=2` reported `class_count=3` while the JSON
mapped three histories into two states (`E0` holding
`large_cluster|tetra_like` and `tetra_like|tetra_like`). Fixed to
`class_count = len(fit["groups"])`. After regeneration a full cross-check finds
**0 inconsistencies** between the CSV `class_count` and the JSON distinct-state
count across all 54 configs × 18 folds.

Report corrections: compression does occur at `min_count=2` (12 of 18 folds, for
`k=2,3`; never at `k=1` or `min_count∈{5,10}`); class count (states) ranges
1–3 while retained histories range 1–7; the available co-membership Jaccard
(1.0, confined to `min_count=2`) reflects genuinely stable merged pairs, not
"trivial singleton classes". The primary-only no-compression result (at
`min_count=5`) remains supported.

### 8.2 Important fixes

1. **Fold-keyed figures/notebooks** — `plot_markov_heatmap` no longer refits all
   18 runs; it renders the primary fold's precomputed `markov_matrices`
   artifact. Notebooks 01 and 02 now read `run_experiment` fold artifacts
   instead of fitting pooled/all-data models. The module's "no fitting" claim
   is now true.
2. **Matched sensitivity reference** — `plot_sensitivity` computes the Markov
   baseline per `k` at `h=1` (Markov log loss depends only on `(k, h)`, not on
   threshold or `min_count`), instead of averaging over the whole grid.
3. **Parallel symbol-labelled transitions** — `plot_automaton` builds a
   `MultiDiGraph` (via the new `automaton_graph`) so two emitted symbols on one
   source/target pair stay separate; edges are drawn as offset arcs.
4. **`k=2` "most stable" claim** — corrected to a tie/non-discriminating
   statement (identical availability counts and Jaccard 1.0 for `k=2` and
   `k=3`); `k=2` is justified by preregistration and interpretability.
5. **Synthetic-control interpretation** — softened to "recovers this specific
   higher-order process", not a proof that the real-data null is purely a data
   property.

### 8.3 Covering tests

- `test_predictions_target_exact_eligible_indices_and_symbols` — pins exact
  eligible indices `range(k, len-h+1)` and actual targets `sequence[t]` via a
  hand-computed log loss; also covers a *retained* history whose held-out next
  symbol was absent from training (finite log loss).
- `test_class_count_is_distinct_states_not_mapped_histories` — `class_count`
  equals the number of distinct states in the mapping, and compression actually
  occurs at `threshold=0.05, min_count=2`.
- `test_run_experiment_is_reproducible` — identical DataFrames across two runs.
- `test_automaton_graph_preserves_parallel_transitions_and_filters` — two
  symbols on one source/target pair stay separate, and `min_prob` filtering
  actually drops low-probability edges.

### 8.4 Verification commands and outputs

```bash
.venv/bin/python -m pytest -q
# historical at this review round: 115 passed (current suite: 131 Python, 32 Node)

.venv/bin/jupyter nbconvert --to notebook --execute --inplace \
  --ExecutePreprocessor.timeout=3600 notebooks/0*.ipynb
# 4 notebooks executed, 0 error outputs

.venv/bin/python -m src.pipeline --experiment   # regenerate all artifacts
md5sum data/processed/*.csv data/processed/*.json > /tmp/f1.md5
.venv/bin/python -m src.pipeline --experiment
md5sum data/processed/*.csv data/processed/*.json > /tmp/f2.md5
diff /tmp/f1.md5 /tmp/f2.md5   # -> identical (deterministic)
```

### 8.5 Second review round — self-loop rendering regression

A scoped re-review found one Important regression in the first fix:
`plot_automaton`'s manual `FancyArrowPatch` passed identical start/end
coordinates for self-loops, so `arc3,rad=0.3` collapsed to a zero-length
(invisible) path, and edge labels sat on the node midpoint (colliding with node
labels). Because the primary automaton is entirely self-loops, this degraded the
required figure.

**Fix.** Self-loops now use explicit nonzero geometry via
`_self_loop_geometry(x, y)`, which returns distinct start/end points straddling
the node (so the `arc3` connection draws a visible arc) and a label position
offset above the loop apex. Regular parallel edges keep their per-edge arc
offsets; labels are placed outside the loop. Confirmed the degenerate path has
extent 0.0 while the fixed path has extent ≈0.59 in data units.

**Behavioral test** (`test_plot_automaton_renders_a_visible_self_loop`): renders
a single self-loop and asserts the `FancyArrowPatch` path has nonzero extent
(`> 1e-6`); this fails on the zero-length geometry and passes only with the fix.
`test_self_loop_geometry_is_nonzero_and_label_is_offset` pins that the geometry
helper returns distinct start/end points and an externally placed label.
(These are the two new tests added in that round; the suite grew 115 → 117
then. The current suite is 131 Python and 32 Node tests.)

**Report alignment.** Regenerating the figure surfaced that the illustrative
"richest fold" resolves deterministically to `vdw_only`/`fatty_acid`, seed 1
(not `cl_retarded`/`fatty_acid`, seed 0 as §3.3 previously named). Both are
three-self-loop machines with the same qualitative structure; §3.3's fold name
and support table were updated to match the actual figure.

**Verification.**
```bash
.venv/bin/python -m pytest -q
# historical at this review round: 117 passed (current suite: 131 Python)

.venv/bin/jupyter nbconvert --to notebook --execute --inplace \
  --ExecutePreprocessor.timeout=3600 notebooks/0*.ipynb
# 4 notebooks executed, 0 error outputs

.venv/bin/python -m src.pipeline --experiment   # regenerate primary_automaton.png
md5sum figures/primary_automaton.png data/processed/*.csv data/processed/*.json > /tmp/g1.md5
.venv/bin/python -m src.pipeline --experiment
md5sum figures/primary_automaton.png data/processed/*.csv data/processed/*.json > /tmp/g2.md5
diff /tmp/g1.md5 /tmp/g2.md5   # -> identical (deterministic)
```
