# Team 3 — ε-Machine Approximation from Simulated Macrostate Time Series

## Executive summary

We reconstructed a **data-driven ε-machine approximation** from Team 2's discrete
macrostate sequences (18 fair N=20 runs, 1,000 frames each) and compared it
fairly against a first-order Markov baseline and a finite-context predictor
under leave-one-seed-out evaluation.

The honest headline is a **null result for higher-order structure**: the data
contain only **22 within-run state changes across 18,000 frames**, so every
history is essentially its own self-persistent macrostate. The fitted machine
collapses to a handful of **disconnected self-loops** — one per macrostate —
with **no cross-transitions**. There is **no measurable predictive gain over
Markov-1**, and **no compression** of histories into shared causal classes.
The second-order synthetic control confirms the pipeline *does* recover
higher-order structure when it is present, so the null result is a property of
the data, not of the method.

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

**Retained-history count equals class count in every fold**: no two histories
were ever merged. The ε-machine therefore performs **no compression** — each
retained history is its own class.

### 3.3 The primary automaton

The richest fold (`cl_retarded`/`fatty_acid`, held-out seed 0) is three
disconnected self-loops:

| State | History | Support | Dominant future |
|-------|---------|---------|-----------------|
| E0 | `large_cluster·large_cluster` | 1,211 | `large_cluster` 99.75 % |
| E1 | `tetra_like·tetra_like` | 769 | `tetra_like` 99.87 % |
| E2 | `loose_four_cluster·loose_four_cluster` | 11 | `loose_four_cluster` 90.9 % |

Each state has exactly one self-loop with probability 1.0 (the emitted symbol is
the state's own persistent macrostate). **No cross-state edge is observed in
any fold** — the 22 changes across 18,000 frames never accumulate enough
evidence within a two-seed training fold to form a connecting transition.

### 3.4 Sensitivity and stability

- The full 54-configuration grid reproduces the same qualitative picture:
  the maximum `|context − Markov-1|` log-loss gap anywhere in the grid is
  **0.0013 nats** (ε: `4e-5`), i.e. no configuration yields a meaningful
  predictive gain.
- Class count ranges 1–7 across the grid; the 7-state extremes occur only at
  `k=3, min_count=2` where low-support histories fragment into singleton
  states.
- Degenerate outcomes are recorded explicitly: 324 of 972 grid folds are
  one-state, none are no-mapped-history.
- Co-membership stability (leave-one-seed-out Jaccard over shared history
  pairs): every available value is **1.0**. Available values by `k`:
  `k=1 → 0` (all histories singleton, no pair joined), `k=2 → 72`,
  `k=3 → 72` of 972 fold-pairs. The perfect stability reflects trivial
  singleton classes, not a recovered invariant structure.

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
detects higher-order structure when it exists — confirming the real-data null
result is a data property.

---

## 4. Answers to the six mandatory questions

1. **Which history length gives the most stable structure?**
   `k=2`. `k=1` yields only singleton classes (no co-membership is computable);
   `k=2` and `k=3` both give stable mappings (Jaccard 1.0 where available), but
   `k=3` adds low-support histories that fragment into more states without any
   predictive gain. `k=2` is the most stable *and* interpretable choice, which
   is why it is the primary configuration.

2. **How many ε-classes arise?**
   One to three per fold at the primary configuration (1 for the six constant
   `dlvo_classic` runs, 2–3 elsewhere). No compression occurs: class count
   equals retained-history count everywhere.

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
   latent causal roles — no cross-state transition is observed. With 22
   changes, the data cannot distinguish "persistent attractor" from "rare
   noise".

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

- **H1 (compactness and stability) — not supported as compression.** No two
  histories are ever merged (class count = retained-history count). The
  leave-one-seed-out co-membership is 1.0 wherever computable, but only because
  classes are trivial singletons.
- **H2 (predictive value) — not supported.** No log-loss improvement over
  Markov-1; accuracy, coverage, fallback rates, and per-seed variation are
  reported alongside and show no separation.
- **H3 (interpretation) — partially supported.** Classes correspond
  descriptively to the three macrostates, but there is no evidence of causal
  roles or attractor basins; interpretation is limited to naming the
  persistent cluster identities.

---

## 6. Limitations

The strongest limitation is stated up front and must not be hidden: **18,000
frames contain only 22 state changes**, so no multi-state machine is required
where the data do not support one. The machine is three (or one) disconnected
self-loops. Additional limitations: three seeds preclude significance testing;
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
