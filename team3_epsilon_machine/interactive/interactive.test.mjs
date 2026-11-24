import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { test } from "node:test";
import vm from "node:vm";

const html = readFileSync(new URL("./index.html", import.meta.url), "utf8");

function dataPayload() {
  const match = html.match(
    /<script id="team3-data" type="application\/json">([\s\S]*?)<\/script>/,
  );
  assert.ok(match, "team3-data block must exist");
  return JSON.parse(match[1]);
}

function loadApi() {
  const match = html.match(/<script id="team3-script">([\s\S]*?)<\/script>/);
  assert.ok(match, "team3-script executable block must exist");
  const sandbox = {};
  vm.createContext(sandbox);
  vm.runInContext(match[1], sandbox, { filename: "team3-script.js" });
  assert.ok(sandbox.Team3Interactive, "Team3Interactive must be global");
  return sandbox.Team3Interactive;
}

const data = dataPayload();
const api = loadApi();

function cssDeclarationsFor(selector) {
  const style = html.match(/<style>([\s\S]*?)<\/style>/);
  assert.ok(style, "the page must contain an inline stylesheet");
  const blocks = style[1].matchAll(/([^{}]+)\{([^{}]*)\}/g);
  for (const block of blocks) {
    const selectors = block[1].split(",").map((part) => part.trim());
    if (!selectors.includes(selector)) continue;
    const declarations = {};
    for (const entry of block[2].split(";")) {
      const separator = entry.indexOf(":");
      if (separator === -1) continue;
      declarations[entry.slice(0, separator).trim()] = entry
        .slice(separator + 1)
        .trim();
    }
    return declarations;
  }
  return null;
}


test("decodeRuns expands every run-length encoded sequence to 1,000 frames", () => {
  const decoded = api.decodeRuns(data.encodedRuns);
  assert.equal(Object.keys(decoded).length, 18);
  for (const [runId, entry] of Object.entries(data.encodedRuns.runs)) {
    const sequence = decoded[runId];
    assert.ok(Array.isArray(sequence), `${runId} must decode to an array`);
    assert.equal(sequence.length, 1000, `${runId} must have 1,000 frames`);
    assert.equal(sequence.length, entry.counts.reduce((a, b) => a + b, 0));
  }
  const defaultRunId = "cl_retarded_A5.0e-22_I100_N20_s0";
  const defaultRun = decoded[defaultRunId];
  assert.equal(defaultRun.length, 1000);
  const defaultEncoding = data.encodedRuns.runs[defaultRunId];
  const expectedLarge = defaultEncoding.symbols.reduce(
    (total, symbol, index) =>
      symbol === "large_cluster" ? total + defaultEncoding.counts[index] : total,
    0,
  );
  assert.equal(
    defaultRun.filter((symbol) => symbol === "large_cluster").length,
    expectedLarge,
  );
});

test("decodeRuns rejects a malformed run-length encoding", () => {
  assert.throws(
    () =>
      api.decodeRuns({
        runs: { bad: { symbols: ["large_cluster", "tetra_like"], counts: [2] } },
      }),
    /length|counts/i,
  );
});

test("runsForSelection selects exactly one real run for a full selection", () => {
  const runs = api.runsForSelection(data, {
    model: "cl_retarded",
    material: "fatty_acid",
    seed: 0,
  });
  assert.equal(runs.length, 1);
  assert.equal(runs[0].runId, "cl_retarded_A5.0e-22_I100_N20_s0");
  assert.equal(runs[0].model, "cl_retarded");
  assert.equal(runs[0].material, "fatty_acid");
  assert.equal(runs[0].seed, 0);
  assert.equal(runs[0].filteredChanges, 3);
});

test("runsForSelection returns no run for an absent combination", () => {
  assert.deepEqual(
    api.runsForSelection(data, {
      model: "dlvo_classic",
      material: "PMBC",
      seed: 999,
    }),
    [],
  );
  assert.deepEqual(
    api.runsForSelection(data, {
      model: "not_a_model",
      material: "fatty_acid",
      seed: 0,
    }),
    [],
  );
});

test("experimentFor selects the complete fold for the exact configuration and held-out seed", () => {
  const selection = {
    model: "cl_retarded",
    material: "fatty_acid",
    seed: 0,
    k: 2,
    h: 1,
    threshold: 0.1,
    min_count: 5,
  };
  const experiment = api.experimentFor(data, selection);
  assert.ok(experiment, "the primary configuration fold must exist");
  assert.deepEqual(JSON.parse(JSON.stringify(experiment.configuration)), {
    k: 2,
    h: 1,
    threshold: 0.1,
    minCount: 5,
    alpha: 0.5,
  });
  assert.equal(experiment.fold.model, "cl_retarded");
  assert.equal(experiment.fold.material, "fatty_acid");
  assert.equal(experiment.fold.heldOutSeed, 0);
  assert.equal(experiment.fold.markovMatrix.length, 9);
  assert.ok(
    experiment.fold.scores.some((score) => score.predictor === "markov1"),
  );

  const sourceConfig = data.configurations.find(
    (config) =>
      config.k === 2 &&
      config.h === 1 &&
      config.threshold === 0.1 &&
      config.minCount === 5,
  );
  const sourceFold = sourceConfig.folds.find(
    (fold) =>
      fold.model === "cl_retarded" &&
      fold.material === "fatty_acid" &&
      fold.heldOutSeed === 0,
  );
  assert.deepEqual(
    JSON.parse(JSON.stringify(experiment.fold)),
    JSON.parse(JSON.stringify(sourceFold)),
  );

  for (const seed of [1, 42]) {
    const other = api.experimentFor(data, { ...selection, seed });
    assert.equal(other.fold.heldOutSeed, seed);
    assert.notDeepEqual(other.fold.markovMatrix, experiment.fold.markovMatrix);
  }
});

test("experimentFor never falls back to another fold or configuration", () => {
  const base = {
    model: "cl_retarded",
    material: "fatty_acid",
    seed: 0,
    k: 2,
    h: 1,
    threshold: 0.1,
    min_count: 5,
  };
  assert.equal(api.experimentFor(data, { ...base, k: 9 }), null);
  assert.equal(api.experimentFor(data, { ...base, h: 9 }), null);
  assert.equal(api.experimentFor(data, { ...base, threshold: 0.33 }), null);
  assert.equal(api.experimentFor(data, { ...base, min_count: 99 }), null);
  assert.equal(api.experimentFor(data, { ...base, seed: 999 }), null);
  assert.equal(api.experimentFor(data, { ...base, material: "steel" }), null);
});

test("metricText distinguishes unavailable values from measured zero", () => {
  assert.equal(api.metricText(null), "Unavailable");
  assert.equal(api.metricText(undefined), "Unavailable");
  assert.equal(api.metricText(Number.NaN), "Unavailable");
  assert.equal(api.metricText(Number.POSITIVE_INFINITY), "Unavailable");
  assert.equal(api.metricText(0), "0.000");
  assert.equal(api.metricText(0.123456), "0.123");
  assert.equal(api.metricText(0.123456, 2), "0.12");
  assert.equal(api.metricText(1, 0), "1");
});

test("the page exposes only the documented browser-independent helpers", () => {
  assert.equal(typeof api.decodeRuns, "function");
  assert.equal(typeof api.runsForSelection, "function");
  assert.equal(typeof api.experimentFor, "function");
  assert.equal(typeof api.metricText, "function");
  assert.equal(typeof api.initPage, "function");
  assert.deepEqual(Object.keys(api).sort(), [
    "automatonEdge",
    "automatonEdgeKey",
    "automatonEdges",
    "automatonHitTargets",
    "automatonNodes",
    "classMembers",
    "decodeRuns",
    "experimentFor",
    "focusGraphTarget",
    "gridRows",
    "historyDetail",
    "historyFromKey",
    "historyKey",
    "historyLabel",
    "initPage",
    "metricText",
    "nodeDetail",
    "runsForSelection",
    "scoreFor",
    "seedEvaluation",
    "sensitivityFor",
    "stabilityFor",
    "stabilityGrid",
    "stateCounts",
    "syntheticRows",
  ]);
});

test("the page uses native selectors, semantic headings, and visible status", () => {
  for (const id of ["model-select", "material-select", "seed-select"]) {
    assert.match(html, new RegExp(`<select[^>]+id="${id}"`), `${id} select`);
  }
  assert.match(html, /<label[^>]+for="model-select"/);
  assert.match(html, /<label[^>]+for="material-select"/);
  assert.match(html, /<label[^>]+for="seed-select"/);
  assert.match(html, /<h1[\s>]/);
  assert.match(html, /<h2[\s>]/);
  assert.match(html, /<h3[\s>]/);
  assert.match(html, /<p[^>]+id="data-error"[^>]+role="alert"/);
  assert.match(html, /id="data-error"[^>]*hidden/);
  assert.match(html, /id="run-summary"/);
  assert.match(html, /id="timeline-svg"/);
  assert.match(html, /id="markov-heatmap"/);
  assert.match(html, /id="markov-table"/);
});

test("SVG charts have titles and descriptions and the heatmap has a text table", () => {
  assert.match(html, /<svg[\s\S]*?<title[\s>]/);
  assert.match(html, /<svg[\s\S]*?<desc[\s>]/);
  assert.match(
    html,
    /<details[\s\S]*?<summary[^>]*>[^<]*(?:text|table)[^<]*<\/summary>/i,
  );
  assert.match(html, /id="markov-table"/);
  assert.match(html, /role="img"/);
});

test("the standalone page has no external runtime assets", () => {
  assert.doesNotMatch(html, /<script[^>]+\bsrc=/i);
  assert.doesNotMatch(html, /<link[^>]+\brel=["']?stylesheet/i);
  assert.doesNotMatch(html, /https?:\/\//i);
  assert.doesNotMatch(html, /<iframe[\s>]/i);
});

test("responsive accessibility basics and sparse-data caveats are visible", () => {
  assert.match(html, /min-height:\s*44px/);
  assert.match(html, /:focus-visible/);
  assert.match(html, /@media\s*\([^)]*max-width/);
  assert.match(html, /prefers-reduced-motion/);
  assert.match(html, /22 within-run state changes|22 filtered changes/i);
  assert.match(html, /ε-machine approximation|epsilon-machine approximation/i);
  assert.match(html, /sparse/i);
  assert.match(html, /N=50|N\s*=\s*50/);
  assert.match(html, /one persistent state/i);
});


test("disclosure summary controls receive an effective 44 px target", () => {
  const summaryCount = (html.match(/<summary[\s>]/g) || []).length;
  assert.equal(summaryCount, 2, "the page has two disclosure summaries");
  const summary = api && cssDeclarationsFor("summary");
  assert.ok(summary, "a summary selector rule must exist");
  const minimum = Number.parseFloat(summary["min-height"]);
  assert.ok(
    Number.isFinite(minimum) && minimum >= 44,
    `summary min-height must be at least 44px, got ${summary["min-height"]}`,
  );
  const flexTarget =
    summary.display === "flex" && summary["align-items"] === "center";
  const padding =
    Number.parseFloat(summary["padding-block"] || summary["padding-top"] || "0") ||
    0;
  assert.ok(
    flexTarget || padding > 0,
    "summary must add vertical alignment or padding inside its 44px target",
  );
});

const primarySelection = Object.freeze({
  model: "cl_retarded",
  material: "fatty_acid",
  seed: 0,
  k: 2,
  h: 1,
  threshold: 0.1,
  min_count: 5,
});

function foldFor(overrides) {
  const experiment = api.experimentFor(data, {
    ...primarySelection,
    ...(overrides || {}),
  });
  assert.ok(experiment, "the requested fold must exist in the payload");
  return experiment.fold;
}

test("history helpers key, decode, and label a k-history", () => {
  assert.equal(
    api.historyKey(["large_cluster", "tetra_like"]),
    "large_cluster|tetra_like",
  );
  assert.equal(api.historyKey([]), null);
  assert.equal(api.historyKey(null), null);
  assert.deepEqual([...api.historyFromKey("large_cluster|tetra_like")], [
    "large_cluster",
    "tetra_like",
  ]);
  assert.equal(api.historyFromKey(null), null);
  assert.equal(
    api.historyLabel(["large_cluster", "loose_four_cluster"]),
    "Large cluster → Loose four-cluster",
  );
  assert.equal(api.historyLabel([]), "Unavailable");
});

test("historyDetail reveals the exact mapped class and precomputed future distribution", () => {
  const fold = foldFor();
  const detail = api.historyDetail(fold, ["large_cluster", "large_cluster"]);
  assert.equal(detail.key, "large_cluster|large_cluster");
  assert.equal(detail.mapped, true);
  assert.equal(detail.state, "E0");
  assert.equal(detail.support, 1211);
  assert.equal(detail.status, "mapped");
  assert.equal(detail.distribution.length, 3);
  assert.equal(detail.dominant, "large_cluster");
  assert.ok(
    Math.abs(detail.dominantProbability - 0.9975227085053675) < 1e-12,
  );
  assert.match(detail.statusText, /E0/);
  assert.doesNotMatch(detail.statusText, /fallback/i);
  assert.deepEqual(
    [...detail.distribution.map((row) => row.future.join("|"))],
    ["large_cluster", "tetra_like", "loose_four_cluster"],
  );
});

test("historyDetail gives an explicit fallback status for an unmapped real history", () => {
  const detail = api.historyDetail(foldFor(), ["large_cluster", "tetra_like"]);
  assert.equal(detail.mapped, false);
  assert.equal(detail.state, null);
  assert.equal(detail.support, null);
  assert.equal(detail.distribution.length, 0);
  assert.equal(detail.status, "fallback");
  assert.match(detail.statusText, /not a retained history/i);
  assert.match(detail.statusText, /support threshold/i);
  assert.match(detail.statusText, /fallback/i);
  assert.equal(api.historyDetail(null, ["large_cluster"]), null);
});

test("classMembers and nodeDetail use only the selected fold's precomputed artifacts", () => {
  const fold = foldFor();
  assert.deepEqual(
    [...api.classMembers(fold, "E0").map((member) => member.key)],
    ["large_cluster|large_cluster"],
  );
  assert.equal(api.classMembers(fold, "E9").length, 0);

  const node = api.nodeDetail(fold, "E0");
  assert.equal(node.state, "E0");
  assert.equal(node.memberCount, 1);
  assert.equal(node.dominant, "large_cluster");
  assert.equal(node.distribution.length, 1);
  assert.deepEqual(
    [...node.distribution.map((row) => [row.symbol, row.target, row.count, row.probability])],
    [["large_cluster", "E0", 1208, 1]],
  );
  assert.equal("totalSupport" in node, false, "no derived support roll-up is exposed");

  const deepFold = foldFor({ k: 3, h: 2, threshold: 0.2, min_count: 2 });
  const multiState = Object.keys(deepFold.mapping).reduce((found, key) => {
    if (found) return found;
    const state = deepFold.mapping[key];
    return api.classMembers(deepFold, state).length > 1 ? state : null;
  }, null);
  assert.ok(multiState, "the deep configuration must contain a multi-history class");
  const multi = api.nodeDetail(deepFold, multiState);
  assert.ok(multi.memberCount > 1);
  assert.deepEqual(
    [...multi.distribution.map((row) => [row.symbol, row.target, row.count, row.probability])],
    [...api.automatonEdges(deepFold)
      .filter((edge) => edge.source === multiState)
      .map((edge) => [edge.symbol, edge.target, edge.count, edge.probability])],
  );
  assert.equal(api.nodeDetail(deepFold, "E9"), null);
});

test("every node aggregate is exactly the precomputed automaton outgoing distribution", () => {
  let checked = 0;
  let folds = 0;
  for (const configuration of data.configurations) {
    for (const fold of configuration.folds) {
      folds += 1;
      const nodes = api.automatonNodes(fold);
      for (const nodeId of nodes) {
        const node = api.nodeDetail(fold, nodeId);
        assert.ok(node, `${fold.model}/${fold.material}/${fold.heldOutSeed} ${nodeId}`);
        const expected = [...api.automatonEdges(fold)
          .filter((edge) => edge.source === nodeId)
          .map((edge) => [edge.symbol, edge.target, edge.count, edge.probability])];
        assert.deepEqual(
          [...node.distribution.map((row) => [row.symbol, row.target, row.count, row.probability])],
          expected,
          `${fold.model}/${fold.material}/${fold.heldOutSeed} ${nodeId}`,
        );
        assert.equal(
          node.dominant,
          expected.length
            ? expected.reduce((best, row) => (row[3] > best[3] ? row : best))[0]
            : null,
        );
        checked += 1;
      }
    }
  }
  assert.equal(folds, 972);
  assert.ok(checked > 1500, `checked ${checked} node details`);
});

test("stateCounts selects each predictor's count from the same fold artifacts", () => {
  let contradictoryFolds = 0;
  for (const configuration of data.configurations) {
    for (const fold of configuration.folds) {
      const counts = api.stateCounts(fold);
      const markovSources = new Set(fold.markovMatrix.map((row) => row.source));
      const epsilonClasses = new Set(Object.values(fold.mapping));
      assert.equal(counts.markov1, markovSources.size);
      assert.equal(counts.context, Object.keys(fold.mapping).length);
      assert.equal(counts.epsilon, epsilonClasses.size);
      if (counts.markov1 !== counts.epsilon) contradictoryFolds += 1;
    }
  }
  assert.ok(
    contradictoryFolds > 0,
    "the payload must contain folds whose Markov source count differs from the epsilon class count",
  );
  assert.equal(api.stateCounts(null), null);
});

test("automaton lookups return symbol-labelled edges from the same selected fold", () => {
  const fold = foldFor();
  assert.deepEqual([...api.automatonNodes(fold)], ["E0", "E1", "E2"]);
  assert.equal(api.automatonEdges(fold).length, 3);
  const edge = api.automatonEdge(fold, "E0", "large_cluster", "E0");
  assert.equal(edge.count, 1208);
  assert.equal(edge.probability, 1);
  assert.equal(api.automatonEdge(fold, "E0", "tetra_like", "E0"), null);
  assert.deepEqual(api.automatonEdge(fold, "E0", "large_cluster"), edge);
  assert.equal(api.automatonEdgeKey(edge), "E0|large_cluster|E0");
  assert.equal(api.automatonEdge(null, "E0", "large_cluster", "E0"), null);
  assert.equal(api.automatonNodes(null).length, 0);

  const deepFold = foldFor({ k: 3, h: 2, threshold: 0.2, min_count: 2 });
  const nonSelf = api.automatonEdges(deepFold).find(
    (candidate) => candidate.source !== candidate.target,
  );
  assert.ok(nonSelf, "the deep fold must contain a non-self transition");
  assert.deepEqual(
    api.automatonEdge(deepFold, nonSelf.source, nonSelf.symbol, nonSelf.target),
    nonSelf,
  );
});

test("one-state machines expose a single self-loop and one member history", () => {
  const experiment = api.experimentFor(data, {
    model: "dlvo_classic",
    material: "PMBC",
    seed: 0,
    k: 1,
    h: 1,
    threshold: 0.05,
    min_count: 2,
  });
  assert.ok(experiment);
  const fold = experiment.fold;
  assert.equal(api.automatonNodes(fold).length, 1);
  assert.equal(fold.automaton.length, 1);
  assert.equal(fold.automaton[0].source, fold.automaton[0].target);
  const key = Object.keys(fold.mapping)[0];
  const detail = api.historyDetail(fold, api.historyFromKey(key));
  assert.equal(detail.state, fold.mapping[key]);
  const node = api.nodeDetail(fold, detail.state);
  assert.equal(node.memberCount, 1);
  assert.equal(node.outgoing.length, 1);
  assert.equal(node.outgoing[0].source, node.outgoing[0].target);
});

test("scores and stability keep measured zero distinct from unavailable evidence", () => {
  const fold = foldFor();
  const markov = api.scoreFor(fold, "markov1");
  assert.equal(markov.fallbackRate, 0);
  assert.equal(api.metricText(markov.fallbackRate), "0.000");
  assert.equal(api.scoreFor(fold, "global"), null);
  assert.equal(api.scoreFor(null, "markov1"), null);

  const stability = api.stabilityFor(data, primarySelection, "0-1");
  assert.ok(stability);
  assert.equal(stability.jaccard, null);
  assert.equal(api.metricText(stability.jaccard), "Unavailable");
  assert.equal(api.stabilityFor(data, { ...primarySelection, k: 9 }, "0-1"), null);
  assert.equal(api.stabilityFor(data, primarySelection, "0-999"), null);

  assert.equal(
    api.sensitivityFor(data, { ...primarySelection, predictor: "epsilon" })
      .classCount,
    3,
  );
  assert.equal(
    api.sensitivityFor(data, { ...primarySelection, predictor: "epsilon", seed: 999 }),
    null,
  );
});

test("seedEvaluation matches every per-seed score, class count, and automaton", () => {
  const rows = api.seedEvaluation(data, primarySelection);
  assert.deepEqual([...rows.map((row) => row.seed)], [0, 1, 42]);
  for (const row of rows) {
    assert.equal(row.available, true);
    const experiment = api.experimentFor(data, {
      ...primarySelection,
      seed: row.seed,
    });
    assert.ok(experiment);
    const epsilonScore = api.scoreFor(experiment.fold, "epsilon");
    assert.equal(row.scores.epsilon.logLoss, epsilonScore.logLoss);
    assert.equal(row.scores.markov1.logLoss, api.scoreFor(experiment.fold, "markov1").logLoss);
    assert.equal(row.automatonEdges, experiment.fold.automaton.length);
    assert.equal(
      row.classCount,
      api.sensitivityFor(data, {
        ...primarySelection,
        seed: row.seed,
        predictor: "epsilon",
      }).classCount,
    );
  }
  assert.notEqual(rows[0].scores.epsilon.logLoss, rows[2].scores.epsilon.logLoss);

  const missing = api.seedEvaluation(data, { ...primarySelection, k: 9 });
  assert.equal(missing.length, 3);
  assert.ok(
    missing.every(
      (row) =>
        row.available === false &&
        row.scores.epsilon === null &&
        row.classCount === null,
    ),
  );
});

test("gridRows and stabilityGrid cover the exact precomputed grid only", () => {
  const grid = api.gridRows(data, { ...primarySelection, predictor: "epsilon" });
  assert.equal(grid.length, 54);
  assert.ok(
    grid.every(
      (row) =>
        row.model === primarySelection.model &&
        row.material === primarySelection.material &&
        row.heldOutSeed === primarySelection.seed &&
        row.predictor === "epsilon",
    ),
  );
  assert.deepEqual([...new Set(grid.map((row) => row.k))].sort((a, b) => a - b), [1, 2, 3]);
  assert.deepEqual([...new Set(grid.map((row) => row.h))].sort((a, b) => a - b), [1, 2]);
  assert.deepEqual(
    [...new Set(grid.map((row) => row.threshold))].sort((a, b) => a - b),
    [0.05, 0.1, 0.2],
  );
  assert.deepEqual(
    [...new Set(grid.map((row) => row.minCount))].sort((a, b) => a - b),
    [2, 5, 10],
  );
  for (const row of grid) {
    const experiment = api.experimentFor(data, {
      ...primarySelection,
      k: row.k,
      h: row.h,
      threshold: row.threshold,
      min_count: row.minCount,
    });
    const states = new Set(Object.values(experiment.fold.mapping));
    assert.equal(row.classCount, states.size);
    assert.equal(row.retainedHistories, Object.keys(experiment.fold.mapping).length);
  }
  assert.equal(
    api.gridRows(data, { ...primarySelection, model: "not_a_model", predictor: "epsilon" }).length,
    0,
  );

  const stability = api.stabilityGrid(data, {
    ...primarySelection,
    pair: "0-1",
  });
  assert.equal(stability.length, 54);
  assert.ok(
    stability.every(
      (row) =>
        row.pair === "0-1" &&
        row.model === primarySelection.model &&
        row.material === primarySelection.material,
    ),
  );
  assert.ok(stability.some((row) => row.jaccard === null));
  assert.ok(
    stability.every(
      (row) => row.jaccard === null || typeof row.jaccard === "number",
    ),
  );
  assert.equal(
    api.stabilityGrid(data, { ...primarySelection, pair: "0-999" }).length,
    0,
  );
});

test("synthetic rows stay separate from real sensitivity rankings", () => {
  const synthetic = api.syntheticRows(data);
  assert.equal(synthetic.length, 27);
  assert.ok(synthetic.every((row) => row.model === "synthetic"));
  assert.equal(api.syntheticRows(data, "second_order").length, 9);
  assert.deepEqual(api.syntheticRows(data, "not_a_control"), []);
  assert.equal(api.syntheticRows(null).length, 0);

  const real = api.gridRows(data, { ...primarySelection, predictor: "epsilon" });
  assert.equal(real.length, 54);
  assert.ok(real.every((row) => row.model !== "synthetic"));
  assert.equal(
    api.sensitivityFor(data, {
      ...primarySelection,
      model: "synthetic",
      material: "constant",
      predictor: "epsilon",
    }),
    null,
  );
});

test("changing seed or parameters never reuses another fold's mapping", () => {
  const fold0 = foldFor();
  const fold1 = foldFor({ seed: 1 });
  const foldK1 = foldFor({ k: 1, h: 1 });
  const key2 = "large_cluster|large_cluster";
  const key1 = "large_cluster";

  assert.equal(api.historyDetail(fold0, api.historyFromKey(key2)).state, fold0.mapping[key2]);
  assert.equal(api.historyDetail(fold1, api.historyFromKey(key2)).state, fold1.mapping[key2]);
  assert.equal(api.historyDetail(foldK1, api.historyFromKey(key1)).state, foldK1.mapping[key1]);

  const k1Context = foldK1.contexts.find(
    (row) => api.historyKey(row.history) === key1,
  );
  assert.ok(k1Context);
  assert.equal(
    api.historyDetail(foldK1, api.historyFromKey(key1)).support,
    k1Context.support,
  );
  assert.ok(
    api.classMembers(fold0, "E0").every((member) => member.key.split("|").length === 2),
  );
  assert.ok(
    api.classMembers(foldK1, foldK1.mapping[key1]).every(
      (member) => member.key.split("|").length === 1,
    ),
  );
});

test("focusGraphTarget restores focus to the re-created graph item", () => {
  const focused = [];
  function fake(attributes, children) {
    return {
      children: children || [],
      getAttribute(name) {
        return attributes[name] === undefined ? null : attributes[name];
      },
      focus() {
        focused.push(attributes["data-node"] || attributes["data-edge"]);
      },
    };
  }
  const layer = fake({}, [
    fake({ "data-node": "E0" }),
    fake({}, [fake({ "data-edge": "E0|large_cluster|E0" })]),
  ]);
  assert.equal(
    api.focusGraphTarget(layer, {
      type: "edge",
      value: "E0|large_cluster|E0",
    }),
    true,
  );
  assert.deepEqual(focused, ["E0|large_cluster|E0"]);
  focused.length = 0;
  assert.equal(api.focusGraphTarget(layer, { type: "node", value: "E0" }), true);
  assert.deepEqual(focused, ["E0"]);
  assert.equal(api.focusGraphTarget(layer, { type: "node", value: "E9" }), false);
  assert.equal(api.focusGraphTarget(null, { type: "node", value: "E0" }), false);
});

test("automaton targets stay at least 44 CSS pixels at every viewport width", () => {
  for (const width of [0, 288, 320, 375, 640, 704, 1200]) {
    const targets = api.automatonHitTargets(width);
    assert.equal(targets.renderedWidth, 704, `${width}px viewport width`);
    assert.ok(
      targets.nodeDiameter >= 44,
      `${width}px viewport: node target ${targets.nodeDiameter}`,
    );
    assert.ok(
      targets.edgeWidth >= 44,
      `${width}px viewport: edge target ${targets.edgeWidth}`,
    );
  }
  assert.match(html, /class="automaton-scroll"/);
  const scroll = cssDeclarationsFor(".automaton-scroll");
  assert.ok(scroll, "an .automaton-scroll rule must exist");
  assert.equal(scroll["overflow-x"], "auto");
  const svg = cssDeclarationsFor(".automaton-svg");
  assert.ok(svg, "an .automaton-svg rule must exist");
  assert.equal(svg["min-width"], "704px");
  assert.equal(svg.width, "704px");
  const hit = cssDeclarationsFor(".edge-hit");
  assert.ok(hit, "an .edge-hit rule must exist");
  assert.equal(hit["stroke-width"], "44");
});

test("linked detail containers scroll their own tables at 320 px", () => {
  for (const id of ["history-detail", "node-detail", "edge-detail"]) {
    const declarations = cssDeclarationsFor(`#${id}`);
    assert.ok(declarations, `#${id} must have a dedicated rule`);
    assert.equal(
      declarations["overflow-x"],
      "auto",
      `#${id} must scroll its tables internally`,
    );
    assert.equal(declarations["max-width"], "100%");
    assert.equal(declarations["min-width"], "0");
  }
});

test("linked-view controls and text alternatives are present and native", () => {
  for (const id of [
    "k-select",
    "h-select",
    "threshold-select",
    "min-count-select",
    "node-select",
    "edge-select",
    "grid-predictor-select",
    "stability-pair-select",
  ]) {
    assert.match(html, new RegExp(`<select[^>]+id="${id}"`), `${id} select`);
    assert.match(html, new RegExp(`<label[^>]+for="${id}"`), `${id} label`);
  }
  for (const id of [
    "configuration-summary",
    "history-detail",
    "future-bars",
    "history-support",
    "distance-heatmap",
    "automaton-svg",
    "automaton-svg-title",
    "automaton-svg-desc",
    "node-detail",
    "edge-detail",
    "automaton-table",
    "score-table",
    "seed-table",
    "class-grid",
    "score-grid",
    "stability-grid",
    "synthetic-table",
  ]) {
    assert.match(html, new RegExp(`id="${id}"`), `${id} view`);
  }
  assert.match(html, /id="automaton-svg"[^>]*role="img"/);
  assert.match(html, /separate criteria/i);
  assert.match(html, /does not declare a winner/i);
  assert.match(html, /not used in any real ranking|never pooled with real results/i);
  assert.match(html, /Aggregate next-symbol distribution/);
  assert.match(html, /only transitions whose updated history is retained/i);
  assert.doesNotMatch(html, /exactly the class distribution/i);
  assert.match(html, /current source macrostates/i);
  assert.match(html, /Source macrostate/);
  assert.doesNotMatch(html, /source histories/i);
  assert.doesNotMatch(html, /Source history/);
  assert.match(
    html,
    /fold-specific history, future, score, and automaton views below use this same fold; the grid views vary the configuration parameters/i,
  );
  assert.doesNotMatch(html, /Every linked view below uses this same fold/i);
  assert.match(html, /Precomputed class\/state count/);
  assert.match(html, /distinct Markov-1 matrix source states/);
  assert.match(html, /focusGraphTarget\(elements\.automatonLayer, focus\)/);
  assert.match(html, /renderAutomaton\(fold, \{ type: "node"/);
  assert.match(html, /renderAutomaton\(fold, \{ type: "edge"/);
  assert.doesNotMatch(
    html,
    /aggregateClassDistribution|totalSupport|weighted by their precomputed supports/,
  );
  assert.doesNotMatch(html, /<input[^>]+id="[^"]*threshold[^"]*"[^>]*type="range"/i);
  assert.doesNotMatch(html, /<input[^>]+type="range"[^>]+id="[^"]*threshold/i);
  assert.doesNotMatch(html, /fitMarkov|groupHistories|group_histories/);
});

test("the configuration selectors expose the exact precomputed values", () => {
  const expectations = {
    "k-select": ["1", "2", "3"],
    "h-select": ["1", "2"],
    "threshold-select": ["0.05", "0.1", "0.2"],
    "min-count-select": ["2", "5", "10"],
  };
  for (const [id, values] of Object.entries(expectations)) {
    const block = html.match(
      new RegExp(`<select[^>]+id="${id}"[\\s\\S]*?</select>`),
    );
    assert.ok(block, `${id} select block`);
    for (const value of values) {
      assert.match(block[0], new RegExp(`value="${value}"`), `${id} ${value}`);
    }
  }
});

test("the default selection is a transition-containing fatty-acid run", () => {
  assert.match(
    html,
    /<option value="cl_retarded"[^>]*selected[^>]*>|selected[^>]*value="cl_retarded"/,
  );
  assert.match(
    html,
    /<option value="fatty_acid"[^>]*selected[^>]*>|selected[^>]*value="fatty_acid"/,
  );
  assert.match(html, /<option value="0"[^>]*selected[^>]*>|selected[^>]*value="0"/);
  const run = data.runs.find(
    (entry) =>
      entry.model === "cl_retarded" &&
      entry.material === "fatty_acid" &&
      entry.seed === 0,
  );
  assert.ok(run);
  assert.ok(run.filteredChanges > 0);
});
