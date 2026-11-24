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
    "decodeRuns",
    "experimentFor",
    "initPage",
    "metricText",
    "runsForSelection",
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
