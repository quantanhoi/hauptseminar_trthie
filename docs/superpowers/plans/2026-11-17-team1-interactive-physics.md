# Team 1 Interactive Physics Demo Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build an English, non-expert-friendly, standalone webpage where visitors can manipulate two model protocells and see how attraction, repulsion, and Brownian motion compete.

**Architecture:** Add one self-contained HTML file with inline CSS, JavaScript, and SVG. Keep the numerical force and pair-dynamics calculations as pure functions shared by the browser demo and Node tests; keep DOM rendering and animation in a separate initialization path within the same file. Add one Node test file and a short link in the Team 1 README; do not alter the existing Python simulation library.

**Tech Stack:** HTML5, CSS, vanilla JavaScript, inline SVG, Node.js built-in `node:test` and `vm`, existing Python/pytest suite for regression verification.

**Spec:** `team1_forces/README.md`, `team1_forces/src/constants.py`, `team1_forces/src/potentials.py`, `team1_forces/src/pair_dynamics.py`, and the reduced in-chat design: model, material, salt, thermal motion, draggable distance, Play/Pause, and Reset only.

## Global Constraints

- Write all learner-facing page copy in English; preserve existing model identifiers in code.
- The deliverable must open directly as `team1_forces/interactive.html`; no server, package install, external font, CDN, build step, or JavaScript dependency.
- Use SI units inside force/dynamics calculations; display gap in nm, force in pN, and simulated time in ms.
- Use `R = 500 nm`, `R_eff = R/2`, `kB = 1.380649e-23 J/K`, `T = 298.15 K`, `B = 20 kBT`, `L_core = 0.5 nm`, `C = 0.5 kBT`, `L_ret = 20 nm`, and `p_ret = 2`.
- Materials are exactly `fatty_acid` with `A_H = 0.5e-21 J` and `pmbc` with `A_H = 5e-21 J`; PMBC therefore has ten times the vdW attraction.
- Salt choices are exactly 50, 100, and 200 mM with Debye lengths 1.36, 0.96, and 0.68 nm. Salt affects only the DLVO electrostatic component; disable the control in vdW and CL modes and explain why.
- Thermal choices map to `low = 1e-17`, `normal = 1e-16`, and `high = 1e-15 m²/s`; label them as didactic demonstration settings, not a fitted experimental noise scale.
- Preserve the sign convention: negative force attracts and reduces the surface gap; positive force repels and increases it.
- Never add vdW and CL. DLVO contains electrostatics + non-retarded vdW + core; CL replaces the non-retarded vdW force with `F_vdW * r(L)`.
- Pair dynamics use `dt = 1e-7 s`, mobility `1e8 m/(N s)`, force cap `±20 pN`, and gap clamp `[0.5, 200] nm`, matching `PairBrownian1D` behavior.
- The illustration starts paused at `L = 20 nm`; it is a pair-dynamics demonstration, not evidence of spontaneous many-particle cluster formation.
- State beside the relevant models that vdW and CL have no core repulsion in the full 2D model and can produce deep overlap there; the webpage’s 1D pair clamp only prevents that artifact in this illustration.
- Describe CL retardation as an educational attenuation factor, not a full Lifshitz/Matsubara calculation.
- Use native keyboard-operable controls, visible focus, text labels in addition to color, a text alternative for the SVG, and no autoplay. Respect reduced motion by keeping the demo paused until explicit Play.
- Do not commit or push without explicit user authorization.

## Review Focus

- **DLVO sign changes:** the same settings can be net-repulsive at one gap and net-attractive at another; Task 1 tests signed components and Task 3 checks that arrows and copy follow the net force rather than a fixed model label.
- **Irrelevant salt input:** changing salt in vdW/CL must not silently change the curve; Task 1 tests zero electrostatic/core terms outside DLVO and Task 3 checks the disabled-control explanation.
- **Unstable animation after a long frame:** a backgrounded tab must not cause a huge physics jump; Task 3 limits elapsed time and steps per frame, clamps the gap, and pauses on `visibilitychange`.
- **Distance and scale confusion:** visitors could read circle radius or center spacing as the surface gap; Tasks 2 and 3 label `L` explicitly, keep the drawing not-to-scale notice visible, and test all contact-zone boundaries.
- **Overclaiming the physics:** the page could imply CL is additive, exact, or proves clustering; Task 2 places non-additivity, simplified-model, pair-only, and no-core caveats beside the controls rather than hiding them in technical details.

---

### Task 1: Verified force laws and pair-dynamics kernel

**Files:**
- Create: `team1_forces/tests/interactive.test.mjs`
- Create: `team1_forces/interactive.html` (physics script and minimal valid HTML shell only in this task)
- Consult: `team1_forces/src/constants.py`, `team1_forces/src/potentials.py`, `team1_forces/src/pair_dynamics.py`, `team1_forces/tests/test_potentials.py`, `team1_forces/tests/test_pair_dynamics.py`

**Interfaces:**
- Consumes: established Team 1 constants, equations, sign conventions, and pair bounds.
- Produces: browser-independent `globalThis.Team1Physics` with:
  - `retardationFactor(gapNm: number): number`
  - `forceAtGap(gapNm: number, settings: {model: "dlvo" | "vdw" | "cl_retarded", material: "fatty_acid" | "pmbc", saltMm: 50 | 100 | 200}): {vdW: number, electrostatic: number, core: number, total: number}` where every returned force is in pN and is uncapped.
  - `advanceGap(gapNm: number, settings: {model, material, saltMm, noise: "low" | "normal" | "high"}, normalSample: number): number`, returning one capped, clamped Euler–Maruyama step in nm.
  - `contactZone(gapNm: number): "hard_contact" | "dlvo_zone" | "near_gap" | "meso_gap" | "far_gap" | "separated"`.
- The HTML script calls `initPage()` only when `typeof document !== "undefined"`; Node evaluates the extracted inline script with `vm` without a DOM.

- [ ] **Step 1: Write failing physics tests**

Use `node:test`, `node:assert/strict`, `node:fs`, and `node:vm`. Extract the single inline script from `interactive.html`, evaluate it in a context without `document`, and obtain `Team1Physics`. Before implementation, the test should fail because the HTML file or export does not exist.

Pin these independent reference cases:
- vdW/PMBC at 20 nm returns `vdW = total = -0.520833333 pN` within `1e-9`, with zero electrostatic and core terms.
- CL/PMBC at 20 nm returns `retardationFactor(20) = 0.25` and `total = -0.130208333 pN` within `1e-9`; it does not add vdW again.
- DLVO/PMBC at 2 nm and 100 mM returns `electrostatic = 10.678166500 pN` within `1e-8`; total is the sum of electrostatic, vdW, and core.
- Fatty-acid vdW is exactly one tenth of PMBC vdW at the same gap.
- At 2 nm, DLVO electrostatic force decreases as salt increases through 50 → 100 → 200 mM; changing salt in vdW or CL leaves total unchanged.
- With `normalSample = 0`, vdW/PMBC at 20 nm advances to `19.994791667 nm` within `1e-8`; with identical settings, the absolute stochastic displacement for a nonzero sample is larger for high noise than low noise.
- Repeated extreme steps remain finite and inside `[0.5, 200] nm`; the deterministic force used by `advanceGap` is capped to ±20 pN while `forceAtGap` remains uncapped for display.
- `contactZone` implements strict upper boundaries at 2, 5, 10, 30, and 100 nm, including negative overlap as `hard_contact` and exactly 100 nm as `separated`.

- [ ] **Step 2: Run the tests and confirm the expected failure**

Run: `node --test tests/interactive.test.mjs` from `team1_forces/`.

Expected: FAIL because `interactive.html` or `Team1Physics` is missing, not because the test reference values are calculated with the implementation under test.

- [ ] **Step 3: Implement the pure physics functions in the inline script**

Translate only the force-based equations from `ProtocellForces`; do not use the known-defective `U_cl_retarded_numeric` helper. Clip force-law input at `L_min = 0.2 nm`, calculate each force in SI, then convert to pN. `advanceGap` caps only the total force, applies `drift = mobility * F * dt` and `noise = sqrt(2 D dt) * normalSample`, converts the result back to nm, and clamps to the pair interval.

- [ ] **Step 4: Run the physics tests and syntax check**

Run: `node --test tests/interactive.test.mjs`.

Expected: all Task 1 tests PASS. Also extract the script to a temporary file under `/tmp/opencode` and run `node --check` on it; expect exit code 0.

### Task 2: Learner-first page, visual scene, and force graph

**Files:**
- Modify: `team1_forces/interactive.html`
- Test: `team1_forces/tests/interactive.test.mjs`
- Consult: root `README.md` sections “Physics First: ELI5” and “The Physics in Detail”.

**Interfaces:**
- Consumes: `Team1Physics.forceAtGap`, `retardationFactor`, and `contactZone`.
- Produces: semantic DOM IDs used by initialization: `model`, `material`, `salt`, `noise`, `play`, `reset`, `scene`, `right-particle`, `gap-readout`, `force-readout`, `time-readout`, `zone-readout`, `model-explanation`, `control-explanation`, `force-chart`, `force-curve`, and `force-marker`.

- [ ] **Step 1: Add failing structural checks**

Extend the Node test file with standard-library HTML assertions for exactly one inline script, no external script/stylesheet/image URLs, all required DOM IDs, native `button`/`select` controls, an SVG `<title>` and `<desc>`, a visible not-to-scale statement, and the four required caveats: vdW/CL non-additivity, simplified CL, no core in vdW/CL, and pair-only/no spontaneous-cluster claim.

- [ ] **Step 2: Run structural tests and confirm failure**

Run: `node --test tests/interactive.test.mjs`.

Expected: existing physics tests PASS and new structure tests FAIL on the missing page elements.

- [ ] **Step 3: Build the static instructional layout**

Use this reading order:
1. Title “Why do tiny protocells stick together?” and a two-sentence magnets-on-a-shaking-table introduction.
2. Three labeled concept chips: “Attraction pulls”, “Repulsion pushes”, and “Heat shakes”.
3. A two-column lab on wide screens: interactive SVG scene first, compact controls second; stack scene before controls on narrow screens.
4. Live gap, net force/direction, zone, and simulated-time readouts.
5. A selected-model force-versus-gap graph with a zero line and current-gap marker.
6. A short dynamic “What am I seeing?” panel.
7. A collapsed “Show the equations and model limits” `<details>` section containing the exact formulas, constants, timestep/cap, and interpretation caveats.

Use inline SVG for two circles, a bracket labeled `L = surface gap`, direction arrows, and small random-kick indicators. Keep particle radii visually fixed and explicitly state that the drawing is not to scale. Use text and arrow direction as well as color to distinguish pull from push.

- [ ] **Step 4: Add the reduced controls and plain-language copy**

Model selector choices are DLVO, van der Waals only, and retarded CL. Material choices are Fatty acid and PMBC. Salt choices are 50/100/200 mM. Thermal choices are Low/Normal/High. Play and Reset are native buttons; the initial Play label is “Play”.

Include concise explanations:
- Surface gap is water between the surfaces, not the distance between centers.
- PMBC is ten times stickier than fatty acid in this model.
- More salt shortens the range of DLVO electrostatic repulsion; it does not switch off vdW/CL attraction.
- DLVO adds a short-range core bumper; vdW and CL do not.
- CL’s factor is one at zero gap and decreases with distance, so it only weakens near-field attraction.
- Stronger noise means larger random kicks, not a guaranteed cluster outcome.

- [ ] **Step 5: Draw the selected-model graph without a chart library**

Sample 240 logarithmically spaced gaps from 0.5 to 100 nm. Map gap logarithmically to horizontal SVG coordinates. Map signed force with a symmetric-log transform around zero using a `0.01 pN` linear threshold so both attractive and repulsive branches remain visible; label the vertical sides “Attraction” and “Repulsion” and state the transform in the graph caption. All coordinates and values must remain finite at the endpoints.

- [ ] **Step 6: Add responsive and accessible styling**

Use system fonts, high-contrast text, visible `:focus-visible` outlines, minimum 44 px control targets, and responsive widths without horizontal scrolling at 320 px. Do not autoplay or add decorative motion. Include a `prefers-reduced-motion` rule for cosmetic transitions and a text alternative for every visual meaning.

- [ ] **Step 7: Run structural and physics tests**

Run: `node --test tests/interactive.test.mjs`.

Expected: all physics and structural tests PASS.

### Task 3: Interactive controls, Brownian animation, and dynamic explanation

**Files:**
- Modify: `team1_forces/interactive.html`
- Test: `team1_forces/tests/interactive.test.mjs`

**Interfaces:**
- Consumes: all Task 1 physics functions and Task 2 DOM IDs.
- Produces: one page state object `{model, material, saltMm, noise, gapNm, running, simulatedSeconds}` and `initPage(): void`; no other public application API.

- [ ] **Step 1: Add failing deterministic state-facing tests**

Test the pure kernel behavior used by the UI: changing models selects the intended force recipe; force cap and clamp remain active under high noise; and contact-zone labels change exactly at the displayed thresholds. Add static checks that the script contains no `setInterval`, uses `requestAnimationFrame`, limits any single animation frame to at most 200 dynamics steps, and registers `visibilitychange`, pointer, and keyboard handlers.

- [ ] **Step 2: Run tests and confirm the new interaction checks fail**

Run: `node --test tests/interactive.test.mjs`.

Expected: previous tests PASS and missing-animation/static interaction checks FAIL.

- [ ] **Step 3: Initialize and render the paused default state**

Initialize to DLVO, PMBC, 100 mM, normal thermal motion, gap 20 nm, time zero, and paused. Render all controls, scene positions, arrows, readouts, zone, graph, marker, and dynamic explanation from the single state object. Do not start `requestAnimationFrame` until Play is pressed.

- [ ] **Step 4: Wire controls for immediate comparison**

Changing model, material, salt, or thermal motion preserves the current gap and updates the force/graph/explanation immediately so visitors can compare recipes at the same distance. Disable salt outside DLVO and set its explanation to “Salt only changes the electrostatic part of DLVO; this model has no electrostatic term.” Reset restores every default and pauses. Play toggles to Pause without resetting the trajectory.

- [ ] **Step 5: Implement bounded Brownian animation**

On each animation frame, clamp real elapsed time to 100 ms and run at most 200 fixed `dt = 1e-7 s` steps. Target 2,000 dynamics steps per display second (0.2 ms simulated time per display second), carrying leftover fractional steps in an accumulator. Generate Gaussian samples with Box–Muller, guarding the logarithm against zero. Call `advanceGap` for every step and update `simulatedSeconds` by exactly `dt` per completed step. Pause and clear the previous timestamp when the document becomes hidden.

- [ ] **Step 6: Make distance directly manipulable and keyboard accessible**

Pointer-dragging the right protocell pauses motion and maps horizontal displacement to a clamped gap. Give the same element `role="slider"`, `tabindex="0"`, an accessible label, and current `aria-valuemin/max/now` values; Right/Up increases the gap by 1 nm, Left/Down decreases it by 1 nm, and Shift modifies the step to 10 nm. Release pointer capture on completion/cancellation and rerender after every change.

- [ ] **Step 7: Bind visual explanations to actual values**

Set arrow direction and words from the sign of current net force, not the selected model. Scale arrow length by log magnitude and label the cap when dynamics force is capped. Update the current zone and a one-sentence interpretation, for example “Repulsion currently wins, so the gap tends to grow” or “Attraction currently wins, while thermal motion still adds random kicks.” Mark force magnitude below `0.01 pN` as “very weak on this display scale” rather than exactly zero.

- [ ] **Step 8: Run all automated checks**

Run: `node --test tests/interactive.test.mjs` and the extracted-script `node --check` command.

Expected: all tests PASS and JavaScript syntax is valid.

### Task 4: Documentation, browser QA, and regression verification

**Files:**
- Modify: `team1_forces/README.md`
- Verify: `team1_forces/interactive.html`
- Test: `team1_forces/tests/interactive.test.mjs`

**Interfaces:**
- Consumes: completed standalone demo and automated checks.
- Produces: a discoverable documentation link and final verification evidence.

- [ ] **Step 1: Document the demo without changing existing physics documentation**

Add a short “Interactive physics demo” section immediately after Team 1 Setup. Link to `interactive.html`, say it opens directly in a modern browser without installation, list the four controls and Play/Pause/Reset, and clarify that it illustrates pair dynamics rather than reproducing the exported 2D ensemble.

- [ ] **Step 2: Run the new and existing automated suites**

Run from `team1_forces/`:
- `node --test tests/interactive.test.mjs` — expect all interactive physics/structure checks to pass.
- `.venv/bin/python -m pytest` when the project venv is available; otherwise use the repository’s established pytest environment without installing anything globally — expect the existing Team 1 suite plus any Python-discovered tests to pass.

Run a Python standard-library link check confirming the README’s `interactive.html` target exists and the HTML has no external asset dependencies.

- [ ] **Step 3: Perform browser QA at desktop and narrow widths**

Open `interactive.html` directly in an available modern browser. Verify:
- Initial state is paused and matches the stated defaults.
- Play/Pause/Reset, all selectors, dragging, and keyboard distance controls work.
- Salt is disabled outside DLVO and has a visible effect inside DLVO.
- PMBC attraction is visibly stronger than fatty acid; high thermal motion produces larger random kicks than low.
- DLVO arrows/copy can change from repulsion to attraction with distance; CL remains attractive and weaker than non-retarded vdW at the same positive gap.
- The graph marker and all readouts track the current state; backgrounding and restoring the tab causes no jump.
- At 320 px and a desktop viewport there is no horizontal overflow, clipped control, unreadable graph, or color-only meaning.
- Browser console contains no errors.

If no graphical browser is available, report browser QA as not run rather than claiming it passed; automated checks must still pass.

- [ ] **Step 4: Review the final page against the scientific guardrails**

Read all visible and collapsed copy. Confirm it distinguishes surface gap from center distance, compares rather than adds vdW/CL, describes salt and retardation correctly, labels the pair drawing not to scale, discloses force cap/timestep and noise settings, and makes no claim of spontaneous cluster formation or a full Lifshitz calculation.

- [ ] **Step 5: Report completion evidence without git mutations**

Report the created page and test paths, README link, exact automated test results, and browser-QA result or limitation. Do not commit or push.
