# Session Handoff — Team 1 Interactive Physics Demo

**Date:** 2026-11-17  
**Repository:** `quantanhoi/hauptseminar_trthie`  
**Open PR:** https://github.com/quantanhoi/hauptseminar_trthie/pull/1  
**Feature worktree:** `/home/edward/.local/share/opencode/worktree/37cd79/team1-interactive-physics`  
**Branch:** `team1-interactive-physics`  
**Base:** `main`

## Status at a glance

- The first version was committed as `8b2b84d` and pushed. It is the version
  currently visible in PR #1.
- A second local commit, `2b65c48`, reorganizes the demo into a dedicated
  `team1_forces/interactive/` folder. **This commit is not pushed yet.**
- The local branch is one commit ahead of `origin/team1-interactive-physics`.
- Push is blocked because the cached GitHub credential disappeared when the
  server restarted. The remote branch and PR still show the old layout.
- All work is otherwise complete and tested.

## Immediate next steps

1. Re-authenticate GitHub access in the environment, for example:
   ```bash
   gh auth login
   # or configure a working git credential helper
   ```
2. Push the local folder-reorganization commit:
   ```bash
   cd /home/edward/.local/share/opencode/worktree/37cd79/team1-interactive-physics
   git push
   ```
3. Verify PR #1 now includes:
   - `team1_forces/interactive/index.html`
   - `team1_forces/interactive/interactive.test.mjs`
   - `team1_forces/interactive/README.md`
   - updated `team1_forces/README.md`
4. Optionally update the PR body, which currently names the old paths
   `team1_forces/interactive.html` and `team1_forces/tests/interactive.test.mjs`.
5. Merge the PR when reviewed.

## Current local layout

```text
team1_forces/
├── README.md                       # links to interactive/index.html
└── interactive/
    ├── README.md                   # folder usage and test command
    ├── index.html                  # standalone educational page
    └── interactive.test.mjs        # Node physics/structure/accessibility tests
```

The page is still one self-contained HTML file with inline CSS, JavaScript,
and SVG. There are no external assets, libraries, build steps, or server
requirements for normal use.

## What the page does

- Shows two protocells and the **surface gap**, not center distance.
- Explains attraction, electrostatic repulsion, core repulsion, retardation,
  and Brownian motion in plain language.
- Supports three recipes:
  - DLVO (`dlvo`)
  - van der Waals only (`vdw`)
  - retarded Casimir–Lifshitz (`cl_retarded`)
- Controls:
  - material: fatty acid or PMBC
  - salt: 50, 100, 200 mM (DLVO only)
  - thermal motion: low, normal, high
  - distance: pointer drag or keyboard on protocell B
  - Play/Pause and Reset
- Live readouts, directional force arrows, distance zone, simulated time,
  signed force-versus-gap graph, and dynamic explanation.
- Responsive layout; reduced-motion handling; accessible slider exposure;
  visible model limits; no autoplay.

## Verification completed

Run from `team1_forces/interactive/`:

```bash
node --test interactive.test.mjs
```

Result after the folder move: **11/11 tests passed**.

Existing Python suite, run from repository root in an ephemeral `uv`
environment because system Python lacked pytest:

```bash
uv run --with pytest --with numpy --with pandas --with matplotlib --with networkx \
  python -m pytest team1_forces/tests -q
```

Result: **40/40 passed**.

Also passed:

- extracted inline JavaScript through `node --check`
- local-link checks after the folder move
- `git diff --check`
- real Firefox/geckodriver QA before the move, including:
  - model/material/salt/thermal switching
  - DLVO repulsion-to-attraction transition
  - CL weaker than vdW
  - Play/Pause/Reset
  - real pointer drag
  - keyboard distance control
  - pause on simulated `visibilitychange`
  - accessible slider exposure
  - dynamic gap ticks at 0.5 and 200 nm
  - off-chart marker behavior above 100 nm
  - 44 px minimum targets
  - a 306 px content viewport with no horizontal overflow
  - readable narrow chart with sparse ticks

Browser QA evidence from before the move:

- `/tmp/opencode/browser_qa_result.json`
- `/tmp/opencode/team1-interactive-desktop.png`
- `/tmp/opencode/team1-interactive-320-chart.png`

Browser QA was not rerun after the folder-only move; Node and link checks were
rerun and passed.

## Physics implementation

The page uses the same equations and parameters as `team1_forces/src/`:

- `F_vdW = -A_H R_eff / (6L²)`
- `F_el = (B/λ_D) exp(-L/λ_D)`
- `F_core = 12 C L_core¹² / L¹³`
- `r(L) = 1 / (1 + L/L_ret)^2`
- `F_CL,ret = F_vdW r(L)`
- Euler–Maruyama Brownian step with:

```text
dt = 1e-7 s
mobility = 1e8 m/(N s)
force cap = ±20 pN
gap clamp = 0.5–200 nm
```

Materials:

- fatty acid: `A_H = 0.5e-21 J`
- PMBC: `A_H = 5e-21 J`

Debye lengths:

- 50 mM: 1.36 nm
- 100 mM: 0.96 nm
- 200 mM: 0.68 nm

Diffusion settings disclosed in the UI:

- low: `1e-17 m²/s`
- normal: `1e-16 m²/s`
- high: `1e-15 m²/s`

These are explicitly labelled didactic demonstration settings, not fitted
experimental values.

## Review outcome

A fresh-context review found one Critical and five Important issues. All were
fixed and verified:

1. SVG slider was hidden from assistive technology.
2. Gap-bracket end tick was static.
3. Chart marker misleadingly clamped at 100 nm.
4. Chart labels were unreadable at narrow width.
5. Required scientific caveats were hidden in collapsed technical details.
6. Thermal diffusion values and their didactic status were not disclosed.

Relevant regression test:

```text
slider is exposed, limits are visible, and distance visuals stay honest
```

It went RED before the fixes and GREEN afterward. Node suite: **11/11**.

## Deferred minor findings

These are known, non-blocking follow-ups:

- Very-weak force arrows do not follow the force sign.
- The chart’s `0.01 pN` linear-threshold detail remains unstated.
- The default DLVO select option is visually clipped.
- The static Play/Reset onboarding note is replaced by the dynamic salt note.
- Chart geometry/path code is duplicated, and the tested exported path helper
  is not the exact UI helper.
- Positive force-cap and shared-UI-path test coverage remain absent.

## Important scientific and UX caveats

- The page is a **single-pair** demonstration, not the exported 2D ensemble.
- It does **not** demonstrate spontaneous cluster formation.
- vdW and CL are alternative descriptions; they are never added.
- Retarded CL is a simplified educational attenuation factor, not a full
  Lifshitz/Matsubara calculation.
- vdW and CL have no core repulsion in the full 2D model and can produce deep
  overlap there. The pair view clamps the gap instead.
- With default DLVO/PMBC at 100 mM, net force is attractive throughout the
  reachable pair range. Use fatty acid (for example around 2 nm) or higher salt
  to demonstrate DLVO repulsion.
- Snap-confined Firefox could not read the hidden worktree path directly, so
  browser QA served the same file over localhost. The page itself remains
  standalone and requires no server for normal use.

## Commands reference

From the worktree:

```bash
cd /home/edward/.local/share/opencode/worktree/37cd79/team1-interactive-physics

# Re-run interactive checks
cd team1_forces/interactive
node --test interactive.test.mjs

# Inspect branch state
cd ../..
git status --short --branch
git log --oneline --decorate -3

# Push after re-authenticating
git push
```

## Relevant files outside the feature branch

- Session plan:
  `docs/superpowers/plans/2026-11-17-team1-interactive-physics.md`
  in the main checkout (currently untracked there, not part of PR #1).
- This handoff:
  `/home/edward/github/hauptseminar_trthie/HANDOFF.md`
  in the main checkout (not part of PR #1).
