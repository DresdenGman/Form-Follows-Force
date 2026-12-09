# CLAUDE.md

Project memory for Claude Code working on **Form Follows Force**.

Repository: https://github.com/DresdenGman/Form-Follows-Force  
Owner: Dresden Goehner (`DresdenGman`).

This file was written for the 3 December 2026 handoff (America/Los_Angeles). If `main` has moved past `e2e120f85ec8a805254444a5a9f747dc05edffff`, re-read the tree before trusting any SHA-specific sentence in the accompanying `HANDOFF.md`.

A sibling design-math project, Tactile Math Atlas, is a separate repository and a separate chat.

## What this is

Algorithmic structural design with SIMP topology optimization and TPMS / lattice geometry for a chair, a lamp stand, and a small bridge model. It is a **simulation study**. No prototype has been printed or load-tested.

The reported design is the **binarized** field. Intermediate densities and discarded β=16 / failed binary cuts are not the published object.

## Commands

```bash
python -m pip install -e ".[dev]"
fff benchmark
pytest
fff portfolio            # official regeneration; slow
# fff portfolio --quick  # smoke test only; never quote as the result
fff render
fff promo
```

Python 3.10+ locally; CI uses 3.11. Headless Blender is optional for stills.

CI (`.github/workflows/ci.yml`) runs the `test` job on **both** `push` and `pull_request`. Both events must be green before merge. PR #5 failed collection on `pull_request` once because of a duplicate test module path (`import file mismatch`) while `push` had looked fine.

## Conventions

- Package in `src/formfollowsforce/`. Surfaces and homogenization live under `src/formfollowsforce/surfaces/`.
- Portfolio numbers belong in `results/` and should be regenerated, not hand-edited in `SUMMARY.md`.
- 3-D linear solves use CG with a Jacobi preconditioner by default; round 4 added an optional smoothed-aggregation AMG preconditioner (`precond="amg"`, pyamg), tested against a direct solve at 10⁹ contrast. Geometric multigrid failed at SIMP contrast \(10^9\); do not silently put it back on the design path.
- UltiMaker PLA 3250 MPa is a **datasheet** modulus (TDS v5.00), not a coupon test of these parts.
- `docs/surfaces/figures/lamp_glow.png` is a Cycles path-traced **render** of the STL files (assumed bulb, opaque PLA, not photometric); the old matplotlib schematic is `lamp_glow_schematic.png`. Neither is a photograph.
- Do not enable GitHub Pages unless Dresden asks.
- Do not delete leftover `cursor/*` branches unless Dresden asks.
- Prefer `results/SUMMARY.md` / JSON when a rounded README cell disagrees, and fix the drift rather than papering over it.

## Hard rules

- Never fabricate measured data, quotes, awards, or personal experiences.
- Simulation numbers only from code that was actually run.
- Leave `TODO(Dresden)` in place. Do not write first-person application prose for Dresden.
- Label renders as renders and datasheet values as datasheet values.
- Physics must hold: positive moduli, matched solid-element or mass counts when you report a ratio, analytic or benchmark checks, hand-checkable units.
- Confirm merge permission with Dresden in this chat. The previous standing rule was: merge after a human look at the renders and green CI on both GitHub events.

## Current backlog (see HANDOFF.md for detail)

Round 4 status (4 December 2026):

1. Skeletal bone chair: done (PR #8, `docs/DESIGN.md` §7d), with an equal-volume run and Blender stills in the follow-up (at equal volume round 3 is about 1.9× stiffer under the sit load). The trimmed conventional baselines are perforated by `match_solid_count`; quote the untrimmed-frame lower bound next to their ratios. Open: Dresden's choice of which chair is reported.
2. Shade on the binary lamp stand: done (PR #7, `docs/surfaces/round4_lamp_fit.md`).
3. ~~Cycles light-transmission render~~ done in round 4 (`scripts/render_lamp_glow_cycles.py`).
4. Bridge de-homogenization under real pedestrian loads: equal-mass solid / uniform gyroid / stress-graded gyroid / graded grid; sections and STL; honest if solid wins.
5. Keep stating: buckling is a post-check; no physical load tests yet.

Round 5 (5 December 2026, branch `claude/fab-chair`): a full-size steel chair designed for laser cutting (`docs/FABRICATION.md`, `scripts/fab_chair.py`, `src/formfollowsforce/fabrication.py`). EN 12520 load magnitudes come from two named public test reports (TÜV SÜD 2025, SGS 2016), not a purchased standard. Material values are nominal S235. The design margins (yield ≥ 2, bar buckling ≥ 3) were chosen here. The governing yield factor is the lowest over the 2.5 / 1.25 / 1 mm meshes. Bar buckling (K = 1) assumes a braced frame; without bracing the sway check with K = 2 legs fails (about 1.41). Round 5b (branch `claude/fab-brace`) added a laser-cut cross-brace (`cross_brace.dxf`), hand-checked under the EN 1728 leg sideways load, not FE; bolt slip is not in it. Round 5c (branch `claude/fab-seat-panel`) added a Kirchhoff plate solver (`src/formfollowsforce/plate.py`, finite differences, simply supported and clamped edges, one-sided line supports) and checked the panel webs with it: the 2 mm seat web would yield, a rib was studied and dropped, the seat panel is 4 mm and the back 2.5 mm. The panels' flat patterns use an assumed bend table and are not released for cutting. Round 5d (branch `claude/fab-tipping`) added a 10 mm heel to the rear foot (`ChairGeometry.heel`, forced solid in every analyzed and cut plate, not in the cached optimization): a free chair tips at about 503 N of back load with the full seat load (was 467 N), by statics, not measured. Round 5e (branch `claude/fab-joints`) added `src/formfollowsforce/joints.py`: EN 1993-1-8 bolt checks, a solid-pixel plane-stress FE with the bolt holes cut out and bolt loads on the holes (calibrated at 0.25 mm against Heywood's Kt), and the EN 1728 leg forward load (1000 N + 400 N, SGS figures; stop positions assumed). The plate as cut from the optimizer failed (yield factor 0.91 leg forward, 1.20 at the sharp post corner); the production plate is reinforced (30 mm post fillet, legs ≥ 28 mm, 20 mm fillets, 2.03 kg per plate, lowest factor 2.34), while the equal-steel comparisons keep the unreinforced plate. The brace's top holes are slots (bolted tight it would carry up to 12 kN). Chair 16.5 kg, tipping 506 N. Report all of this whenever the steel chair is mentioned. Nothing has been cut. `docs/APPLICATION_FIT.md` maps the work to the MIT Maker Portfolio (Dresden's priority) and to Stanford's application, with official links. It has no first-person prose.

Human-only work (prints, load tests, measured tables, personal story) is not yours to invent.
