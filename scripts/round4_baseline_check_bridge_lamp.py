"""Round-4 follow-up check: are the bridge and lamp baselines perforated by the solid-count trim?

    python scripts/round4_baseline_check_bridge_lamp.py

Same question as scripts/round4_chair_baseline_check.py, for the two other 3-D
designs. ``match_solid_count`` peels voxels with at least four solid face
neighbors, which perforates one-element plates. For each design this reports
how many voxels the trim removed, the reported ratio, and the ratio against the
untrimmed baseline (which has more solid, so the ratio against it is a lower
bound for an unperforated baseline of equal count). Simulation only.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from formfollowsforce import problems
from formfollowsforce.problems import bridge, lamp_stand, match_solid_count, warren_truss
from formfollowsforce.topopt import reanalyze

ROOT = Path(__file__).resolve().parents[1]


def _c(field, problem):
    return reanalyze(field.astype(float), problem.forces, problem.fixed, threshold=None, penal=1.0, rtol=1e-6, precond="amg")["compliance"]


def main() -> None:
    out = {}

    # Bridge: results/bridge.npz holds the trimmed Warren truss; rebuild the untrimmed one.
    d = np.load(ROOT / "results" / "bridge.npz")
    shape = d["xphys"].shape
    problem = bridge(*shape)
    opt = (d["xphys"] >= 0.3).astype(float)  # the reported cut (results/summary.json)
    target = int(opt.sum())
    captured = {}
    original = problems.match_solid_count

    def _capture(field, tgt, protected=None):
        captured["untrimmed"] = (np.asarray(field) >= 0.5).copy()
        return original(field, tgt, protected)

    problems.match_solid_count = _capture
    try:
        trimmed, _ = warren_truss(*shape, problem.passive_solid, target)
    finally:
        problems.match_solid_count = original
    stored = d["baseline"] >= 0.5
    untrimmed = captured["untrimmed"]
    c_opt, c_trim, c_full = _c(opt, problem), _c(stored, problem), _c(untrimmed, problem)
    out["bridge"] = {
        "optimized_solids": target,
        "optimized_compliance": c_opt,
        "stored_baseline_equals_rebuilt": bool(np.array_equal(stored, trimmed >= 0.5)),
        "trimmed_baseline_solids": int(stored.sum()),
        "trimmed_baseline_compliance": c_trim,
        "ratio_trimmed": c_trim / c_opt,
        "untrimmed_solids": int(untrimmed.sum()),
        "voxels_removed_by_trim": int((untrimmed & ~stored).sum()),
        "untrimmed_compliance": c_full,
        "ratio_untrimmed_lower_bound": c_full / c_opt,
    }
    print("bridge", json.dumps(out["bridge"]), flush=True)

    # Lamp stand: results/lamp_stand.npz stores the untrimmed baseline; round2_structures trims it.
    d = np.load(ROOT / "results" / "lamp_stand.npz")
    shape = d["xphys"].shape
    problem = lamp_stand(*shape)
    opt = (d["xphys"] >= 0.5).astype(float)
    protected = problem.passive_solid if problem.passive_solid is not None else np.zeros(shape, dtype=bool)
    untrimmed = d["baseline"] >= 0.5
    trimmed, delta = match_solid_count(untrimmed.astype(float), int(opt.sum()), protected)
    trimmed = trimmed >= 0.5
    c_opt, c_trim, c_full = _c(opt, problem), _c(trimmed, problem), _c(untrimmed, problem)
    out["lamp_stand"] = {
        "optimized_solids": int(opt.sum()),
        "optimized_compliance": c_opt,
        "trimmed_baseline_solids": int(trimmed.sum()),
        "trim_delta": int(delta),
        "trimmed_baseline_compliance": c_trim,
        "ratio_trimmed": c_trim / c_opt,
        "untrimmed_solids": int(untrimmed.sum()),
        "voxels_removed_by_trim": int((untrimmed & ~trimmed).sum()),
        "untrimmed_compliance": c_full,
        "ratio_untrimmed_lower_bound": c_full / c_opt,
    }
    # Bracket from the other side: the largest unperforated column of the same family
    # (conventional_lamp's radius sweep) with no more solids than the stand. Less
    # material, so the ratio against it is an upper bound.
    best = None
    for radius in np.linspace(0.08, 0.46, 18):
        col = np.zeros(shape, dtype=bool)
        ix, iy = np.meshgrid(np.arange(shape[0]), np.arange(shape[1]), indexing="ij")
        dx, dy = (ix + 0.5) / shape[0] - 0.5, (iy + 0.5) / shape[1] - 0.5
        col[(dx * dx + dy * dy) <= radius * radius, :] = True
        if problem.passive_void is not None:
            col &= ~problem.passive_void
        col |= protected
        if int(col.sum()) <= int(opt.sum()):
            best = (float(radius), col)
    if best is not None:
        c_small = _c(best[1], problem)
        out["lamp_stand"].update({
            "smaller_column_radius_fraction": best[0],
            "smaller_column_solids": int(best[1].sum()),
            "smaller_column_compliance": c_small,
            "ratio_smaller_column_upper_bound": c_small / c_opt,
        })
    print("lamp_stand", json.dumps(out["lamp_stand"]), flush=True)
    (ROOT / "results" / "baseline_untrimmed_check_bridge_lamp.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
