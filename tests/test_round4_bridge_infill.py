"""Round 4, bridge infill: the fine-pitch problem, the solid-only solver, mass matching, and the record."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from scipy import ndimage

from formfollowsforce import fem3d
from formfollowsforce.bridge_infill import (
    element_stiffness_from_C,
    fine_bridge,
    grid_infill,
    gyroid_infill,
    keep_supported,
    match_mass,
    solve_solid,
    upsample,
)
from formfollowsforce.problems import bridge

ROOT = Path(__file__).resolve().parents[1]


def test_fine_bridge_at_r1_is_problems_bridge():
    p = bridge(20, 6, 8)
    fb = fine_bridge(20, 6, 8, 1)
    assert np.array_equal(p.forces, fb.forces)
    assert np.array_equal(p.fixed, fb.fixed)


@pytest.mark.parametrize("r", [2, 3])
def test_fine_bridge_keeps_total_force_and_footprints(r):
    fb = fine_bridge(20, 6, 8, r)
    assert np.allclose(fb.forces.sum(axis=0), [-1.0, -1.0, -1.0])
    assert np.all(fb.forces[0::3] == 0.0) and np.all(fb.forces[1::3] == 0.0)
    nx, ny, nz = 20 * r + 1, 6 * r + 1, 8 * r + 1
    fixed_z = fb.fixed[2::3].reshape(nx, ny, nz)
    fixed_x = fb.fixed[0::3].reshape(nx, ny, nz)
    # Left bearing pinned on x in [0, 1] coarse units, right roller on [19, 20].
    assert fixed_x[: r + 1, :, 0].all() and not fixed_x[r + 1 :, :, 0].any()
    assert fixed_z[19 * r :, :, 0].all() and not fixed_z[r + 1 : 19 * r, :, 0].any()
    # Midspan patch covers x in [9, 11], y in [2, 4] coarse units.
    patch = fb.forces[2::3, 2].reshape(nx, ny, nz)[:, :, -1] != 0
    xs, ys = np.nonzero(patch)
    assert (xs.min(), xs.max(), ys.min(), ys.max()) == (9 * r, 11 * r, 2 * r, 4 * r)


def test_solid_only_solver_matches_full_grid_solve():
    rng = np.random.default_rng(0)
    nelx, nely, nelz = 12, 4, 6
    p = bridge(nelx, nely, nelz)
    solid = p.passive_solid.copy()
    solid[:, 1:3, :] |= rng.random((nelx, 2, nelz)) < 0.7
    solid, _ = keep_supported(solid, p.passive_solid)
    ours = solve_solid(solid, p.forces, p.fixed, rtol=1e-10)
    # Reference: every element in the matrix, void at 1e-12, direct solve.
    edof = fem3d.element_dof_map(nelx, nely, nelz)
    K = fem3d.assemble(np.where(solid, 1.0, 1e-12), fem3d.element_stiffness(1.0, 0.3), edof)
    free = np.flatnonzero(~p.fixed)
    from scipy.sparse.linalg import spsolve

    Kff = K[free][:, free].tocsc()
    ref = [float(p.forces[free, k] @ spsolve(Kff, p.forces[free, k])) for k in range(3)]
    assert np.allclose(ours["compliance_per_case"], ref, rtol=1e-6)
    assert max(ours["residual_per_case"]) < 1e-8


def test_element_size_scaling_axial_bar():
    """A clamped bar under end tension: refinement changes the answer by little, and both are near FL/(EA)."""
    L, a = 16, 2
    solid = np.ones((L, a, a), dtype=bool)
    out = {}
    for r in (1, 2):
        nx, ny, nz = L * r + 1, a * r + 1, a * r + 1
        n = 3 * nx * ny * nz
        fixed = np.zeros(n, dtype=bool)
        forces = np.zeros((n, 1))
        ids = np.arange(nx * ny * nz).reshape(nx, ny, nz)
        fixed[3 * ids[0].ravel()] = True
        fixed[3 * ids[0, 0, 0] + 1] = fixed[3 * ids[0, 0, 0] + 2] = True
        fixed[3 * ids[0, -1, 0] + 2] = True
        end = ids[-1].ravel()
        forces[3 * end, 0] = 1.0 / end.size
        out[r] = solve_solid(upsample(solid, r), forces, fixed, h=1.0 / r)["compliance_sum"]
    exact = L / (a * a)  # F = 1, E = 1
    assert abs(out[1] / exact - 1.0) < 0.03
    assert abs(out[2] / exact - 1.0) < 0.03


def test_element_stiffness_from_isotropic_C():
    ke = element_stiffness_from_C(fem3d.isotropic_matrix(1.0, 0.3))
    assert np.allclose(ke, fem3d.element_stiffness(1.0, 0.3), atol=1e-12)


def test_match_mass_is_exact_and_connected():
    p = bridge(20, 6, 8)
    anchor = p.passive_solid
    envelope = np.zeros_like(anchor)
    envelope[:, 1:5, :] = True
    envelope &= ~anchor
    r = 2
    env_f, anc_f = upsample(envelope, r), upsample(anchor, r)
    target = int(anc_f.sum() + 0.45 * env_f.sum())
    shape = env_f.shape
    for build, hi in ((lambda s: gyroid_infill(shape, 6, s), 6.0), (lambda s: grid_infill(shape, 6, s), 6.0)):
        solid, info = match_mass(build, env_f, anc_f, target, 0.0, hi)
        assert int(solid.sum()) == target == info["solid_count"]
        assert not np.any(solid & ~(env_f | anc_f))
        labels, count = ndimage.label(solid)
        assert count == 1


RECORD = ROOT / "results" / "round4_bridge.json"


@pytest.mark.skipif(not RECORD.exists(), reason="run scripts/round4_bridge_infill.py")
def test_recorded_round4_bridge_is_consistent():
    rec = json.loads(RECORD.read_text())
    variants = rec["variants"]
    assert set(variants) == {"solid", "gyroid", "gyroid_graded", "grid_graded"}
    counts = {v["solid_voxels"] for v in variants.values()}
    assert len(counts) == 1, "variants must have the same solid voxel count"
    r = rec["refinement_r"]
    assert counts.pop() == rec["coarse"]["solid_voxels"] * r**3
    for v in variants.values():
        assert all(c > 0 for c in v["compliance_per_case"])
        assert np.isclose(sum(v["compliance_per_case"]), v["compliance_sum"])
        assert max(v["residual_per_case"]) < 1e-6
    best = min(variants, key=lambda k: variants[k]["compliance_sum"])
    assert rec["best_overall"] == best
    assert rec["solid_wins"] == (best == "solid")
    hom = rec["homogenization_check"]
    assert hom["min_eigenvalue"] > 0.0
    assert np.isclose(hom["coarse_solid"]["compliance_sum"], 11.334, atol=5e-3)
    for row in rec["cstar_resolution"]["rows"]:
        assert row["E100"] > 0.0 and row["C11"] > 0.0
    for sweep in rec["sensitivity"]:
        assert len({v["solid_voxels"] for v in sweep["variants"].values()}) == 1
