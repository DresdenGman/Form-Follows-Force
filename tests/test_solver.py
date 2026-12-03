"""Numerical checks for the finite-element kernel and the SIMP loop.

The MBB tests compare printed compliance with Andreassen, Clausen, Schevenels,
Lazarov, and Sigmund, Struct Multidisc Optim 43 (2011), Figure 3: 60×20,
volume fraction 0.5, penalization 3, filter radius 2.4.
"""

from __future__ import annotations

import numpy as np
import pytest

from formfollowsforce.fem2d import assemble, element_dof_map, element_stiffness, ndof, solve
from formfollowsforce.fem3d import element_stiffness as ke3
from formfollowsforce.fem3d import ndof as ndof3
from formfollowsforce.filters import DensityFilter
from formfollowsforce.problems import cantilever, mbb_beam
from formfollowsforce.topopt import optimize


def _andreassen_ke(nu: float = 0.3) -> np.ndarray:
    """Closed form printed as equation material in Andreassen et al. 2011, lines 8–12."""
    A11 = np.array([[12, 3, -6, -3], [3, 12, 3, 0], [-6, 3, 12, -3], [-3, 0, -3, 12]], float)
    A12 = np.array([[-6, -3, 0, 3], [-3, -6, -3, -6], [0, -3, -6, 3], [3, -6, 3, -6]], float)
    B11 = np.array([[-4, 3, -2, 9], [3, -4, -9, 4], [-2, -9, -4, -3], [9, 4, -3, -4]], float)
    B12 = np.array([[2, -3, 4, -9], [-3, 2, 9, -2], [4, 9, 2, 3], [-9, -2, 3, 2]], float)
    ke = 1 / (1 - nu**2) / 24 * (
        np.block([[A11, A12], [A12.T, A11]]) + nu * np.block([[B11, B12], [B12.T, B11]])
    )
    return 0.5 * (ke + ke.T)


def test_quad_stiffness_matches_published_eigenvalues():
    ours = element_stiffness(1.0, 0.3)
    ref = _andreassen_ke(0.3)
    assert np.allclose(np.sort(np.linalg.eigvalsh(ours)), np.sort(np.linalg.eigvalsh(ref)), atol=1e-10)
    # Three rigid-body modes.
    assert np.sum(np.abs(np.linalg.eigvalsh(ours)) < 1e-8) == 3


def test_plane_stress_patch_recovers_uniaxial_extension():
    nelx, nely = 8, 4
    ke = element_stiffness()
    edof = element_dof_map(nelx, nely)
    n = ndof(nelx, nely)
    fixed = np.zeros(n, dtype=bool)
    forces = np.zeros(n)
    for iy in range(nely + 1):
        fixed[2 * iy] = True
    fixed[1] = True  # one uy, so the bar can contract laterally
    # Consistent nodal loads for a uniform traction of total force 1.
    traction = 1.0 / nely
    for iy in range(nely):
        for nid in (nelx * (nely + 1) + iy, nelx * (nely + 1) + iy + 1):
            forces[2 * nid] += 0.5 * traction
    displacement = solve(assemble(np.ones((nely, nelx)), ke, edof), forces, fixed)
    right = [displacement[2 * (nelx * (nely + 1) + iy)] for iy in range(nely + 1)]
    assert np.allclose(right, nelx / nely, rtol=1e-8, atol=1e-8)


def test_hex_has_six_rigid_modes_and_passes_tension():
    ke = ke3()
    eigs = np.linalg.eigvalsh(ke)
    assert np.sum(np.abs(eigs) < 1e-7) == 6
    from formfollowsforce.fem3d import assemble, element_dof_map, solve

    nelx = nely = nelz = 4
    n = ndof3(nelx, nely, nelz)
    fixed = np.zeros(n, dtype=bool)
    forces = np.zeros(n)
    ny, nz = nely + 1, nelz + 1
    for iy in range(nely + 1):
        for iz in range(nelz + 1):
            nid = iy * nz + iz
            fixed[3 * nid] = True
    fixed[1] = True
    fixed[2] = True
    for iz in range(nelz + 1):
        fixed[3 * iz + 1] = True
    for iy in range(nely + 1):
        fixed[3 * (iy * nz) + 2] = True
    traction = 1.0 / (nely * nelz)
    for iy in range(nely):
        for iz in range(nelz):
            for nid in (
                nelx * ny * nz + iy * nz + iz,
                nelx * ny * nz + (iy + 1) * nz + iz,
                nelx * ny * nz + iy * nz + iz + 1,
                nelx * ny * nz + (iy + 1) * nz + iz + 1,
            ):
                forces[3 * nid] += 0.25 * traction
    displacement = solve(assemble(np.ones((nelx, nely, nelz)), ke, element_dof_map(nelx, nely, nelz)), forces, fixed)
    ux = []
    for iy in range(nely + 1):
        for iz in range(nelz + 1):
            nid = nelx * ny * nz + iy * nz + iz
            ux.append(displacement[3 * nid])
    assert np.allclose(ux, nelx / (nely * nelz), rtol=1e-8, atol=1e-8)


def test_density_filter_preserves_a_constant_field():
    filt = DensityFilter((12, 18), rmin=2.4)
    field = np.full((12, 18), 0.37)
    assert np.allclose(filt.apply(field), field)


def _mbb(mode: str) -> float:
    problem = mbb_beam(60, 20)
    result = optimize(
        problem.forces, problem.fixed,
        nelx=60, nely=20, volfrac=0.5, penal=3.0, rmin=2.4,
        filter_mode=mode, maxiter=400, change_tol=0.01, store_every=0,
    )
    assert result.converged
    assert abs(result.volume_fraction - 0.5) < 1e-3
    return result.compliance_printed


def test_mbb_sensitivity_matches_andreassen_figure3():
    # Published Figure 3, top-left: c = 216.81
    assert _mbb("sensitivity") == pytest.approx(216.81, abs=0.05)


def test_mbb_density_matches_andreassen_figure3():
    # Published Figure 3, bottom-left: c = 233.71
    assert _mbb("density") == pytest.approx(233.71, abs=0.05)


def test_optimality_criteria_hits_the_volume_and_beats_the_start():
    problem = cantilever(30, 16)
    result = optimize(
        problem.forces, problem.fixed,
        nelx=30, nely=16, volfrac=0.4, penal=3.0, rmin=1.5,
        filter_mode="sensitivity", maxiter=40, store_every=0,
    )
    assert abs(result.volume_fraction - 0.4) < 0.02
    assert result.compliance < result.history[0]["compliance"]


def test_mma_is_feasible_and_improves_compliance():
    problem = cantilever(24, 12)
    result = optimize(
        problem.forces, problem.fixed,
        nelx=24, nely=12, volfrac=0.4, penal=3.0, rmin=1.5,
        filter_mode="density", optimizer="mma", maxiter=25, store_every=0,
    )
    assert abs(result.volume_fraction - 0.4) < 0.03
    assert result.compliance < result.history[0]["compliance"] * 0.95


def test_two_load_cases_run_and_are_reproducible():
    problem = cantilever(20, 10)
    forces = np.column_stack([problem.forces, problem.forces * 0.5])
    kwargs = dict(
        nelx=20, nely=10, volfrac=0.35, penal=3.0, rmin=1.5,
        filter_mode="density", maxiter=12, store_every=0,
    )
    first = optimize(forces, problem.fixed, **kwargs)
    second = optimize(forces, problem.fixed, **kwargs)
    assert abs(first.compliance - second.compliance) < 1e-8
    assert abs(first.volume_fraction - 0.35) < 0.03


def test_recorded_benchmark_file_matches_the_literature():
    import json
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "results" / "benchmarks.json"
    if not path.exists():
        pytest.skip("benchmarks.json is written by fff portfolio")
    data = json.loads(path.read_text())
    assert "simulation" in json.dumps(data) or data["sensitivity"]["kind"] == "simulation"
    assert data["sensitivity"]["compliance_printed"] == pytest.approx(216.81, abs=0.05)
    assert data["density"]["compliance_printed"] == pytest.approx(233.71, abs=0.05)
