"""Round-2 checks: projection, volume match, multigrid on a smooth problem, Euler buckling."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.sparse.linalg import spsolve

from formfollowsforce.buckling import critical_load_factor
from formfollowsforce.fem3d import assemble, element_dof_map, element_stiffness, ndof
from formfollowsforce.filters import tanh_projection
from formfollowsforce.multigrid import GeometricMultigrid
from formfollowsforce.problems import match_solid_count


def test_tanh_projection_is_a_step_at_large_beta():
    beta = 32.0
    eta = 0.5
    low, _ = tanh_projection(np.array([0.0, 0.2]), beta, eta)
    high, _ = tanh_projection(np.array([0.8, 1.0]), beta, eta)
    assert low[0] == pytest.approx(0.0, abs=1e-6)
    assert low[1] < 0.05
    assert high[0] > 0.95
    assert high[1] == pytest.approx(1.0, abs=1e-5)
    _, deriv = tanh_projection(np.array([0.5]), beta, eta)
    assert deriv[0] > 0


def test_match_solid_count_is_exact():
    field = np.ones((8, 8, 8))
    protected = np.zeros_like(field, dtype=bool)
    protected[:, :, 0] = True
    target = int(field.sum()) - 30
    matched, delta = match_solid_count(field, target, protected)
    assert delta == 0
    assert int(matched.sum()) == target
    assert np.all(matched[protected] == 1)


def test_multigrid_matches_a_direct_solve_for_moderate_contrast():
    nelx = nely = nelz = 8
    n = ndof(nelx, nely, nelz)
    fixed = np.zeros(n, dtype=bool)
    ny, nz = nely + 1, nelz + 1
    for iy in range(nely + 1):
        for iz in range(nelz + 1):
            fixed[3 * (iy * nz + iz) : 3 * (iy * nz + iz) + 3] = True
    rng = np.random.default_rng(0)
    moduli = 0.25 + 0.75 * rng.random((nelx, nely, nelz))
    forces = np.zeros(n)
    forces[-1] = -1.0
    ke = element_stiffness()
    edof = element_dof_map(nelx, nely, nelz)
    K = assemble(moduli, ke, edof)
    free = np.flatnonzero(~fixed)
    reference = np.zeros(n)
    reference[free] = spsolve(K[free][:, free], forces[free])
    solved = GeometricMultigrid(nelx, nely, nelz, fixed).solve(moduli, forces, rtol=1e-8)
    assert np.linalg.norm(solved - reference) / np.linalg.norm(reference) < 1e-6


def test_fixed_free_column_buckling_is_near_euler():
    nel, nelz = 4, 32
    n = ndof(nel, nel, nelz)
    ny, nz = nel + 1, nelz + 1
    fixed = np.zeros(n, dtype=bool)
    for ix in range(nel + 1):
        for iy in range(nel + 1):
            nid = ix * ny * nz + iy * nz + 0
            fixed[3 * nid : 3 * nid + 3] = True
    forces = np.zeros(n)
    nodes = [ix * ny * nz + iy * nz + nelz for ix in range(nel + 1) for iy in range(nel + 1)]
    for nid in nodes:
        forces[3 * nid + 2] = -1.0 / len(nodes)
    euler = np.pi**2 * (nel**4 / 12.0) / (4.0 * nelz**2)
    out = critical_load_factor(np.ones((nel, nel, nelz)), forces, fixed, n_modes=6)
    assert out["converged"]
    # Shift-invert returns several modes. The Euler load is among the small
    # positive ones; allow the minimum positive value to sit near it on this mesh.
    assert out["load_factor"] == pytest.approx(euler, rel=0.25)
