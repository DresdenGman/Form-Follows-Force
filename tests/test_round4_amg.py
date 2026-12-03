"""Round 4: smoothed-aggregation AMG as a CG preconditioner.

The geometric multigrid V-cycle does not converge at the SIMP void contrast
E0/Emin = 1e9 (docs/DESIGN.md). The algebraic preconditioner is built from the
assembled matrix, so it is checked here on exactly that contrast against a
direct solve and against the Jacobi-CG path every earlier round used.
"""

import numpy as np
import pytest
from scipy.sparse.linalg import spsolve

from formfollowsforce import fem3d
from formfollowsforce.problems import chair_bone
from formfollowsforce.topopt import reanalyze

pytest.importorskip("pyamg")


def _contrast_field(shape, seed=3):
    rng = np.random.default_rng(seed)
    x = rng.random(shape)
    # Voids at 1e-9 next to solid: the contrast that broke geometric multigrid.
    x = np.where(x > 0.55, 1.0, np.where(x < 0.25, 0.0, x))
    return 1e-9 + x**3 * (1 - 1e-9)


def test_rigid_body_modes_are_in_the_null_space():
    shape = (3, 2, 4)
    K = fem3d.assemble(np.ones(shape), fem3d.element_stiffness(), fem3d.element_dof_map(*shape))
    R = fem3d.rigid_body_modes(*shape)
    assert R.shape == (K.shape[0], 6)
    assert np.max(np.abs(K @ R)) < 1e-10 * np.max(np.abs(K.diagonal()))


def test_amg_cg_matches_direct_solve_at_simp_contrast():
    problem = chair_bone(12, 8, 16)
    shape = (12, 8, 16)
    moduli = _contrast_field(shape)
    moduli[problem.passive_solid] = 1.0
    K = fem3d.assemble(moduli, fem3d.element_stiffness(), fem3d.element_dof_map(*shape))
    free = np.flatnonzero(~problem.fixed)
    exact = np.zeros_like(problem.forces)
    Kff = K[free][:, free].tocsc()
    for col in range(problem.forces.shape[1]):
        exact[free, col] = spsolve(Kff, problem.forces[free, col])
    amg = fem3d.solve(K, problem.forces, problem.fixed, rtol=1e-10, precond="amg", shape=shape)
    jac = fem3d.solve(K, problem.forces, problem.fixed, rtol=1e-10)
    for col in range(problem.forces.shape[1]):
        c_exact = problem.forces[:, col] @ exact[:, col]
        assert abs(problem.forces[:, col] @ amg[:, col] - c_exact) <= 1e-7 * abs(c_exact)
        assert abs(problem.forces[:, col] @ jac[:, col] - c_exact) <= 1e-7 * abs(c_exact)


def test_reanalyze_amg_matches_jacobi_on_a_binary_chair():
    problem = chair_bone(12, 8, 16)
    field = np.zeros((12, 8, 16))
    field[problem.passive_solid] = 1.0
    field[:3, :, :] = 1.0  # a back slab down to the floor
    field[-3:, :2, :9] = 1.0
    field[-3:, -2:, :9] = 1.0
    field[problem.passive_void] = 0.0
    field[problem.passive_solid] = 1.0
    a = reanalyze(field, problem.forces, problem.fixed, threshold=None, rtol=1e-9, precond="amg")
    b = reanalyze(field, problem.forces, problem.fixed, threshold=None, rtol=1e-9)
    assert a["compliance"] > 0
    assert abs(a["compliance"] - b["compliance"]) <= 1e-6 * b["compliance"]


def test_unknown_preconditioner_is_refused():
    shape = (2, 2, 2)
    K = fem3d.assemble(np.ones(shape), fem3d.element_stiffness(), fem3d.element_dof_map(*shape))
    fixed = np.zeros(K.shape[0], dtype=bool)
    fixed[:12] = True
    with pytest.raises(ValueError):
        fem3d.solve(K, np.ones(K.shape[0]), fixed, precond="ilu")
