"""Binary load-path check and the unit-to-SI scaling identities."""

import numpy as np
import pytest

from formfollowsforce.fem3d import ndof
from formfollowsforce.binarize import load_path_report
from formfollowsforce.units import scale_3d


def test_load_path_rejects_a_floating_load():
    solid = np.zeros((6, 4, 8), dtype=bool)
    solid[:, :, 0] = True
    n = ndof(6, 4, 8)
    fixed = np.zeros(n, dtype=bool)
    ny, nz = 5, 9
    for ix in range(7):
        for iy in range(5):
            nid = ix * ny * nz + iy * nz + 0
            fixed[3 * nid : 3 * nid + 3] = True
    forces = np.zeros(n)
    # Top center node, which touches no solid element.
    top = 3 * ny * nz + 2 * nz + 8
    forces[3 * top + 2] = -1.0
    report = load_path_report(solid, forces, fixed)
    assert report["ok"] is False
    assert report["cases"][0]["loaded_nodes_off_solid"] == 1


def test_load_path_accepts_a_solid_column():
    solid = np.ones((4, 4, 6), dtype=bool)
    n = ndof(4, 4, 6)
    fixed = np.zeros(n, dtype=bool)
    ny, nz = 5, 7
    for ix in range(5):
        for iy in range(5):
            nid = ix * ny * nz + iy * nz
            fixed[3 * nid : 3 * nid + 3] = True
    forces = np.zeros(n)
    forces[-1] = -1.0
    assert load_path_report(solid, forces, fixed)["ok"] is True


def test_bar_scaling_matches_strength_of_materials():
    # 10 unit cubes in a line, area 1, E=1, F=1 → δ = 10, c = 10, axial stress = 1.
    # Physical: L = 10 h, A = h², δ = F L / (E A) = F * 10 / (E h), σ = F / h².
    h = 0.002
    force = 10.0
    young = 2.0e9
    out = scale_3d(compliance=10.0, p95_von_mises=1.0, load_factor=4.0, element_size_m=h, force_n=force, young_pa=young)
    assert abs(out["deflection_mm"] - force * 10 / (young * h) * 1e3) < 1e-9
    assert abs(out["p95_von_mises_mpa"] - force / h**2 / 1e6) < 1e-9
    assert abs(out["buckling_load_factor"] - 4.0 * young * h**2 / force) < 1e-9


def test_cantilever_deflection_matches_euler_bernoulli():
    """A slender solid bar, solved in the 3-D kernel and passed through scale_3d.

    Euler–Bernoulli tip deflection is P L³ / (3 E I). The mesh is 48×4×4 unit
    cubes, fixed at x = 0, with a uniform vertical load of total force 1 on
    the free face. Cross-section second moment about the bending axis is
    I = nely · nelz³ / 12. Shear and the discrete section make the finite-
    element tip a few percent off the beam formula; 8% is the allowance.
    """
    from formfollowsforce.fem3d import assemble, element_dof_map, element_stiffness, ndof, solve

    nelx, nely, nelz = 48, 4, 4
    n = ndof(nelx, nely, nelz)
    fixed = np.zeros(n, dtype=bool)
    ny, nz = nely + 1, nelz + 1
    for iy in range(nely + 1):
        for iz in range(nelz + 1):
            nid = iy * nz + iz
            fixed[3 * nid : 3 * nid + 3] = True
    forces = np.zeros(n)
    tip = [nelx * ny * nz + iy * nz + iz for iy in range(nely + 1) for iz in range(nelz + 1)]
    for nid in tip:
        forces[3 * nid + 2] = -1.0 / len(tip)
    moduli = np.ones((nelx, nely, nelz))
    ke0 = element_stiffness()
    edof = element_dof_map(nelx, nely, nelz)
    displacement = solve(assemble(moduli, ke0, edof), forces, fixed, rtol=1e-8)
    dofs = edof.reshape(-1, 24)
    element_energy = np.einsum("ei,ij,ej->e", displacement[dofs], ke0, displacement[dofs])
    compliance = float(np.sum(moduli.ravel() * element_energy))
    second_moment = nely * nelz**3 / 12.0
    beam_unit = nelx**3 / (3.0 * second_moment)
    h = 0.004
    young = 3.25e9
    force = 10.0
    scaled = scale_3d(
        compliance=compliance,
        p95_von_mises=0.0,
        load_factor=None,
        element_size_m=h,
        force_n=force,
        young_pa=young,
    )
    length = nelx * h
    inertia = (nely * h) * (nelz * h) ** 3 / 12.0
    beam_mm = force * length**3 / (3.0 * young * inertia) * 1e3
    # The unit solve itself has to sit near the beam formula before scaling.
    assert compliance == pytest.approx(beam_unit, rel=0.08)
    assert scaled["deflection_mm"] == pytest.approx(beam_mm, rel=0.08)
