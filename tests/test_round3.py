"""Binary load-path check and the unit-to-SI scaling identities."""

import numpy as np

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
