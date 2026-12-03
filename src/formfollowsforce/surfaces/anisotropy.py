"""Directional stiffness of a gyroid sheet and a cubic strut grid.

Uniaxial compression along a cube edge is the stiff direction of a cubic
grid. This module rebuilds each lattice so the lab z axis is the crystal
direction under test, then uses :func:`formfollowsforce.surfaces.homogenize.compression_modulus`
(the repo's ``fem3d`` assembly and solve, unchanged). Shear is a separate
cube test: the bottom face is fixed and the top face is loaded sideways.

For a cubic medium the Zener ratio is ``2(S11 - S12) / S44``. ``S11 = 1/E100``
and ``S44 = 1/G``. ``S12`` is recovered from ``E110``. A second estimate from
``E111`` is reported beside it. If the two disagree, the coupon is not behaving
like a homogeneous cubic continuum at this resolution; both numbers are kept.
"""

from __future__ import annotations

import numpy as np

from formfollowsforce.fem3d import assemble, element_dof_map, element_stiffness, ndof, solve
from formfollowsforce.surfaces.homogenize import (
    _node_id,
    _solid_face_nodes,
    compression_modulus,
    match_parameter,
    spanning_solid,
)
from formfollowsforce.surfaces.tpms import tpms_field

DIRECTIONS = {
    "100": np.array([0.0, 0.0, 1.0]),
    "110": np.array([1.0, 1.0, 0.0]),
    "111": np.array([1.0, 1.0, 1.0]),
}


def _basis(direction: np.ndarray) -> np.ndarray:
    """Orthonormal frame whose third column is ``direction``.

    A lab point ``p`` measured from the coupon center has crystal coordinates
    ``R.T @ p``, so the lab z axis lands on the requested crystal direction.
    """
    direction = np.asarray(direction, dtype=float)
    direction = direction / np.linalg.norm(direction)
    helper = np.array([1.0, 0.0, 0.0]) if abs(direction[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    x_axis = np.cross(helper, direction)
    x_axis = x_axis / np.linalg.norm(x_axis)
    y_axis = np.cross(direction, x_axis)
    return np.column_stack([x_axis, y_axis, direction])


def _crystal_coordinates(n: int, direction: np.ndarray) -> np.ndarray:
    coord = np.arange(n) + 0.5
    lab_x, lab_y, lab_z = np.meshgrid(coord, coord, coord, indexing="ij")
    lab = np.stack([lab_x - n / 2.0, lab_y - n / 2.0, lab_z - n / 2.0], axis=-1)
    return lab @ _basis(direction)


def gyroid_oriented(n: int, thickness: float, direction, *, cells: int = 1) -> np.ndarray:
    period = n / float(cells)
    crystal = _crystal_coordinates(n, np.asarray(direction, dtype=float))
    field = tpms_field(
        "gyroid",
        (crystal[..., 0], crystal[..., 1], crystal[..., 2]),
        period,
        float(thickness),
        variant="sheet",
    )
    return field <= 0.0


def grid_oriented(n: int, radius: float, direction, *, cells: int = 1) -> np.ndarray:
    """Circular struts along the crystal axes, through the coupon center."""
    period = n / float(cells)
    crystal = _crystal_coordinates(n, np.asarray(direction, dtype=float))
    folded = np.mod(crystal + period / 2.0, period) - period / 2.0
    distance = np.abs(folded)
    radius2 = float(radius) ** 2
    dx, dy, dz = distance[..., 0], distance[..., 1], distance[..., 2]
    return ((dy * dy + dz * dz) <= radius2) | ((dx * dx + dz * dz) <= radius2) | ((dx * dx + dy * dy) <= radius2)


def match_oriented(kind: str, n: int, target: float, direction, *, cells: int = 1):
    """Bisect thickness or radius so the oriented lattice hits ``target``."""
    if kind == "gyroid":
        low, high = 0.3, 0.45 * n / cells
        builder = lambda value: gyroid_oriented(n, value, direction, cells=cells)
    elif kind == "grid":
        low, high = 0.4, 0.45 * n / cells
        builder = lambda value: grid_oriented(n, value, direction, cells=cells)
    else:
        raise ValueError("kind must be 'gyroid' or 'grid'")
    parameter, solid, fraction = match_parameter(builder, target, low, high, steps=18)
    return {
        "parameter": parameter,
        "solid": solid,
        "volume_fraction": fraction,
        "gap": abs(fraction - target),
    }


def shear_modulus(solid: np.ndarray, *, nu: float = 0.3, void: float = 1e-6) -> dict:
    """Engineering shear modulus: bottom face fixed, top face loaded in x.

    ``G = L / (A C)`` with total force 1. This is the shear stiffness of the
    cube under that boundary condition, not a periodic C44 experiment.
    """
    raw = np.asarray(solid, dtype=bool)
    solid, dropped = spanning_solid(raw)
    nelx, nely, nelz = (int(s) for s in solid.shape)
    moduli = np.where(solid, 1.0, float(void))
    ke0 = element_stiffness(1.0, nu)
    edof = element_dof_map(nelx, nely, nelz)
    stiffness = assemble(moduli, ke0, edof)
    n = ndof(nelx, nely, nelz)
    fixed = np.zeros(n, dtype=bool)
    forces = np.zeros(n)
    for ix, iy in _solid_face_nodes(solid, top=False):
        nid = _node_id(ix, iy, 0, nely, nelz)
        fixed[3 * nid : 3 * nid + 3] = True
    loaded = _solid_face_nodes(solid, top=True)
    # Hold the top face against vertical and transverse drift so the cube
    # shears instead of bending. ux stays free and carries the load.
    for ix, iy in loaded:
        nid = _node_id(ix, iy, nelz, nely, nelz)
        fixed[3 * nid + 1] = True
        fixed[3 * nid + 2] = True
    share = 1.0 / len(loaded)
    for ix, iy in loaded:
        nid = _node_id(ix, iy, nelz, nely, nelz)
        forces[3 * nid] += share
    displacement = solve(stiffness, forces, fixed)
    compliance = float(displacement @ forces)
    if compliance <= 0.0:
        raise RuntimeError("shear compliance was not positive")
    modulus = float(nelz) / (float(nelx * nely) * compliance)
    return {
        "shear": modulus,
        "compliance": compliance,
        "volume_fraction": float(solid.mean()),
        "raw_volume_fraction": float(raw.mean()),
        "dropped_solid_fraction": dropped,
    }


def cubic_constants(e100: float, e110: float, shear: float) -> dict:
    """Recover S12 and the Zener ratio from E100, E110, and G.

    ``1/E110 = S11/2 + S12/2 + 1/(4G)`` with ``S11 = 1/E100``.
    ``A = 2 (S11 - S12) G``.
    """
    s11 = 1.0 / float(e100)
    s12 = 2.0 / float(e110) - s11 - 0.5 / float(shear)
    zener = 2.0 * (s11 - s12) * float(shear)
    return {"S11": s11, "S12": s12, "S44": 1.0 / float(shear), "zener_from_e110": zener}


def zener_from_e111(e100: float, e111: float, shear: float) -> float:
    """Zener ratio using E111 instead of E110, as a cross-check.

    ``1/E111 = S11/3 + 2 S12/3 + 1/(3G)``.
    """
    s11 = 1.0 / float(e100)
    s12 = 1.5 * (1.0 / float(e111) - s11 / 3.0 - 1.0 / (3.0 * float(shear)))
    return 2.0 * (s11 - s12) * float(shear)
