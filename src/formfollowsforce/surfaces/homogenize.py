"""Matched-density compression moduli for a gyroid sheet and a cubic grid.

The 3-D solver in :mod:`formfollowsforce.fem3d` is used as-is. Each coupon
is a cube of unit elements. Solid elements have Young's modulus 1 and void
elements have a small modulus so the matrix stays nonsingular. The bottom
face is fixed in z, the top face is loaded by a unit compressive force on
nodes that touch a solid element, and the sides are free. Effective modulus
is nominal stress over the load-weighted strain:

    E = L / (A * C),    C = U · F,    |F| = 1.

``E/Es`` divides by the modulus of a fully solid coupon under the same
boundary conditions, so a bias from the element or the boundary conditions
is shared. Gibson–Ashby ``E/Es = C ρ^n`` is a log fit to the points that
were actually computed. Three densities do not identify a material law;
the residual is part of the result.
"""

from __future__ import annotations

import numpy as np

from formfollowsforce.fem3d import assemble, element_dof_map, element_stiffness, ndof, solve
from formfollowsforce.surfaces.tpms import tpms_field


def cartesian_lattice(n: int, cells: int, radius: float) -> np.ndarray:
    """Cubic lattice of circular struts along x, y, and z.

    Strut centerlines pass through multiples of ``n / cells``, including the
    boundary, so a strut meets the loaded faces. ``radius`` is in voxel units.
    A circular cross-section is used so the volume fraction can move in smaller
    steps than a square strut on the same voxels.
    """
    if cells < 1 or n < 4:
        raise ValueError("need a positive cell count and at least 4 voxels")
    pitch = n / float(cells)
    coord = np.arange(n) + 0.5
    folded = np.mod(coord, pitch)
    dist = np.minimum(folded, pitch - folded)
    X, Y, Z = np.meshgrid(dist, dist, dist, indexing="ij")
    r2 = float(radius) ** 2
    return ((Y * Y + Z * Z) <= r2) | ((X * X + Z * Z) <= r2) | ((X * X + Y * Y) <= r2)


def gyroid_sheet(n: int, cells: int, thickness: float) -> np.ndarray:
    """Gyroid sheet on ``n`` voxel centers spanning ``cells`` periods."""
    period = n / float(cells)
    coord = np.arange(n) + 0.5
    X, Y, Z = np.meshgrid(coord, coord, coord, indexing="ij")
    field = tpms_field("gyroid", (X, Y, Z), period, float(thickness), variant="sheet")
    return field <= 0.0


def match_parameter(builder, target: float, low: float, high: float, *, steps: int = 14) -> tuple[float, np.ndarray, float]:
    """Bisection so ``builder(parameter).mean()`` meets ``target``.

    Returns the parameter, the solid mask, and the achieved volume fraction.
    The achieved fraction is what later plots should use. The search stops
    early when the fraction is within half a percent, absolute.
    """
    if not 0.0 < target < 1.0:
        raise ValueError("target volume fraction must be between 0 and 1")
    best = None
    lo, hi = float(low), float(high)
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        solid = np.asarray(builder(mid), dtype=bool)
        fraction = float(solid.mean())
        if best is None or abs(fraction - target) < abs(best[2] - target):
            best = (mid, solid, fraction)
        if abs(fraction - target) <= 0.005:
            return mid, solid, fraction
        if fraction < target:
            lo = mid
        else:
            hi = mid
    return best


def _node_id(ix, iy, iz, nely, nelz) -> int:
    ny = nely + 1
    nz = nelz + 1
    return int(ix * ny * nz + iy * nz + iz)


def _solid_face_nodes(solid: np.ndarray, top: bool) -> list[tuple[int, int]]:
    """(ix, iy) nodes on the loaded or supported face that touch a solid element."""
    nelx, nely, _nelz = solid.shape
    layer = solid[:, :, -1] if top else solid[:, :, 0]
    mark = np.zeros((nelx + 1, nely + 1), dtype=bool)
    ii, jj = np.nonzero(layer)
    mark[ii, jj] = True
    mark[ii + 1, jj] = True
    mark[ii, jj + 1] = True
    mark[ii + 1, jj + 1] = True
    coords = np.argwhere(mark)
    return [(int(ix), int(iy)) for ix, iy in coords]


def spanning_solid(solid: np.ndarray) -> tuple[np.ndarray, float]:
    """Keep components that touch both the bottom and top faces.

    A voxel island that touches only the loaded face is not a strut. Putting
    force on it makes the compliance enormous. The returned fraction is the
    share of solid voxels that were dropped.
    """
    from scipy import ndimage

    solid = np.asarray(solid, dtype=bool)
    labels, count = ndimage.label(solid)
    if count == 0:
        raise ValueError("coupon has no solid voxels")
    bottom = set(np.unique(labels[:, :, 0])) - {0}
    top = set(np.unique(labels[:, :, -1])) - {0}
    keep = bottom & top
    if not keep:
        raise ValueError("no solid component connects the bottom face to the top face")
    kept = np.isin(labels, np.fromiter(keep, dtype=int))
    dropped = 1.0 - float(kept.sum()) / float(solid.sum())
    return kept, dropped


def compression_modulus(solid: np.ndarray, *, nu: float = 0.3, void: float = 1e-6) -> dict:
    """Effective compressive Young's modulus of one voxel coupon.

    See the module docstring for the boundary conditions and the formula.
    Disconnected islands are removed first; see :func:`spanning_solid`.
    """
    raw = np.asarray(solid, dtype=bool)
    if raw.ndim != 3 or raw.shape[0] < 2:
        raise ValueError("solid must be a 3-D voxel array")
    solid, dropped = spanning_solid(raw)
    nelx, nely, nelz = (int(s) for s in solid.shape)
    if not np.any(solid[:, :, 0]) or not np.any(solid[:, :, -1]):
        raise ValueError("the coupon does not meet both the bottom and the top face")
    moduli = np.where(solid, 1.0, float(void))
    ke0 = element_stiffness(1.0, nu)
    edof = element_dof_map(nelx, nely, nelz)
    stiffness = assemble(moduli, ke0, edof)
    n = ndof(nelx, nely, nelz)
    fixed = np.zeros(n, dtype=bool)
    forces = np.zeros(n)
    for ix, iy in _solid_face_nodes(solid, top=False):
        nid = _node_id(ix, iy, 0, nely, nelz)
        fixed[3 * nid + 2] = True
    # Kill the three rigid-body modes left once only uz is fixed on the bottom.
    origin = _node_id(0, 0, 0, nely, nelz)
    fixed[3 * origin] = True
    fixed[3 * origin + 1] = True
    far_y = _node_id(0, nely, 0, nely, nelz)
    fixed[3 * far_y] = True
    loaded = _solid_face_nodes(solid, top=True)
    share = -1.0 / len(loaded)
    for ix, iy in loaded:
        nid = _node_id(ix, iy, nelz, nely, nelz)
        forces[3 * nid + 2] += share
    displacement = solve(stiffness, forces, fixed)
    compliance = float(displacement @ forces)
    if compliance <= 0.0:
        raise RuntimeError("compression compliance was not positive")
    length = float(nelz)
    area = float(nelx * nely)
    young = length / (area * compliance)
    return {
        "young": young,
        "compliance": compliance,
        "volume_fraction": float(solid.mean()),
        "raw_volume_fraction": float(raw.mean()),
        "dropped_solid_fraction": dropped,
        "n": [nelx, nely, nelz],
        "void_modulus": float(void),
        "nu": float(nu),
        "loaded_nodes": len(loaded),
    }


def fit_gibson_ashby(density, modulus_ratio) -> dict:
    """Least-squares fit of ``log(E/Es) = log C + n log ρ``.

    ``density`` and ``modulus_ratio`` are the achieved values, in the same order.
    """
    rho = np.asarray(density, dtype=float)
    ratio = np.asarray(modulus_ratio, dtype=float)
    if rho.size < 2:
        raise ValueError("need at least two densities to fit a power law")
    if np.any(rho <= 0.0) or np.any(ratio <= 0.0):
        raise ValueError("density and modulus ratio must be positive")
    slope, intercept = np.polyfit(np.log(rho), np.log(ratio), 1)
    cee = float(np.exp(intercept))
    enn = float(slope)
    predicted = cee * rho**enn
    residual = ratio - predicted
    return {
        "C": cee,
        "n": enn,
        "predicted_ratio": [float(v) for v in predicted],
        "residual": [float(v) for v in residual],
        "max_abs_residual": float(np.max(np.abs(residual))),
    }


def solid_reference(n: int, *, nu: float = 0.3) -> dict:
    """Fully solid coupon, same boundary conditions as the lattices."""
    return compression_modulus(np.ones((n, n, n), dtype=bool), nu=nu, void=1.0)
