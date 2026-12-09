"""Bolted joints of the steel chair, and the side plate loaded through its bolts (round 5e).

The side-plate model of round 5 puts the seat load on the plate's top edge and the
back load on the post face. The real chair has no such contact: the folded panels
hang between the plates, and every force from the panels enters a plate through
three M6 bolts in 6.6 mm holes. This module provides what is needed to check that
path:

1. ``bolt_group_forces``: the elastic bolt-group method (a rigid connected part,
   bolts sharing a force equally plus a moment in proportion to their distance
   from the group's centroid).
2. EN 1993-1-8 resistances of an M6 8.8 bolt: shear, bearing (Table 3.4),
   preload and slip (3.9), with a nominal tightening torque.
3. ``solid_plate_fe``: the same bilinear plane-stress quad as ``fem2d``, assembled
   over solid pixels only, so the 0.5 mm and 0.25 mm cut rasters (with the holes
   cut out) solve with a direct factorization.
4. ``hole_bearing_loads``: a bolt's force spread over the half of its hole that
   it bears on, with a cosine weight (the usual pin-load idealization).
5. ``formed_growth``: how far a shop's real bend deduction may differ from the one
   assumed in a flat pattern before a folded part stops fitting.

Linear-elastic simulation and hand checks with nominal material values; not tests.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from . import fem2d
from .fabrication import STEEL_E_MPA, STEEL_NU

# M6 property class 8.8 in a 6.6 mm normal clearance hole (EN 1993-1-8 Table 3.1, ISO 898-1;
# As from ISO 724). Nominal values.
BOLT_D, BOLT_D0, BOLT_AS, BOLT_FUB = 6.0, 6.6, 20.1, 800.0
S235_FU = 360.0  # EN 10025-2, nominal, 3 mm < t <= 100 mm
GAMMA_M2 = 1.25
GAMMA_M3_ULS = 1.25  # slip-resistant at ultimate limit state (category C)
GAMMA_M3_SLS = 1.1  # slip-resistant at serviceability (category B)
MU_UNTREATED = 0.2  # EN 1993-1-8 Table 3.7 class D: surfaces not treated (as cut, mill scale)


def bolt_group_forces(bolts: np.ndarray, force: np.ndarray, point: np.ndarray) -> np.ndarray:
    """Force on each bolt (N, shape (n, 2)) from a force applied to a rigid part at ``point``.

    Elastic method: each bolt takes force / n, plus a share of the moment about the group's
    centroid proportional to its distance and perpendicular to its radius.
    """
    bolts = np.asarray(bolts, dtype=float)
    force = np.asarray(force, dtype=float)
    c = bolts.mean(axis=0)
    r = bolts - c
    arm = np.asarray(point, dtype=float) - c
    m = arm[0] * force[1] - arm[1] * force[0]  # counter-clockwise positive
    j = float((r**2).sum())
    perp = np.column_stack([-r[:, 1], r[:, 0]])
    return force / len(bolts) + (m / j if j > 0 else 0.0) * perp


def shear_resistance(fub: float = BOLT_FUB, a_s: float = BOLT_AS) -> float:
    """EN 1993-1-8 Table 3.4, one shear plane through the thread, class 8.8 (alpha_v 0.6), N."""
    return 0.6 * fub * a_s / GAMMA_M2


def tension_resistance(fub: float = BOLT_FUB, a_s: float = BOLT_AS) -> float:
    return 0.9 * fub * a_s / GAMMA_M2


def bearing_resistance(e_min: float, t: float, fu: float = S235_FU, d: float = BOLT_D, d0: float = BOLT_D0,
                       fub: float = BOLT_FUB) -> float:
    """EN 1993-1-8 Table 3.4 bearing of one bolt in one ply, N.

    Taken with e1 = e2 = the smallest edge distance around the hole, whatever the load's
    direction: the end-bolt and edge-bolt formulas, the lower of every option.
    """
    k1 = min(2.8 * e_min / d0 - 1.7, 2.5)
    alpha_b = min(e_min / (3 * d0), fub / fu, 1.0)
    return max(k1, 0.0) * alpha_b * fu * d * t / GAMMA_M2


def preload(fub: float = BOLT_FUB, a_s: float = BOLT_AS) -> float:
    """EN 1993-1-8 (3.7): F_p,C = 0.7 f_ub A_s, N."""
    return 0.7 * fub * a_s


def slip_resistance(mu: float = MU_UNTREATED, n_surfaces: int = 1, gamma: float = GAMMA_M3_SLS,
                    fp: float | None = None) -> float:
    """EN 1993-1-8 (3.6): k_s n mu F_p,C / gamma_M3, normal holes (k_s = 1), N."""
    return 1.0 * n_surfaces * mu * (preload() if fp is None else fp) / gamma


def tightening_torque(k: float = 0.2, d: float = BOLT_D, fp: float | None = None) -> float:
    """T = k d F_p,C in N m. k = 0.2 is a common nominal value for plain, lightly oiled
    threads; the real k depends on the bolts and their lubrication."""
    return k * d * (preload() if fp is None else fp) / 1000.0


def edge_distance(solid: np.ndarray, h: float, centre: tuple[float, float]) -> float:
    """Distance (mm) from a hole centre to the nearest edge of the part, from a raster of the
    part without its holes. The raster's own border counts as an edge."""
    from scipy import ndimage

    edt = ndimage.distance_transform_edt(np.pad(solid, 1))[1:-1, 1:-1] * h
    x, y = centre
    return float(edt[int(y / h), int(x / h)])


def cut_holes(solid: np.ndarray, h: float, centres, d0: float = BOLT_D0) -> np.ndarray:
    """Copy of ``solid`` with round holes cut out (a pixel is removed when its centre is inside)."""
    ny, nx = solid.shape
    out = solid.copy()
    ys, xs = (np.arange(ny) + 0.5) * h, (np.arange(nx) + 0.5) * h
    for x, y in centres:
        iy = np.flatnonzero(np.abs(ys - y) <= d0)
        ix = np.flatnonzero(np.abs(xs - x) <= d0)
        yy, xx = np.meshgrid(ys[iy], xs[ix], indexing="ij")
        inside = (xx - x) ** 2 + (yy - y) ** 2 < (d0 / 2) ** 2
        sub = out[np.ix_(iy, ix)]
        sub[inside] = False
        out[np.ix_(iy, ix)] = sub
    return out


def _element_nodes(solid: np.ndarray) -> np.ndarray:
    """Node ids (full grid, ``fem2d.node_index`` numbering) of each solid element, (ne, 4)."""
    ny = solid.shape[0]
    iy, ix = np.nonzero(solid)
    n00 = ix * (ny + 1) + iy
    return np.column_stack([n00, n00 + (ny + 1), n00 + (ny + 1) + 1, n00 + 1])


def solid_nodes(solid: np.ndarray) -> np.ndarray:
    """Boolean mask over the full node grid: nodes that belong to at least one solid element."""
    ny, nx = solid.shape
    mask = np.zeros((nx + 1) * (ny + 1), dtype=bool)
    mask[_element_nodes(solid).ravel()] = True
    return mask


def node_xy(node: np.ndarray, ny: int, h: float) -> np.ndarray:
    node = np.asarray(node)
    return np.column_stack([(node // (ny + 1)) * h, (node % (ny + 1)) * h])


def hole_bearing_loads(solid: np.ndarray, h: float, centre, force) -> tuple[np.ndarray, np.ndarray]:
    """Nodal forces (node ids, (n, 2) newtons) of a bolt pressing on its hole with ``force``.

    The nodes on the hole's boundary within the half facing the force carry it, weighted by
    the cosine of their angle from the force's direction. They sum exactly to ``force``.
    """
    ny = solid.shape[0]
    nodes = np.flatnonzero(solid_nodes(solid))
    xy = node_xy(nodes, ny, h)
    rel = xy - np.asarray(centre, dtype=float)
    dist = np.hypot(rel[:, 0], rel[:, 1])
    r0 = BOLT_D0 / 2
    ring = dist <= r0 + 0.75 * h
    f = np.asarray(force, dtype=float)
    fn = f / np.linalg.norm(f)
    w = np.where(ring, np.maximum((rel @ fn) / np.maximum(dist, 1e-12), 0.0), 0.0)
    if w.sum() <= 0:
        raise ValueError("no boundary nodes found around the hole")
    keep = w > 0
    return nodes[keep], np.outer(w[keep] / w[keep].sum(), f)


def solid_plate_fe(solid: np.ndarray, h: float, t: float, loads: list[tuple[np.ndarray, np.ndarray]],
                   fixed: dict[int, tuple[bool, bool]], E: float = STEEL_E_MPA, nu: float = STEEL_NU) -> dict:
    """Plane-stress plate of thickness t (mm) on the solid pixels of ``solid`` (pixel size h mm).

    ``loads`` is one (node ids, (n, 2) forces in N) pair per load case. ``fixed`` maps a node id
    to (fix x, fix y). Returns displacement (mm) per node of the full grid, element-centre
    stresses (MPa) shaped (ncase, ny, nx, 3) with zeros in void, von Mises, and the reaction
    force at each fixed node.
    """
    ny, nx = solid.shape
    en = _element_nodes(solid)
    edofs = np.empty((len(en), 8), dtype=np.int64)
    edofs[:, 0::2], edofs[:, 1::2] = 2 * en, 2 * en + 1
    used = np.unique(edofs)
    index = -np.ones(2 * (nx + 1) * (ny + 1), dtype=np.int64)
    index[used] = np.arange(len(used))
    local = index[edofs]
    ke = fem2d.element_stiffness(1.0, nu) * E * t  # a square element's stiffness does not depend on h
    rows, cols = np.repeat(local, 8, axis=1).ravel(), np.tile(local, (1, 8)).ravel()
    K = sparse.coo_matrix((np.tile(ke.ravel(), len(en)), (rows, cols)), shape=(len(used), len(used))).tocsc()
    fix = np.zeros(len(used), dtype=bool)
    for node, (fx, fy) in fixed.items():
        for comp, on in ((0, fx), (1, fy)):
            if on and index[2 * node + comp] >= 0:
                fix[index[2 * node + comp]] = True
    F = np.zeros((len(used), len(loads)))
    for k, (nodes, forces) in enumerate(loads):
        for comp in (0, 1):
            ids = index[2 * np.asarray(nodes) + comp]
            if (ids < 0).any():
                raise ValueError("a load sits on a node with no solid element")
            np.add.at(F[:, k], ids, forces[:, comp])
    free = np.flatnonzero(~fix)
    U = np.zeros_like(F)
    lu = splu(K[free][:, free].tocsc())
    U[free] = lu.solve(np.ascontiguousarray(F[free]))
    R = K @ U - F  # reactions at fixed dofs (zero elsewhere, to round-off)
    B, D0 = fem2d.center_strain_operator(nu, young=1.0)
    iy, ix = np.nonzero(solid)
    stress = np.zeros((len(loads), ny, nx, 3))
    for k in range(len(loads)):
        strain = U[local, k] @ B.T / h
        stress[k, iy, ix] = E * strain @ D0.T
    sx, sy, txy = stress[..., 0], stress[..., 1], stress[..., 2]
    vm = np.sqrt(sx**2 - sx * sy + sy**2 + 3 * txy**2)
    U_full = np.zeros((2 * (nx + 1) * (ny + 1), len(loads)))
    U_full[used] = U
    R_full = np.zeros_like(U_full)
    R_full[used] = R
    return {"U_mm": U_full, "stress": stress, "von_mises": vm, "reactions": R_full, "dofs": len(used)}


def formed_growth(delta_mm: float, bends: int) -> float:
    """Change of a formed outside dimension that spans ``bends`` 90 deg bends, when the real bend
    deduction is the assumed one plus ``delta_mm``.

    A flat pattern puts each bend line half a deduction in from the outside corner on each side
    (outside legs b + d/2). With the real deduction d + delta the press brake still bends on
    the same line, so each outside leg on either side of a bend grows by delta / 2. A dimension
    across two bends (the width over a tray's two side flanges) grows by delta; one measured from
    a single bend's outside face (a tab hole from the web) by delta / 2.
    """
    return bends * delta_mm / 2.0
