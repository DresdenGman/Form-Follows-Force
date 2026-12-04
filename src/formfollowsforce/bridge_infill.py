"""Equal-mass infill comparison for the bridge members (round 4, backlog item 4).

The reported bridge is a binary 80×16×24 voxel field. Its members are about
two voxels thick, so a gyroid or a grid cell does not fit inside a member at
that pitch. This module resolves the lattice instead: every coarse voxel is
split into ``r³`` fine voxels and the infill is drawn on the fine grid.

Units are those of the coarse problem: one coarse voxel is one length unit,
``E = 1``, ``ν = 0.3``, and each load case has total vertical force 1, so a
fine compliance is directly comparable to the coarse one. A fine hex of edge
``h = 1/r`` has stiffness ``h · Ke(unit cube)``.

Only solid elements enter the stiffness matrix. Void is left out rather than
given a small modulus, so the matrix stays small and a solid island that does
not connect to the supported structure has to be removed before the solve
(:func:`keep_supported`). The removed share is reported.

Loads and supports follow :func:`formfollowsforce.problems.bridge` in physical
coordinates: the same deck regions carry the same total force, spread evenly
over the fine nodes in that region, and the same bearing footprints are fixed.
At ``r = 1`` the arrays are identical to ``problems.bridge`` (tested).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse.linalg import cg

from formfollowsforce.fem3d import _amg_preconditioner, center_operators, element_stiffness
from formfollowsforce.surfaces.tpms import tpms_field

LOAD_NAMES = ("uniform_deck", "half_span", "midspan_patch")


# ---------------------------------------------------------------------------
# Fine-pitch bridge problem
# ---------------------------------------------------------------------------


@dataclass
class FineBridge:
    """Loads and supports of the bridge on a grid refined ``r`` times."""

    nelx: int
    nely: int
    nelz: int
    r: int
    forces: np.ndarray  # (ndof_full, 3)
    fixed: np.ndarray  # (ndof_full,) bool

    @property
    def shape(self) -> tuple[int, int, int]:
        return (self.nelx * self.r, self.nely * self.r, self.nelz * self.r)


def _node_ids(fx: int, fy: int, fz: int, xs, ys, zs) -> np.ndarray:
    ny, nz = fy + 1, fz + 1
    X, Y, Z = np.meshgrid(np.asarray(xs), np.asarray(ys), np.asarray(zs), indexing="ij")
    return (X * ny * nz + Y * nz + Z).ravel()


def fine_bridge(nelx: int = 80, nely: int = 16, nelz: int = 24, r: int = 1) -> FineBridge:
    """Bridge load cases and supports of :func:`problems.bridge` at ``r`` times the pitch."""
    if r < 1:
        raise ValueError("refinement must be a positive integer")
    fx, fy, fz = nelx * r, nely * r, nelz * r
    n = 3 * (fx + 1) * (fy + 1) * (fz + 1)
    bearing = max(2, nelx // 40)
    fixed = np.zeros(n, dtype=bool)
    left = _node_ids(fx, fy, fz, range(0, (bearing - 1) * r + 1), range(fy + 1), [0])
    right = _node_ids(fx, fy, fz, range((nelx - bearing + 1) * r, fx + 1), range(fy + 1), [0])
    for k in range(3):
        fixed[3 * left + k] = True
    fixed[3 * right + 1] = True
    fixed[3 * right + 2] = True
    forces = np.zeros((n, 3))
    regions = [
        (range(0, fx + 1), range(0, fy + 1)),
        (range(0, (nelx // 2) * r + 1), range(0, fy + 1)),
        (
            range((nelx // 2 - 1) * r, (nelx // 2 + 1) * r + 1),
            range((nely // 2 - 1) * r, (nely // 2 + 1) * r + 1),
        ),
    ]
    for case, (xs, ys) in enumerate(regions):
        nodes = _node_ids(fx, fy, fz, xs, ys, [fz])
        forces[3 * nodes + 2, case] += -1.0 / len(nodes)
    return FineBridge(nelx, nely, nelz, r, forces, fixed)


def upsample(field: np.ndarray, r: int) -> np.ndarray:
    """Split every voxel into ``r³`` voxels with the same value."""
    out = np.asarray(field)
    for axis in range(3):
        out = np.repeat(out, r, axis=axis)
    return out


# ---------------------------------------------------------------------------
# Connectivity and solver
# ---------------------------------------------------------------------------


def keep_supported(solid: np.ndarray, anchor: np.ndarray) -> tuple[np.ndarray, int]:
    """Keep face-connected components that touch ``anchor`` (the deck and bearings).

    Voxels joined only along an edge or at a corner are not a load path in a
    hex mesh, so connectivity is by faces. Returns the kept mask and the
    number of solid voxels dropped.
    """
    solid = np.asarray(solid, dtype=bool)
    labels, _ = ndimage.label(solid)
    keep_ids = np.unique(labels[np.asarray(anchor, dtype=bool) & solid])
    keep_ids = keep_ids[keep_ids > 0]
    kept = np.isin(labels, keep_ids)
    return kept, int(solid.sum() - kept.sum())


def _element_nodes(flat: np.ndarray, shape: tuple[int, int, int]) -> np.ndarray:
    nelx, nely, nelz = shape
    ny, nz = nely + 1, nelz + 1
    ix, iy, iz = np.unravel_index(flat, shape)
    base = ix.astype(np.int64) * ny * nz + iy * nz + iz
    return np.stack(
        [
            base,
            base + ny * nz,
            base + ny * nz + nz,
            base + nz,
            base + 1,
            base + ny * nz + 1,
            base + ny * nz + nz + 1,
            base + nz + 1,
        ],
        axis=1,
    )


def solve_solid(
    solid: np.ndarray,
    forces: np.ndarray,
    fixed: np.ndarray,
    *,
    h: float = 1.0,
    nu: float = 0.3,
    rtol: float = 1e-8,
    chunk: int = 40000,
    return_displacement: bool = False,
) -> dict:
    """Linear-elastic solve on the solid voxels only (E = 1, element edge ``h``).

    ``forces`` and ``fixed`` live on the full node grid of ``solid.shape``.
    Every loaded node must belong to a solid element. CG is preconditioned
    by smoothed-aggregation AMG with rigid-body modes; the relative residual
    of every load case is returned, and a case that misses ``100·rtol`` raises.
    """
    solid = np.asarray(solid, dtype=bool)
    shape = tuple(int(s) for s in solid.shape)
    flat = np.flatnonzero(solid.ravel())
    nodes = _element_nodes(flat, shape)
    used, inverse = np.unique(nodes, return_inverse=True)
    local = inverse.reshape(nodes.shape).astype(np.int64)
    dofs = np.empty((local.shape[0], 24), dtype=np.int64)
    for k in range(3):
        dofs[:, k::3] = 3 * local + k
    n = 3 * used.size
    gdofs = (3 * used[:, None] + np.arange(3)[None, :]).ravel()
    F = forces[gdofs]
    off = np.ones(forces.shape[0], dtype=bool)
    off[gdofs] = False
    if np.any(np.abs(forces[off]) > 0.0):
        raise ValueError("a load sits on a node that touches no solid element")
    fixed_local = fixed[gdofs]
    if not np.any(fixed_local):
        raise ValueError("no support touches the solid")

    ke = element_stiffness(1.0, nu) * float(h)
    K = sparse.csr_matrix((n, n))
    for start in range(0, dofs.shape[0], chunk):
        d = dofs[start : start + chunk].astype(np.int32)
        rows = np.repeat(d, 24, axis=1).ravel()
        cols = np.tile(d, (1, 24)).ravel()
        vals = np.broadcast_to(ke.reshape(-1), (d.shape[0], 576)).ravel()
        K = K + sparse.coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsr()
    K = 0.5 * (K + K.T)
    free = np.flatnonzero(~fixed_local)
    Kff = K[free][:, free].tocsr()
    del K

    coords = np.stack(np.unravel_index(used, (shape[0] + 1, shape[1] + 1, shape[2] + 1)), axis=1).astype(float) * h
    X, Y, Z = coords[:, 0], coords[:, 1], coords[:, 2]
    modes = np.zeros((n, 6))
    modes[0::3, 0] = 1.0
    modes[1::3, 1] = 1.0
    modes[2::3, 2] = 1.0
    modes[0::3, 3], modes[1::3, 3] = -Y, X
    modes[1::3, 4], modes[2::3, 4] = -Z, Y
    modes[0::3, 5], modes[2::3, 5] = Z, -X
    M = _amg_preconditioner(Kff, modes[free])

    U = np.zeros((n, F.shape[1]))
    compliance, residual, iterations = [], [], []
    for col in range(F.shape[1]):
        rhs = np.ascontiguousarray(F[free, col])
        count = [0]

        def _tick(_x, _c=count):
            _c[0] += 1

        u, info = cg(Kff, rhs, rtol=rtol, maxiter=4000, M=M, callback=_tick)
        rel = float(np.linalg.norm(Kff @ u - rhs) / np.linalg.norm(rhs))
        if rel > 100.0 * rtol:
            raise RuntimeError(f"CG did not converge on load case {col}: residual {rel:.2e}")
        U[free, col] = u
        compliance.append(float(rhs @ u))
        residual.append(rel)
        iterations.append(count[0])
    out = {
        "compliance_per_case": compliance,
        "compliance_sum": float(sum(compliance)),
        "residual_per_case": residual,
        "cg_iterations_per_case": iterations,
        "n_elements": int(flat.size),
        "n_dof": int(n),
        "n_free_dof": int(free.size),
    }
    if return_displacement:
        out["displacement"] = U
        out["element_dofs"] = dofs
        out["element_index"] = flat
    return out


def von_mises_per_case(U: np.ndarray, element_dofs: np.ndarray, h: float, nu: float = 0.3) -> np.ndarray:
    """Element-center von Mises stress for each load case, shape (n_elem, n_case)."""
    B, C0 = center_operators(nu, young=1.0)
    B = B / float(h)  # center_operators is for a unit cube
    out = np.zeros((element_dofs.shape[0], U.shape[1]))
    for col in range(U.shape[1]):
        stress = (U[element_dofs, col] @ B.T) @ C0.T
        sx, sy, sz, txy, tyz, txz = (stress[:, i] for i in range(6))
        out[:, col] = np.sqrt(
            np.maximum(
                0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3.0 * (txy**2 + tyz**2 + txz**2),
                0.0,
            )
        )
    return out


# ---------------------------------------------------------------------------
# Lattices on the fine grid
# ---------------------------------------------------------------------------


# Lattice origin offset, as a fraction of the period. Any generic value works.
# With a zero offset and an integer period, voxel centers sit on symmetry
# positions of the lattice, many share one field value, and the solid count
# jumps by thousands of voxels between neighboring thicknesses, so no
# thickness meets a target volume. The offset changes where the lattice is
# cut by the voxel grid, nothing else.
OFFSET = (0.1234, 0.3781, 0.2917)


def _centers(shape: tuple[int, int, int], period: float, offset=OFFSET):
    axes = [np.arange(s, dtype=float) + 0.5 + o * period for s, o in zip(shape, offset)]
    return np.meshgrid(*axes, indexing="ij")


def gyroid_infill(shape, period: float, thickness, offset=OFFSET) -> np.ndarray:
    """Gyroid sheet on fine voxel centers. ``thickness`` may be an array."""
    X, Y, Z = _centers(shape, period, offset)
    return tpms_field("gyroid", (X, Y, Z), float(period), thickness, variant="sheet") <= 0.0


def grid_infill(shape, period: float, radius, offset=OFFSET) -> np.ndarray:
    """Cubic grid of circular struts along x, y and z. ``radius`` may be an array.

    Strut axes sit at ``(k + 1/2)·period`` in the offset lattice frame.
    """
    X, Y, Z = _centers(shape, period, offset)
    p = float(period)

    def fold(a):
        f = np.mod(a - 0.5 * p, p)
        return np.minimum(f, p - f)

    dx, dy, dz = fold(X), fold(Y), fold(Z)
    r2 = np.asarray(radius, dtype=float) ** 2
    return ((dy * dy + dz * dz) <= r2) | ((dx * dx + dz * dz) <= r2) | ((dx * dx + dy * dy) <= r2)


def match_mass(builder, envelope, anchor, target: int, low: float, high: float, *, steps: int = 40):
    """Scale an infill so the supported solid count equals ``target`` exactly.

    ``builder(s)`` returns a fine boolean infill for scale ``s``; it is
    intersected with ``envelope`` and joined to ``anchor`` (solid in every
    variant). Bisection finds the smallest scale whose supported count is at
    least ``target``; the excess, a few voxels, is then removed from infill
    leaf voxels (exactly one solid face neighbor, lowest index first), which
    cannot disconnect the rest; if no leaf is left, single voxels with the
    fewest face neighbors are removed only when no island results.
    """
    envelope = np.asarray(envelope, dtype=bool)
    anchor = np.asarray(anchor, dtype=bool)

    def count(s):
        raw = (np.asarray(builder(s), dtype=bool) & envelope) | anchor
        kept, dropped = keep_supported(raw, anchor)
        return kept, dropped, int(kept.sum())

    lo, hi = float(low), float(high)
    kept_hi, dropped_hi, n_hi = count(hi)
    if n_hi < target:
        raise ValueError("upper scale does not reach the target solid count")
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        kept, dropped, n = count(mid)
        if n >= target:
            hi, kept_hi, dropped_hi, n_hi = mid, kept, dropped, n
        else:
            lo = mid
        if n_hi - target <= max(50, target // 20000):
            break
    solid = kept_hi.copy()
    excess0 = int(solid.sum()) - target
    trimmed = 0
    # Peel voxels with exactly one solid face neighbor. Removing such a leaf
    # cannot cut anything else off, so the field stays one supported piece.
    # Peel a quarter of the remaining excess per pass so a thin tip is not
    # eaten all the way down in one sweep.
    for _ in range(10000):
        excess = int(solid.sum()) - target
        if excess <= 0:
            break
        padded = np.pad(solid.astype(np.int8), 1)
        nb = np.zeros(solid.shape, dtype=np.int8)
        core = (slice(1, -1),) * 3
        for axis in range(3):
            for step in (1, -1):
                nb += np.roll(padded, step, axis=axis)[core]
        cand = np.flatnonzero((solid & ~anchor & (nb == 1)).ravel())
        if cand.size:
            take = cand[: max(1, min(excess, cand.size, excess // 4 if excess > 8 else excess))]
            solid.ravel()[take] = False
            trimmed += int(take.size)
            continue
        # No leaves (a strut grid can have none): remove the infill voxel with
        # the fewest solid face neighbors, one at a time, and keep a removal
        # only if nothing is cut off.
        cand = np.flatnonzero((solid & ~anchor).ravel())
        order = cand[np.lexsort((cand, nb.ravel()[cand]))]
        for idx in order[:500]:
            solid.ravel()[idx] = False
            _, lost = keep_supported(solid, anchor)
            if lost == 0:
                trimmed += 1
                break
            solid.ravel()[idx] = True
        else:
            break
    if int(solid.sum()) != target:
        raise RuntimeError(f"could not match the solid count: {int(solid.sum())} != {target}")
    return solid, {
        "scale": hi,
        "dropped_islands": int(dropped_hi),
        "excess_after_bisection": excess0,
        "trimmed_voxels": int(trimmed),
        "solid_count": int(solid.sum()),
    }


# ---------------------------------------------------------------------------
# Homogenized coarse model (for checking the C* shortcut)
# ---------------------------------------------------------------------------


def element_stiffness_from_C(C: np.ndarray) -> np.ndarray:
    """24×24 hex stiffness of a unit cube for an arbitrary 6×6 Voigt matrix ``C``.

    Voigt order and shear convention match :func:`fem3d.isotropic_matrix`;
    with the isotropic matrix this reproduces :func:`fem3d.element_stiffness`.
    """
    from formfollowsforce.fem3d import _GP, _B_matrix, _shape_grad_ref

    ke = np.zeros((24, 24))
    for xi in (-_GP, _GP):
        for eta in (-_GP, _GP):
            for zeta in (-_GP, _GP):
                B = _B_matrix(_shape_grad_ref(xi, eta, zeta) * 2.0)
                ke += B.T @ C @ B * 0.125
    return 0.5 * (ke + ke.T)
