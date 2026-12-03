"""Periodic homogenization of one lattice cell.

The fluctuation displacement is periodic. Six unit macro-strains, in the Voigt
order used by :func:`formfollowsforce.fem3d.isotropic_matrix`
``[xx, yy, zz, xy, yz, xz]``, are applied as initial strains. The assembled
stiffness comes from :func:`formfollowsforce.fem3d.assemble` and is not modified
there. Average stress over the whole cell, including the void, fills the
columns of the effective stiffness ``C*``.

Directional Young's modulus is

    E(n) = 1 / (n_i n_j n_k n_l S_ijkl),    S = C*^{-1}.

The Zener ratio of a cubic medium is ``A = 2 C44 / (C11 - C12)``.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from formfollowsforce.fem3d import (
    _B_matrix,
    _GP,
    _shape_grad_ref,
    assemble,
    element_dof_map,
    element_stiffness,
    isotropic_matrix,
    ndof,
)

VOIGT_LABELS = ("xx", "yy", "zz", "xy", "yz", "xz")
UNIT_STRAINS = np.eye(6)


def _gauss_integrals() -> tuple[np.ndarray, np.ndarray]:
    """∫ B dV and ∫ B^T dV for one unit cube, 2×2×2 Gauss quadrature."""
    b_int = np.zeros((6, 24))
    det_j = 0.125
    for xi in (-_GP, _GP):
        for eta in (-_GP, _GP):
            for zeta in (-_GP, _GP):
                dN = _shape_grad_ref(xi, eta, zeta) * 2.0
                b_int += _B_matrix(dN) * det_j
    return b_int, b_int.T.copy()


_B_INT, _BT_INT = _gauss_integrals()


def _nodes_touching_solid(solid: np.ndarray) -> np.ndarray:
    """Nodes of the (n+1)³ grid that belong to at least one solid element."""
    n = int(solid.shape[0])
    touch = np.zeros((n + 1, n + 1, n + 1), dtype=bool)
    ix, iy, iz = np.nonzero(solid)
    for di in (0, 1):
        for dj in (0, 1):
            for dk in (0, 1):
                touch[ix + di, iy + dj, iz + dk] = True
    return touch


def _periodic_basis(n: int, solid: np.ndarray) -> sparse.csc_matrix:
    """Map independent fluctuation DOFs onto the grid, with u(x+L) = u(x).

    Only nodes that touch solid material are kept. One of those nodes is
    fixed, which removes the rigid translation. Periodic constraints already
    rule out a rigid rotation. Void nodes are left out, so the void modulus
    can be zero.
    """
    nn = n + 1
    total = ndof(n, n, n)
    touch = _nodes_touching_solid(solid)
    active = np.zeros((n, n, n), dtype=bool)
    ii, jj, kk = np.nonzero(touch)
    active[ii % n, jj % n, kk % n] = True
    masters = np.argwhere(active)
    if len(masters) < 2:
        raise ValueError("the cell does not have enough solid nodes to homogenize")
    pin = tuple(int(v) for v in masters[0])
    active[pin] = False

    def master_id(i: int, j: int, k: int) -> int:
        return (i % n) * nn * nn + (j % n) * nn + (k % n)

    reduced_of = -np.ones(total, dtype=np.int32)
    count = 0
    mi, mj, mk = np.nonzero(active)
    for i, j, k in zip(mi.tolist(), mj.tolist(), mk.tolist()):
        base = 3 * master_id(i, j, k)
        for comp in range(3):
            reduced_of[base + comp] = count
            count += 1
    rows: list[int] = []
    cols: list[int] = []
    ti, tj, tk = np.nonzero(touch)
    for i, j, k in zip(ti.tolist(), tj.tolist(), tk.tolist()):
        master = master_id(i, j, k)
        if (i % n, j % n, k % n) == pin:
            continue
        src = 3 * (i * nn * nn + j * nn + k)
        dst = 3 * master
        for comp in range(3):
            rows.append(src + comp)
            cols.append(int(reduced_of[dst + comp]))
    data = np.ones(len(rows), dtype=float)
    return sparse.csc_matrix((data, (rows, cols)), shape=(total, count))


def _scatter_force(edof: np.ndarray, young: np.ndarray, local: np.ndarray) -> np.ndarray:
    dofs = np.ascontiguousarray(edof, dtype=np.int32).reshape(-1, 24)
    values = np.asarray(young, dtype=float).ravel()[:, None] * local.reshape(1, 24)
    force = np.zeros(int(dofs.max()) + 1, dtype=float)
    np.add.at(force, dofs, values)
    return force


def _average_stress(
    edof: np.ndarray,
    young: np.ndarray,
    displacement: np.ndarray,
    eps0: np.ndarray,
    material: np.ndarray,
    volume: float,
) -> np.ndarray:
    dofs = np.ascontiguousarray(edof, dtype=np.int32).reshape(-1, 24)
    strain = displacement[dofs] @ _B_INT.T
    strain += eps0.reshape(1, 6)
    weighted = np.asarray(young, dtype=float).ravel()[:, None] * (strain @ material.T)
    return weighted.sum(axis=0) / volume


def effective_stiffness(solid: np.ndarray, *, nu: float = 0.3) -> dict:
    """6×6 effective stiffness of one periodic cell.

    ``solid`` is a cubic boolean voxel array. Solid elements have modulus 1.
    Void elements are left out of the matrix and contribute no stress. The
    average is still taken over the whole cell, void included. A solid island
    that does not connect to its own periodic image makes the matrix singular.
    """
    mask = np.asarray(solid, dtype=bool)
    if mask.ndim != 3 or len(set(mask.shape)) != 1 or mask.shape[0] < 2:
        raise ValueError("solid must be a cubic voxel array with at least 2 elements on a side")
    n = int(mask.shape[0])
    young = np.where(mask, 1.0, 0.0)
    material = isotropic_matrix(1.0, nu)
    ke0 = element_stiffness(1.0, nu)
    edof = element_dof_map(n, n, n)
    stiffness = assemble(young, ke0, edof)
    basis = _periodic_basis(n, mask)
    reduced = (basis.T @ stiffness @ basis).tocsc()
    factor = splu(reduced)
    cee = np.zeros((6, 6))
    volume = float(n**3)
    for column, eps0 in enumerate(UNIT_STRAINS):
        local = -_BT_INT @ (material @ eps0)
        force = _scatter_force(edof, young, local)
        fluctuation = basis @ factor.solve(basis.T @ force)
        cee[:, column] = _average_stress(edof, young, fluctuation, eps0, material, volume)
    return _certify(cee, volume_fraction=float(mask.mean()), n=n, nu=nu, void_modulus=0.0)


def _certify(cee: np.ndarray, **meta) -> dict:
    cee = np.asarray(cee, dtype=float)
    asymmetry = float(np.max(np.abs(cee - cee.T)))
    symmetric = 0.5 * (cee + cee.T)
    eigenvalues = np.linalg.eigvalsh(symmetric)
    if np.any(eigenvalues <= 0.0):
        raise RuntimeError(
            "effective stiffness is not positive definite; "
            f"smallest eigenvalue {float(eigenvalues.min())}"
        )
    compliance = np.linalg.inv(symmetric)
    directions = {
        "100": np.array([1.0, 0.0, 0.0]),
        "110": np.array([1.0, 1.0, 0.0]),
        "111": np.array([1.0, 1.0, 1.0]),
    }
    young = {name: directional_young(compliance, vector) for name, vector in directions.items()}
    if any(value <= 0.0 for value in young.values()):
        raise RuntimeError(f"directional modulus was not positive: {young}")
    c11 = float(np.mean([symmetric[0, 0], symmetric[1, 1], symmetric[2, 2]]))
    c12 = float(np.mean([symmetric[0, 1], symmetric[0, 2], symmetric[1, 2]]))
    c44 = float(np.mean([symmetric[3, 3], symmetric[4, 4], symmetric[5, 5]]))
    if c11 <= c12:
        raise RuntimeError("cubic C11 - C12 was not positive, so the Zener ratio is undefined")
    zener = 2.0 * c44 / (c11 - c12)
    cubic = np.zeros_like(symmetric)
    for i in range(3):
        cubic[i, i] = c11
        for j in range(3):
            if i != j:
                cubic[i, j] = c12
    for i in range(3, 6):
        cubic[i, i] = c44
    return {
        "C": symmetric,
        "C_raw": cee,
        "asymmetry": asymmetry,
        "eigenvalues": eigenvalues,
        "min_eigenvalue": float(eigenvalues.min()),
        "compliance": compliance,
        "young": young,
        "C11": c11,
        "C12": c12,
        "C44": c44,
        "zener": float(zener),
        "cubic_deviation": float(np.max(np.abs(symmetric - cubic))),
        **meta,
    }


def directional_young(compliance: np.ndarray, direction) -> float:
    """Young's modulus along a unit vector, from the Voigt compliance."""
    vector = np.asarray(direction, dtype=float)
    norm = float(np.linalg.norm(vector))
    if norm == 0.0:
        raise ValueError("direction must be nonzero")
    x, y, z = vector / norm
    matrix = np.asarray(compliance, dtype=float)
    inv = (
        x**4 * matrix[0, 0]
        + y**4 * matrix[1, 1]
        + z**4 * matrix[2, 2]
        + 2.0 * x**2 * y**2 * matrix[0, 1]
        + 2.0 * y**2 * z**2 * matrix[1, 2]
        + 2.0 * z**2 * x**2 * matrix[0, 2]
        + (x * y) ** 2 * matrix[3, 3]
        + (y * z) ** 2 * matrix[4, 4]
        + (z * x) ** 2 * matrix[5, 5]
    )
    if inv <= 0.0:
        raise RuntimeError(f"directional compliance was not positive ({inv})")
    return float(1.0 / inv)


def young_on_sphere(compliance: np.ndarray, *, n_theta: int = 73, n_phi: int = 37):
    """E(n) on a grid of spherical angles. ``phi`` is the polar angle."""
    theta = np.linspace(0.0, 2.0 * np.pi, n_theta)
    phi = np.linspace(0.0, np.pi, n_phi)
    tt, pp = np.meshgrid(theta, phi)
    directions = np.stack(
        [np.sin(pp) * np.cos(tt), np.sin(pp) * np.sin(tt), np.cos(pp)],
        axis=-1,
    )
    flat = directions.reshape(-1, 3)
    values = np.array([directional_young(compliance, row) for row in flat])
    return tt, pp, values.reshape(tt.shape)


def solid_reference_stiffness(*, n: int = 4, nu: float = 0.3) -> dict:
    """Homogenize a fully solid cell. It should match the isotropic matrix."""
    result = effective_stiffness(np.ones((n, n, n), dtype=bool), nu=nu)
    analytic = isotropic_matrix(1.0, nu)
    result["analytic"] = analytic
    result["max_abs_error"] = float(np.max(np.abs(result["C"] - analytic)))
    return result
