"""Linearized buckling on the regular hex grid.

The geometric stiffness uses the stress from a linear pre-buckling solve,
evaluated at the element center and taken as constant over the unit cube.
The critical load factor λ is the smallest positive eigenvalue of

    K φ = λ (−Kg) φ

so the critical multiple of the applied load is λ. A coarse fixed-free column
is checked against Euler's π²EI / (4L²) in the tests; the continuum mesh does
not reproduce the beam formula exactly.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

from formfollowsforce.fem3d import (
    assemble,
    center_operators,
    element_dof_map,
    element_stiffness,
    ndof,
    solve,
)


_SIGNS = np.array(
    [
        [-1, -1, -1],
        [1, -1, -1],
        [1, 1, -1],
        [-1, 1, -1],
        [-1, -1, 1],
        [1, -1, 1],
        [1, 1, 1],
        [-1, 1, 1],
    ],
    dtype=float,
)


def _gauss_shape_grads() -> list[np.ndarray]:
    """Physical ∇N at the 2×2×2 points, each array shaped (8, 3)."""
    gp = 1.0 / np.sqrt(3.0)
    grads = []
    for xi in (-gp, gp):
        for eta in (-gp, gp):
            for zeta in (-gp, gp):
                s = _SIGNS
                dN_ref = np.empty((8, 3))
                dN_ref[:, 0] = 0.125 * s[:, 0] * (1.0 + eta * s[:, 1]) * (1.0 + zeta * s[:, 2])
                dN_ref[:, 1] = 0.125 * s[:, 1] * (1.0 + xi * s[:, 0]) * (1.0 + zeta * s[:, 2])
                dN_ref[:, 2] = 0.125 * s[:, 2] * (1.0 + xi * s[:, 0]) * (1.0 + eta * s[:, 1])
                grads.append(dN_ref * 2.0)  # unit element, dx/dξ = 1/2
    return grads


def _B_from_grad(dN: np.ndarray) -> np.ndarray:
    B = np.zeros((6, 24))
    for i in range(8):
        dx, dy, dz = dN[i]
        c = 3 * i
        B[0, c] = dx
        B[1, c + 1] = dy
        B[2, c + 2] = dz
        B[3, c] = dy
        B[3, c + 1] = dx
        B[4, c + 1] = dz
        B[4, c + 2] = dy
        B[5, c] = dz
        B[5, c + 2] = dx
    return B


def geometric_stiffness(displacement: np.ndarray, moduli: np.ndarray, nu: float = 0.3) -> sparse.csc_matrix:
    """Assemble Kg with 2×2×2 Gauss integration of the pre-buckling stress.

    One-point integration admits hourglass modes whose eigenvalues are not
    buckling loads. The same eight-point rule as the elastic stiffness is used.
    """
    moduli = np.asarray(moduli, dtype=float)
    nelx, nely, nelz = moduli.shape
    edof = element_dof_map(nelx, nely, nelz)
    _, C0 = center_operators(nu, young=1.0)
    dofs = edof.reshape(-1, 24)
    disp = displacement if displacement.ndim == 1 else displacement[:, 0]
    ue = disp[dofs]
    det_j = 0.125  # unit cube
    scalar = np.zeros((ue.shape[0], 8, 8))
    for dN in _gauss_shape_grads():
        B = _B_from_grad(dN)
        strain = ue @ B.T
        stress = (strain * moduli.ravel()[:, None]) @ C0.T
        sig = np.zeros((stress.shape[0], 3, 3))
        sig[:, 0, 0] = stress[:, 0]
        sig[:, 1, 1] = stress[:, 1]
        sig[:, 2, 2] = stress[:, 2]
        sig[:, 0, 1] = sig[:, 1, 0] = stress[:, 3]
        sig[:, 1, 2] = sig[:, 2, 1] = stress[:, 4]
        sig[:, 0, 2] = sig[:, 2, 0] = stress[:, 5]
        grad = np.einsum("eab,ib->eia", sig, dN)
        scalar += np.einsum("eia,ja->eij", grad, dN) * det_j
    n_elem = scalar.shape[0]
    rows = np.empty(n_elem * 64 * 3, dtype=np.int32)
    cols = np.empty_like(rows)
    vals = np.empty(rows.shape[0], dtype=float)
    cursor = 0
    dof_i = dofs[:, 0::3]
    for i in range(8):
        for j in range(8):
            block = scalar[:, i, j]
            for comp in range(3):
                sl = slice(cursor, cursor + n_elem)
                rows[sl] = dof_i[:, i] + comp
                cols[sl] = dof_i[:, j] + comp
                vals[sl] = block
                cursor += n_elem
    n = ndof(nelx, nely, nelz)
    Kg = sparse.coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsc()
    return 0.5 * (Kg + Kg.T)


def _inverse_iteration(Kff, G, steps: int = 40) -> list[float]:
    """Smallest-magnitude buckling factor by inverse iteration, with a residual check.

    Shift-invert ``eigsh`` returns unverified Ritz values on some indefinite
    pencils. Inverse iteration on K⁻¹ G converges for the column benchmark and
    for the bridge, and the residual is checked before the value is kept.
    """
    from scipy.sparse.linalg import splu

    lu = splu(Kff.tocsc())
    rng = np.random.default_rng(1)
    v = rng.normal(size=Kff.shape[0])
    v /= np.linalg.norm(v)
    lam = None
    for _ in range(steps):
        w = lu.solve(G @ v)
        norm = np.linalg.norm(w)
        if norm == 0 or not np.isfinite(norm):
            return []
        w /= norm
        kw = Kff @ w
        gw = G @ w
        denom = float(w @ gw)
        if abs(denom) < 1e-18:
            return []
        lam = float(w @ kw) / denom
        rel = np.linalg.norm(kw - lam * gw) / (np.linalg.norm(kw) + 1e-30)
        v = w
        if rel < 1e-6 and lam > 1e-6:
            return [lam]
    return [lam] if lam is not None and lam > 1e-6 else []


def critical_load_factor(
    moduli: np.ndarray,
    forces: np.ndarray,
    fixed: np.ndarray,
    *,
    nu: float = 0.3,
    n_modes: int = 4,
) -> dict:
    """Smallest positive linearized buckling factor for one load vector.

    ``forces`` must be a single column. The factor multiplies that load.
    """
    if forces.ndim != 1:
        raise ValueError("buckling takes one load case")
    moduli = np.asarray(moduli, dtype=float)
    nelx, nely, nelz = moduli.shape
    ke0 = element_stiffness(1.0, nu)
    edof = element_dof_map(nelx, nely, nelz)
    # Buckling of the solid skeleton. Void elements are omitted so the pencil
    # is not polluted by the 1e-9 contrast that defeats shift-invert.
    solid = moduli >= 0.5
    attached = np.zeros(ndof(nelx, nely, nelz), dtype=bool)
    if np.any(solid):
        attached[edof[solid].reshape(-1)] = True
    held = np.asarray(fixed, dtype=bool) | ~attached
    skeleton = np.where(solid, 1.0, 0.0)
    K = assemble(skeleton, ke0, edof)
    displacement = solve(K, forces, held, rtol=1e-6)
    Kg = geometric_stiffness(displacement, skeleton, nu)
    fixed = held
    free = np.flatnonzero(~fixed)
    Kff = K[free][:, free].tocsc()
    Kgff = Kg[free][:, free].tocsc()
    # K φ = λ (−Kg) φ. Compression produces positive λ when Kg carries the stress sign.
    try:
        values, vectors = eigsh(Kff, k=min(n_modes, max(2, free.size - 2)), M=-Kgff, sigma=0.0, which="LM")
    except Exception as exc:
        return {
            "label": "simulation",
            "converged": False,
            "error": f"{type(exc).__name__}: {exc}",
            "load_factor": None,
        }
    accepted = []
    for lam, vec in zip(np.real(values), vectors.T):
        if not np.isfinite(lam) or lam <= 1e-6:
            continue
        residual = Kff @ vec - lam * ((-Kgff) @ vec)
        scale = np.linalg.norm(Kff @ vec) + 1e-30
        if np.linalg.norm(residual) / scale < 1e-4:
            accepted.append(float(lam))
    if not accepted:
        accepted = _inverse_iteration(Kff, -Kgff)
    factor = float(min(accepted)) if accepted else None
    return {
        "label": "simulation",
        "converged": factor is not None,
        "load_factor": factor,
        "eigenvalues": [float(v) for v in np.real(values)],
        "accepted_positive": accepted,
        "n_free": int(free.size),
        "elements": [int(nelx), int(nely), int(nelz)],
        "note": (
            "Linearized buckling about the linear pre-buckling stress. "
            "The factor is the smallest positive eigenvalue whose residual is under 1e-4, "
            "and it multiplies the analyzed load. Not a physical test."
        ),
    }
