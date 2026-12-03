"""Regular-grid plane-stress finite elements (bilinear quads).

Unit-square elements, thickness 1. The element stiffness is integrated with
2×2 Gauss quadrature from the plane-stress constitutive law, not transcribed
from the DTU MATLAB listing. A unit test compares its eigenvalues with the
closed-form matrix published by Andreassen et al. (2011).
"""

from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu, spsolve

_GP = 1.0 / np.sqrt(3.0)


def plane_stress_matrix(young: float = 1.0, nu: float = 0.3) -> np.ndarray:
    """3×3 plane-stress matrix for Voigt order [εx, εy, γxy]."""
    c = young / (1.0 - nu * nu)
    return c * np.array(
        [
            [1.0, nu, 0.0],
            [nu, 1.0, 0.0],
            [0.0, 0.0, (1.0 - nu) / 2.0],
        ],
        dtype=float,
    )


def _shape_derivatives(xi: float, eta: float) -> np.ndarray:
    """dN/d(ξ,η) for nodes BL, BR, TR, TL on the reference square [-1, 1]²."""
    return 0.25 * np.array(
        [
            [-(1.0 - eta), -(1.0 - xi)],
            [(1.0 - eta), -(1.0 + xi)],
            [(1.0 + eta), (1.0 + xi)],
            [-(1.0 + eta), (1.0 - xi)],
        ],
        dtype=float,
    )


def element_stiffness(young: float = 1.0, nu: float = 0.3) -> np.ndarray:
    """8×8 stiffness of one unit-square element.

    Node order is bottom-left, bottom-right, top-right, top-left.
    Each node contributes (ux, uy).
    """
    D = plane_stress_matrix(young, nu)
    ke = np.zeros((8, 8))
    # Rectangular unit element: dx/dξ = dy/dη = 1/2, det J = 1/4.
    det_j = 0.25
    for xi in (-_GP, _GP):
        for eta in (-_GP, _GP):
            dN_ref = _shape_derivatives(xi, eta)
            dN = dN_ref * 2.0  # physical derivatives on a unit square
            B = np.zeros((3, 8))
            for i in range(4):
                B[0, 2 * i] = dN[i, 0]
                B[1, 2 * i + 1] = dN[i, 1]
                B[2, 2 * i] = dN[i, 1]
                B[2, 2 * i + 1] = dN[i, 0]
            ke += (B.T @ D @ B) * det_j
    # Exact integration of a symmetric bilinear form; wipe roundoff asymmetry.
    return 0.5 * (ke + ke.T)


def center_strain_operator(nu: float = 0.3, young: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """B (3×8) and D (3×3) at the element center, unit square."""
    dN_ref = _shape_derivatives(0.0, 0.0)
    dN = dN_ref * 2.0
    B = np.zeros((3, 8))
    for i in range(4):
        B[0, 2 * i] = dN[i, 0]
        B[1, 2 * i + 1] = dN[i, 1]
        B[2, 2 * i] = dN[i, 1]
        B[2, 2 * i + 1] = dN[i, 0]
    return B, plane_stress_matrix(young, nu)


def node_index(ix: int, iy: int, nely: int) -> int:
    return ix * (nely + 1) + iy


def element_dof_map(nelx: int, nely: int) -> np.ndarray:
    """Return edof with shape (nely, nelx, 8), row-major in y then the 8 dofs."""
    iy, ix = np.mgrid[0:nely, 0:nelx]
    n00 = ix * (nely + 1) + iy
    n10 = (ix + 1) * (nely + 1) + iy
    n11 = (ix + 1) * (nely + 1) + (iy + 1)
    n01 = ix * (nely + 1) + (iy + 1)
    nodes = np.stack([n00, n10, n11, n01], axis=-1)
    dofs = np.empty(nodes.shape[:-1] + (8,), dtype=np.int32)
    dofs[..., 0::2] = 2 * nodes
    dofs[..., 1::2] = 2 * nodes + 1
    return dofs


def ndof(nelx: int, nely: int) -> int:
    return 2 * (nelx + 1) * (nely + 1)


def assemble(young_elem: np.ndarray, ke0: np.ndarray, edof: np.ndarray) -> sparse.csc_matrix:
    """Assemble a global stiffness from per-element Young's moduli.

    ``young_elem`` and ``edof`` are flattened in the same C-order.
    ``ke0`` is the unit-modulus element matrix.
    """
    n_elem = young_elem.size
    dofs = np.ascontiguousarray(edof, dtype=np.int32).reshape(n_elem, 8)
    n = int(dofs.max()) + 1
    rows = np.repeat(dofs, 8, axis=1).ravel()
    cols = np.tile(dofs, (1, 8)).ravel()
    vals = (ke0.ravel()[None, :] * young_elem.ravel()[:, None]).ravel()
    K = sparse.coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsc()
    K = 0.5 * (K + K.T)
    return K


def solve(
    K: sparse.csc_matrix,
    forces: np.ndarray,
    fixed: np.ndarray,
    u0: np.ndarray | None = None,
) -> np.ndarray:
    """Solve KU = F with boolean ``fixed`` masks. ``forces`` is (ndof,) or (ndof, nload).

    Direct factorization. ``u0`` is accepted so 2-D and 3-D callers share a
    signature; the 2-D problems are small enough that a warm start is unused.
    """
    del u0
    free = np.flatnonzero(~fixed)
    multi = forces.ndim == 2
    F = forces if multi else forces[:, None]
    U = np.zeros_like(F)
    Kff = K[free][:, free]
    if F.shape[1] == 1:
        U[free, 0] = spsolve(Kff, F[free, 0])
    else:
        lu = splu(Kff.tocsc())
        U[free] = lu.solve(np.ascontiguousarray(F[free]))
    return U if multi else U[:, 0]


def element_energies(U: np.ndarray, ke0: np.ndarray, edof: np.ndarray) -> np.ndarray:
    """Strain energy uᵀ k0 u for each element, summed over load columns of U.

    Returns an array shaped like ``edof`` without the dof axis.
    """
    dofs = edof.reshape(-1, 8)
    if U.ndim == 1:
        ue = U[dofs]
        ce = np.einsum("ei,ij,ej->e", ue, ke0, ue)
        return ce.reshape(edof.shape[:-1])
    ce = np.zeros(dofs.shape[0])
    for col in range(U.shape[1]):
        ue = U[dofs, col]
        ce += np.einsum("ei,ij,ej->e", ue, ke0, ue)
    return ce.reshape(edof.shape[:-1])


def von_mises(U: np.ndarray, edof: np.ndarray, moduli: np.ndarray, nu: float = 0.3) -> np.ndarray:
    """Element-center von Mises stress. ``moduli`` scales the constitutive law.

    Point loads make the raw maximum a singularity, not a failure prediction.
    """
    B, D0 = center_strain_operator(nu, young=1.0)
    dofs = edof.reshape(-1, 8)
    disp = U if U.ndim == 1 else U[:, 0]
    ue = disp[dofs]
    strain = ue @ B.T
    stress = (strain * moduli.ravel()[:, None]) @ D0.T
    sx, sy, txy = stress[:, 0], stress[:, 1], stress[:, 2]
    vm = np.sqrt(np.maximum(sx * sx - sx * sy + sy * sy + 3.0 * txy * txy, 0.0))
    return vm.reshape(moduli.shape)
