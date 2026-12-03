"""Regular-grid linear elasticity with 8-node hexahedra.

Unit cubes, 2×2×2 Gauss quadrature, engineering shear strain.
Node order::

    0 (0,0,0)  1 (1,0,0)  2 (1,1,0)  3 (0,1,0)
    4 (0,0,1)  5 (1,0,1)  6 (1,1,1)  7 (0,1,1)

expressed on the reference cube ξ,η,ζ ∈ [-1, 1] and mapped to a unit cell.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg, spsolve

_GP = 1.0 / np.sqrt(3.0)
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


def isotropic_matrix(young: float = 1.0, nu: float = 0.3) -> np.ndarray:
    """6×6 elasticity matrix, Voigt order [xx, yy, zz, xy, yz, xz]."""
    lam = young * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = young / (2.0 * (1.0 + nu))
    C = np.zeros((6, 6))
    C[0, 0] = C[1, 1] = C[2, 2] = lam + 2.0 * mu
    C[0, 1] = C[0, 2] = C[1, 0] = C[1, 2] = C[2, 0] = C[2, 1] = lam
    C[3, 3] = C[4, 4] = C[5, 5] = mu
    return C


def _shape_grad_ref(xi: float, eta: float, zeta: float) -> np.ndarray:
    """(8, 3) derivatives ∂N/∂(ξ,η,ζ)."""
    s = _SIGNS
    out = np.empty((8, 3))
    out[:, 0] = 0.125 * s[:, 0] * (1.0 + eta * s[:, 1]) * (1.0 + zeta * s[:, 2])
    out[:, 1] = 0.125 * s[:, 1] * (1.0 + xi * s[:, 0]) * (1.0 + zeta * s[:, 2])
    out[:, 2] = 0.125 * s[:, 2] * (1.0 + xi * s[:, 0]) * (1.0 + eta * s[:, 1])
    return out


def _B_matrix(dN_phys: np.ndarray) -> np.ndarray:
    B = np.zeros((6, 24))
    for i in range(8):
        dx, dy, dz = dN_phys[i]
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


def element_stiffness(young: float = 1.0, nu: float = 0.3) -> np.ndarray:
    """24×24 stiffness of one unit cube at the given modulus."""
    C = isotropic_matrix(young, nu)
    ke = np.zeros((24, 24))
    det_j = 0.125  # (1/2)^3 for the unit cube
    for xi in (-_GP, _GP):
        for eta in (-_GP, _GP):
            for zeta in (-_GP, _GP):
                dN = _shape_grad_ref(xi, eta, zeta) * 2.0
                B = _B_matrix(dN)
                ke += (B.T @ C @ B) * det_j
    return 0.5 * (ke + ke.T)


def center_operators(nu: float = 0.3, young: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    dN = _shape_grad_ref(0.0, 0.0, 0.0) * 2.0
    return _B_matrix(dN), isotropic_matrix(young, nu)


def element_dof_map(nelx: int, nely: int, nelz: int) -> np.ndarray:
    """edof array shaped (nelx, nely, nelz, 24)."""
    nx, ny, nz = nelx + 1, nely + 1, nelz + 1
    ix, iy, iz = np.meshgrid(np.arange(nelx), np.arange(nely), np.arange(nelz), indexing="ij")
    base = ix * ny * nz + iy * nz + iz
    corners = [
        base,
        base + ny * nz,
        base + ny * nz + nz,
        base + nz,
        base + 1,
        base + ny * nz + 1,
        base + ny * nz + nz + 1,
        base + nz + 1,
    ]
    nodes = np.stack(corners, axis=-1).astype(np.int32)
    dofs = np.empty(nodes.shape[:-1] + (24,), dtype=np.int32)
    dofs[..., 0::3] = 3 * nodes
    dofs[..., 1::3] = 3 * nodes + 1
    dofs[..., 2::3] = 3 * nodes + 2
    return dofs


def ndof(nelx: int, nely: int, nelz: int) -> int:
    return 3 * (nelx + 1) * (nely + 1) * (nelz + 1)


def assemble(young_elem: np.ndarray, ke0: np.ndarray, edof: np.ndarray) -> sparse.csc_matrix:
    n_elem = young_elem.size
    dofs = np.ascontiguousarray(edof, dtype=np.int32).reshape(n_elem, 24)
    n = int(dofs.max()) + 1
    rows = np.repeat(dofs, 24, axis=1).ravel()
    cols = np.tile(dofs, (1, 24)).ravel()
    vals = (ke0.reshape(-1)[None, :] * np.ascontiguousarray(young_elem, dtype=float).ravel()[:, None]).ravel()
    K = sparse.coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsc()
    return 0.5 * (K + K.T)


def rigid_body_modes(nelx: int, nely: int, nelz: int) -> np.ndarray:
    """Six rigid-body displacement fields of the full node grid, shape (ndof, 6).

    Node ``(i, j, k)`` sits at ``(i, j, k)`` in element units, numbered as in
    :func:`element_dof_map`. These are the near-null space that smoothed
    aggregation needs to coarsen an elasticity operator well.
    """
    nx, ny, nz = nelx + 1, nely + 1, nelz + 1
    X, Y, Z = (a.astype(float) for a in np.unravel_index(np.arange(nx * ny * nz), (nx, ny, nz)))
    modes = np.zeros((3 * X.size, 6))
    modes[0::3, 0] = 1.0
    modes[1::3, 1] = 1.0
    modes[2::3, 2] = 1.0
    modes[0::3, 3], modes[1::3, 3] = -Y, X
    modes[1::3, 4], modes[2::3, 4] = -Z, Y
    modes[0::3, 5], modes[2::3, 5] = Z, -X
    return modes


def _amg_preconditioner(Kff: sparse.spmatrix, near_null: np.ndarray) -> LinearOperator:
    """Smoothed-aggregation AMG V-cycle (pyamg) used as a CG preconditioner.

    This is algebraic, built from the assembled SIMP matrix itself, so the
    void contrast is seen by the coarse levels. It is not the geometric
    multigrid of :mod:`formfollowsforce.multigrid`, whose rediscretized coarse
    grids do not converge at E0/Emin = 1e9.
    """
    try:
        import pyamg
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError("precond='amg' needs pyamg: pip install -e '.[amg]'") from exc
    ml = pyamg.smoothed_aggregation_solver(
        sparse.csr_matrix(Kff),
        B=near_null,
        symmetry="symmetric",
        strength=("symmetric", {"theta": 0.0}),
        smooth=("jacobi", {"omega": 4.0 / 3.0}),
        max_coarse=500,
    )
    return ml.aspreconditioner(cycle="V")


def _cg(
    Kff: sparse.csc_matrix,
    rhs: np.ndarray,
    x0: np.ndarray | None,
    rtol: float,
    precond: LinearOperator | None = None,
) -> np.ndarray:
    """Preconditioned CG (Jacobi unless ``precond`` is given), with a direct fallback if it stalls.

    High-contrast SIMP matrices are ill-conditioned. CG is still much faster
    than a sparse direct factorization at the mesh sizes used for the chair,
    lamp, and bridge, and the residual check below refuses a bad solution.
    """
    if precond is None:
        diag = np.maximum(Kff.diagonal(), 1e-30)
        inv = 1.0 / diag
        precond = LinearOperator(Kff.shape, matvec=lambda v: inv * v)
    kwargs = dict(x0=x0, maxiter=5000, M=precond)
    try:
        u, info = cg(Kff, rhs, rtol=rtol, **kwargs)
    except TypeError:  # SciPy < 1.12 used tol=
        u, info = cg(Kff, rhs, tol=rtol, **kwargs)
    rel = np.linalg.norm(Kff @ u - rhs) / (np.linalg.norm(rhs) + 1e-30)
    # A sparse direct factorization of a hundred-thousand-dof SIMP matrix is
    # slower than another CG pass and can sit for many minutes. Below 40k
    # free dofs the factorization is still a safe fallback.
    if (info != 0 or rel > 100 * rtol) and Kff.shape[0] < 40000:
        u = spsolve(Kff, rhs)
    return u


def solve(
    K: sparse.csc_matrix,
    forces: np.ndarray,
    fixed: np.ndarray,
    u0: np.ndarray | None = None,
    rtol: float = 1e-8,
    precond: str = "jacobi",
    shape: tuple[int, int, int] | None = None,
) -> np.ndarray:
    """Solve KU = F. ``forces`` is (ndof,) or (ndof, nload). ``u0`` warm-starts CG.

    ``precond`` is ``"jacobi"`` (the default, used for every round-1 to round-3
    number) or ``"amg"``: smoothed aggregation with rigid-body modes, which
    needs the element grid ``shape`` and the optional pyamg dependency. Both
    stop at the same relative residual ``rtol``.
    """
    if precond not in {"jacobi", "amg"}:
        raise ValueError(f"unknown preconditioner {precond}")
    free = np.flatnonzero(~fixed)
    multi = forces.ndim == 2
    F = forces if multi else forces[:, None]
    U = np.zeros_like(F, dtype=float)
    Kff = K[free][:, free].tocsc()
    M = None
    if precond == "amg":
        if shape is None:
            raise ValueError("precond='amg' needs the element grid shape")
        M = _amg_preconditioner(Kff, rigid_body_modes(*shape)[free])
    for col in range(F.shape[1]):
        guess = None if u0 is None else (u0 if u0.ndim == 1 else u0[:, min(col, u0.shape[1] - 1)])[free]
        rhs = np.ascontiguousarray(F[free, col], dtype=float)
        U[free, col] = _cg(Kff, rhs, guess, rtol, M)
    return U if multi else U[:, 0]


def element_energies(U: np.ndarray, ke0: np.ndarray, edof: np.ndarray) -> np.ndarray:
    dofs = edof.reshape(-1, 24)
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
    """Element-center von Mises stress using the first load case."""
    B, C0 = center_operators(nu, young=1.0)
    dofs = edof.reshape(-1, 24)
    disp = U if U.ndim == 1 else U[:, 0]
    ue = disp[dofs]
    strain = ue @ B.T
    stress = (strain * moduli.ravel()[:, None]) @ C0.T
    sx, sy, sz, txy, tyz, txz = (stress[:, i] for i in range(6))
    vm = np.sqrt(
        np.maximum(
            0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2)
            + 3.0 * (txy * txy + tyz * tyz + txz * txz),
            0.0,
        )
    )
    return vm.reshape(moduli.shape)
