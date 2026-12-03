"""Geometric multigrid preconditioner for regular-grid 3-D elasticity.

The fine operator is the assembled float64 stiffness. Coarse operators are
rediscretizations: each coarse element inherits the mean modulus of the eight
fine elements it covers. Prolongation is trilinear on the nested node set
(element counts must be even). Fixed degrees of freedom are eliminated on
every level; a coarse node is fixed when the fine node it coincides with is
fixed.

This is a preconditioner inside CG, not an approximate solve that replaces
the residual check. The sparsity pattern of each level is fixed for a mesh
and is built once. SciPy's ``splu`` does not expose a public symbolic-
factorization handle, so the coarsest grid is refactorized numerically each
design iteration; that grid is small.

A V-cycle that fails to produce a finite correction falls back to Jacobi.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg, splu, spsolve

from formfollowsforce.fem3d import assemble, element_dof_map, element_stiffness, ndof


@dataclass
class _Level:
    nelx: int
    nely: int
    nelz: int
    fixed: np.ndarray
    free: np.ndarray
    edof: np.ndarray
    rows: np.ndarray
    cols: np.ndarray
    n: int
    P: sparse.csc_matrix | None = None  # fine-free by coarse-free
    Kff: sparse.csc_matrix | None = None
    dinv: np.ndarray | None = None
    lu: object | None = None


class GeometricMultigrid:
    """V-cycle preconditioner for one rectangular mesh and one set of supports."""

    def __init__(self, nelx: int, nely: int, nelz: int, fixed: np.ndarray, nu: float = 0.3, omega: float = 0.67, nsmooth: int = 3):
        self.nu = float(nu)
        self.omega = float(omega)
        self.nsmooth = int(nsmooth)
        self.ke0 = element_stiffness(1.0, nu)
        self.ke_flat = np.ascontiguousarray(self.ke0.reshape(-1))
        self.levels: list[_Level] = []
        shape_fixed = fixed
        ex, ey, ez = nelx, nely, nelz
        while True:
            self.levels.append(self._make_level(ex, ey, ez, shape_fixed))
            if min(ex, ey, ez) < 8 or ex % 2 or ey % 2 or ez % 2:
                break
            shape_fixed = self._coarsen_fixed(ex, ey, ez, shape_fixed)
            ex, ey, ez = ex // 2, ey // 2, ez // 2
        for fine, coarse in zip(self.levels, self.levels[1:]):
            fine.P = self._prolongation(fine, coarse)

    def _make_level(self, nelx: int, nely: int, nelz: int, fixed: np.ndarray) -> _Level:
        edof = element_dof_map(nelx, nely, nelz)
        dofs = np.ascontiguousarray(edof, dtype=np.int32).reshape(-1, 24)
        n = ndof(nelx, nely, nelz)
        if fixed.shape != (n,):
            raise ValueError(f"fixed mask has length {fixed.shape[0]}, expected {n}")
        rows = np.repeat(dofs, 24, axis=1).ravel()
        cols = np.tile(dofs, (1, 24)).ravel()
        return _Level(
            nelx=nelx,
            nely=nely,
            nelz=nelz,
            fixed=np.asarray(fixed, dtype=bool),
            free=np.flatnonzero(~fixed),
            edof=edof,
            rows=rows,
            cols=cols,
            n=n,
        )

    @staticmethod
    def _coarsen_fixed(nelx: int, nely: int, nelz: int, fixed: np.ndarray) -> np.ndarray:
        cnx, cny, cnz = nelx // 2 + 1, nely // 2 + 1, nelz // 2 + 1
        fnx, fny, fnz = nelx + 1, nely + 1, nelz + 1
        out = np.zeros(3 * cnx * cny * cnz, dtype=bool)
        fine = fixed.reshape(fnx, fny, fnz, 3)
        coarse = fine[::2, ::2, ::2, :]
        out[:] = coarse.reshape(-1)
        return out

    def _prolongation(self, fine: _Level, coarse: _Level) -> sparse.csc_matrix:
        fnx, fny, fnz = fine.nelx + 1, fine.nely + 1, fine.nelz + 1
        cnx, cny, cnz = coarse.nelx + 1, coarse.nely + 1, coarse.nelz + 1
        fine_index = np.full(fine.n, -1, dtype=np.int32)
        fine_index[fine.free] = np.arange(fine.free.size, dtype=np.int32)
        coarse_index = np.full(coarse.n, -1, dtype=np.int32)
        coarse_index[coarse.free] = np.arange(coarse.free.size, dtype=np.int32)

        def axis_parents(i: int) -> list[tuple[int, float]]:
            if i % 2 == 0:
                return [(i // 2, 1.0)]
            return [(i // 2, 0.5), (i // 2 + 1, 0.5)]

        rows: list[int] = []
        cols: list[int] = []
        vals: list[float] = []
        for ix in range(fnx):
            px = axis_parents(ix)
            for iy in range(fny):
                py = axis_parents(iy)
                for iz in range(fnz):
                    pz = axis_parents(iz)
                    fid = (ix * fny + iy) * fnz + iz
                    for comp in range(3):
                        fr = int(fine_index[3 * fid + comp])
                        if fr < 0:
                            continue
                        for cx, wx in px:
                            for cy, wy in py:
                                for cz, wz in pz:
                                    cid = (cx * cny + cy) * cnz + cz
                                    cr = int(coarse_index[3 * cid + comp])
                                    if cr < 0:
                                        continue
                                    rows.append(fr)
                                    cols.append(cr)
                                    vals.append(wx * wy * wz)
        return sparse.coo_matrix(
            (np.asarray(vals), (np.asarray(rows), np.asarray(cols))),
            shape=(fine.free.size, coarse.free.size),
        ).tocsc()

    def set_moduli(self, young: np.ndarray) -> None:
        field = np.ascontiguousarray(young, dtype=np.float64)
        for level in self.levels:
            if field.shape != (level.nelx, level.nely, level.nelz):
                raise ValueError(f"modulus shape {field.shape} != {(level.nelx, level.nely, level.nelz)}")
            vals = (self.ke_flat[None, :] * field.ravel()[:, None]).ravel()
            K = sparse.coo_matrix((vals, (level.rows, level.cols)), shape=(level.n, level.n)).tocsc()
            K = 0.5 * (K + K.T)
            level.Kff = K[level.free][:, level.free].tocsc()
            level.dinv = 1.0 / np.maximum(level.Kff.diagonal(), 1e-30)
            level.lu = None
            if level is not self.levels[-1] and min(level.nelx, level.nely, level.nelz) >= 8 and not (level.nelx % 2 or level.nely % 2 or level.nelz % 2):
                field = field.reshape(level.nelx // 2, 2, level.nely // 2, 2, level.nelz // 2, 2).mean(axis=(1, 3, 5))
        coarsest = self.levels[-1]
        coarsest.lu = splu(coarsest.Kff)

    def _smooth(self, level: _Level, rhs: np.ndarray, x: np.ndarray) -> np.ndarray:
        omega = self.omega
        for _ in range(self.nsmooth):
            residual = rhs - level.Kff @ x
            x = x + omega * level.dinv * residual
        return x

    def vcycle(self, level_index: int, rhs: np.ndarray) -> np.ndarray:
        level = self.levels[level_index]
        if level_index == len(self.levels) - 1:
            return level.lu.solve(np.ascontiguousarray(rhs))
        x = self._smooth(level, rhs, np.zeros_like(rhs))
        residual = rhs - level.Kff @ x
        coarse_residual = level.P.T @ residual
        correction = self.vcycle(level_index + 1, coarse_residual)
        x = x + level.P @ correction
        return self._smooth(level, rhs, x)

    def solve(self, young: np.ndarray, forces: np.ndarray, u0: np.ndarray | None = None, rtol: float = 1e-7) -> np.ndarray:
        self.set_moduli(young)
        fine = self.levels[0]
        multi = forces.ndim == 2
        F = forces if multi else forces[:, None]
        U = np.zeros_like(F, dtype=float)
        precond = LinearOperator((fine.free.size, fine.free.size), matvec=lambda r: self.vcycle(0, r))
        for col in range(F.shape[1]):
            rhs = np.ascontiguousarray(F[fine.free, col], dtype=float)
            guess = None
            if u0 is not None:
                prev = u0 if u0.ndim == 1 else u0[:, min(col, u0.shape[1] - 1)]
                guess = np.ascontiguousarray(prev[fine.free], dtype=float)
            try:
                u, info = cg(fine.Kff, rhs, x0=guess, rtol=rtol, maxiter=250, M=precond)
            except TypeError:
                u, info = cg(fine.Kff, rhs, x0=guess, tol=rtol, maxiter=250, M=precond)
            rel = np.linalg.norm(fine.Kff @ u - rhs) / (np.linalg.norm(rhs) + 1e-30)
            if info != 0 or not np.isfinite(rel) or rel > 50 * rtol:
                diag = LinearOperator(fine.Kff.shape, matvec=lambda v, d=fine.dinv: d * v)
                try:
                    u, info = cg(fine.Kff, rhs, x0=guess, rtol=rtol, maxiter=2000, M=diag)
                except TypeError:
                    u, info = cg(fine.Kff, rhs, x0=guess, tol=rtol, maxiter=2000, M=diag)
                rel = np.linalg.norm(fine.Kff @ u - rhs) / (np.linalg.norm(rhs) + 1e-30)
                if info != 0 or rel > 50 * rtol:
                    u = spsolve(fine.Kff, rhs)
            U[fine.free, col] = u
        return U if multi else U[:, 0]


def can_multigrid(nelx: int, nely: int, nelz: int) -> bool:
    return nelx % 2 == 0 and nely % 2 == 0 and nelz % 2 == 0 and min(nelx, nely, nelz) >= 4
