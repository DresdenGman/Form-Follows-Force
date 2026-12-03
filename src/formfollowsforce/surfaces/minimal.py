"""Discrete minimal surfaces, checked on the catenoid.

A minimal surface has zero mean curvature. The catenoid is the exact
minimal surface spanning two coaxial circles: if the rings sit at
``z = ±h`` with radius ``R = a cosh(h/a)``, the meridian is

    r(z) = a cosh(z/a).

Its lateral area on ``[-h, h]`` is

    A = 2π a h + π a² sinh(2h/a),

which is ``∫ 2π r sqrt(1 + r'(z)²) dz`` and uses ``sqrt(1 + sinh²) = cosh``.

The discrete step follows Pinkall and Polthier, "Computing discrete minimal
surfaces and their conjugates," Experimental Mathematics 2, 15–36, 1993.
Interior vertices are moved to the kernel of the cotangent Laplacian (the
discrete zero-mean-curvature condition for the current edge weights), the
weights are rebuilt, and the step repeats. Boundary vertices stay fixed.
The gradient of mesh area equals that cotangent operator; a short finite-
difference test in ``tests/surfaces`` checks the gradient, and
:func:`relax_catenoid` checks the surface against the analytic catenoid.

The boundary of the triangle mesh is a polygon inscribed in each ring, and
the faces are flat, so the relaxed mesh is not identical to the smooth
catenoid. The measured radius error is the check, not a claim that the
discrete surface is exact.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

__all__ = [
    "CatenoidComparison",
    "RelaxationResult",
    "area_gradient",
    "catenoid_area",
    "catenoid_radius",
    "cylinder_mesh",
    "mesh_area",
    "relax_catenoid",
    "relax_to_minimal",
]


@dataclass(frozen=True, eq=False)
class RelaxationResult:
    """A mesh after cotangent area-critical relaxation.

    ``residual_*`` is the maximum Euclidean norm of the area gradient over
    interior vertices. It is zero at a discrete minimal surface.
    ``converged`` is true when the last accepted step moved every free
    vertex by less than the solver tolerance.
    """

    vertices: np.ndarray
    faces: np.ndarray
    boundary: np.ndarray
    area_initial: float
    area_final: float
    residual_initial: float
    residual_final: float
    iterations: int
    converged: bool


@dataclass(frozen=True, eq=False)
class CatenoidComparison:
    """Relaxed cylindrical mesh compared with ``r = a cosh(z/a)``."""

    a: float
    height: float
    ring_radius: float
    n_theta: int
    n_z: int
    n_iter: int
    relaxation: RelaxationResult
    max_abs_radius_error: float
    max_rel_radius_error: float
    rms_radius_error: float
    initial_max_abs_radius_error: float
    analytic_area: float
    area_rel_error: float


def catenoid_radius(z, a: float = 1.0):
    """Analytic catenoid radius ``a cosh(z/a)``."""
    a = float(a)
    if not np.isfinite(a) or a <= 0.0:
        raise ValueError("a must be positive and finite")
    return a * np.cosh(np.asarray(z, dtype=float) / a)


def catenoid_area(a: float, height: float) -> float:
    """Lateral area of ``r = a cosh(z/a)`` for ``z`` in ``[-height, height]``.

    ``A = 2π a h + π a² sinh(2h/a)``.
    """
    a = float(a)
    h = float(height)
    if not np.isfinite(a) or not np.isfinite(h) or a <= 0.0 or h <= 0.0:
        raise ValueError("a and height must be positive and finite")
    return float(2.0 * np.pi * a * h + np.pi * a * a * np.sinh(2.0 * h / a))


def mesh_area(vertices, faces) -> float:
    """Sum of triangle areas. Orientation does not matter; area is unsigned."""
    v = np.asarray(vertices, dtype=float)
    f = np.asarray(faces, dtype=np.int64)
    tri = v[f]
    cross = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    return float(0.5 * np.linalg.norm(cross, axis=1).sum())


def area_gradient(vertices, faces) -> np.ndarray:
    """Gradient of triangle-mesh area with respect to vertex positions.

    Shape ``(n, 3)``. For a single triangle with unit normal ``n`` and
    vertices ``v0, v1, v2``, the area gradient at ``v0`` is
    ``0.5 n × (v2 - v1)``, and the cyclic terms cover the other vertices.
    Summed over the mesh, this equals the cotangent-Laplace action on the
    positions (Pinkall–Polthier) and is the integrated mean-curvature
    vector. It vanishes at interior vertices of a discrete minimal surface.
    """
    v = np.asarray(vertices, dtype=float)
    f = np.asarray(faces, dtype=np.int64)
    v0 = v[f[:, 0]]
    v1 = v[f[:, 1]]
    v2 = v[f[:, 2]]
    normal = np.cross(v1 - v0, v2 - v0)
    length = np.linalg.norm(normal, axis=1)
    unit = normal / np.maximum(length, 1e-15)[:, None]
    g0 = 0.5 * np.cross(unit, v2 - v1)
    g1 = 0.5 * np.cross(unit, v0 - v2)
    g2 = 0.5 * np.cross(unit, v1 - v0)
    degenerate = length < 1e-15
    g0[degenerate] = 0.0
    g1[degenerate] = 0.0
    g2[degenerate] = 0.0
    grad = np.zeros_like(v)
    np.add.at(grad, f[:, 0], g0)
    np.add.at(grad, f[:, 1], g1)
    np.add.at(grad, f[:, 2], g2)
    return grad


def _cotangent_laplacian(vertices, faces):
    """Cotangent Laplacian whose action on positions equals :func:`area_gradient`.

    Off-diagonal weight of an edge is ``-1/2 (cot α + cot β)`` after both
    adjacent corners have been accumulated; the diagonal is the positive sum.
    """
    v = np.asarray(vertices, dtype=float)
    f = np.asarray(faces, dtype=np.int64)
    v0 = v[f[:, 0]]
    v1 = v[f[:, 1]]
    v2 = v[f[:, 2]]

    def corner_cot(origin, arm_a, arm_b):
        u = arm_a - origin
        w = arm_b - origin
        cross = np.linalg.norm(np.cross(u, w), axis=1)
        dot = np.einsum("ij,ij->i", u, w)
        return dot / np.maximum(cross, 1e-15)

    weight = 0.5 * np.concatenate(
        [
            corner_cot(v0, v1, v2),
            corner_cot(v1, v2, v0),
            corner_cot(v2, v0, v1),
        ]
    )
    start = np.concatenate([f[:, 1], f[:, 2], f[:, 0]])
    end = np.concatenate([f[:, 2], f[:, 0], f[:, 1]])
    rows = np.concatenate([start, end, start, end])
    cols = np.concatenate([start, end, end, start])
    data = np.concatenate([weight, weight, -weight, -weight])
    matrix = coo_matrix((data, (rows, cols)), shape=(len(v), len(v)))
    return matrix.tocsr()


def _residual(vertices, faces, boundary) -> float:
    grad = area_gradient(vertices, faces)
    grad[boundary] = 0.0
    if not np.any(~boundary):
        return 0.0
    return float(np.max(np.linalg.norm(grad[~boundary], axis=1)))


def _harmonic_step(vertices, faces, boundary):
    lap = _cotangent_laplacian(vertices, faces)
    free = np.flatnonzero(~boundary)
    bound = np.flatnonzero(boundary)
    updated = np.array(vertices, dtype=float, copy=True)
    if free.size == 0:
        return updated
    left = lap[free][:, free].tocsc()
    couple = lap[free][:, bound]
    fixed = vertices[bound]
    for dim in range(3):
        rhs = -couple @ fixed[:, dim]
        solved = spsolve(left, np.asarray(rhs, dtype=float))
        if np.iscomplexobj(solved):
            imag = float(np.max(np.abs(np.asarray(solved).imag)))
            if imag > 1e-8:
                raise RuntimeError("cotangent solve became complex; the mesh may be degenerate")
            solved = np.real(solved)
        updated[free, dim] = np.asarray(solved, dtype=float)
    updated[bound] = fixed
    return updated


def relax_to_minimal(vertices, faces, boundary, *, n_iter: int = 12, tol: float = 1e-12) -> RelaxationResult:
    """Relax interior vertices to a discrete minimal surface.

    Each iteration solves the cotangent-Laplace equation with the current
    weights and the boundary held fixed, then rebuilds the weights from the
    new geometry. ``boundary`` is a boolean mask, true on vertices that do
    not move (the Plateau boundary). ``n_iter`` is the maximum number of
    weight updates. ``tol`` is a displacement tolerance on the free vertices.
    """
    if n_iter < 1:
        raise ValueError("n_iter must be at least 1")
    tol = float(tol)
    if not np.isfinite(tol) or tol < 0.0:
        raise ValueError("tol must be non-negative and finite")
    position = np.array(vertices, dtype=float, copy=True)
    faces = np.ascontiguousarray(faces, dtype=np.int64)
    boundary = np.asarray(boundary, dtype=bool)
    if position.ndim != 2 or position.shape[1] != 3:
        raise ValueError("vertices must have shape (n, 3)")
    if faces.ndim != 2 or faces.shape[1] != 3 or len(faces) == 0:
        raise ValueError("faces must have shape (m, 3) and be non-empty")
    if boundary.shape != (len(position),):
        raise ValueError("boundary must be a boolean mask of length len(vertices)")
    if np.any(faces < 0) or np.any(faces >= len(position)):
        raise ValueError("faces contain an out-of-range vertex index")

    area_initial = mesh_area(position, faces)
    residual_initial = _residual(position, faces, boundary)
    converged = False
    used = 0
    for step in range(int(n_iter)):
        used = step + 1
        updated = _harmonic_step(position, faces, boundary)
        free = ~boundary
        if np.any(free):
            disp = float(np.max(np.linalg.norm(updated[free] - position[free], axis=1)))
        else:
            disp = 0.0
        position = updated
        if disp <= tol:
            converged = True
            break
    return RelaxationResult(
        vertices=position,
        faces=faces,
        boundary=boundary.copy(),
        area_initial=area_initial,
        area_final=mesh_area(position, faces),
        residual_initial=residual_initial,
        residual_final=_residual(position, faces, boundary),
        iterations=used,
        converged=converged,
    )


def cylinder_mesh(radius: float, height: float, n_theta: int, n_z: int):
    """Open triangle mesh of a vertical cylinder.

    Rings of the given radius sit at ``z = ±height``. ``height`` is the
    half-height. The first and last rings are marked as the boundary.
    Faces wind so the normal points outward on a convex cylinder.
    """
    radius = float(radius)
    height = float(height)
    n_theta = int(n_theta)
    n_z = int(n_z)
    if radius <= 0.0 or height <= 0.0:
        raise ValueError("radius and height must be positive")
    if n_theta < 3 or n_z < 3:
        raise ValueError("n_theta and n_z must be at least 3")
    theta = np.linspace(0.0, 2.0 * np.pi, n_theta, endpoint=False)
    z = np.linspace(-height, height, n_z)
    angle = theta[None, :]
    height_col = z[:, None]
    x = (radius * np.cos(angle) * np.ones((n_z, 1))).ravel()
    y = (radius * np.sin(angle) * np.ones((n_z, 1))).ravel()
    zz = (height_col * np.ones((1, n_theta))).ravel()
    vertices = np.column_stack([x, y, zz])
    faces = np.empty((n_theta * (n_z - 1) * 2, 3), dtype=np.int64)
    cursor = 0
    for iz in range(n_z - 1):
        for it in range(n_theta):
            it2 = (it + 1) % n_theta
            a = iz * n_theta + it
            b = iz * n_theta + it2
            c = (iz + 1) * n_theta + it
            d = (iz + 1) * n_theta + it2
            faces[cursor] = (a, b, d)
            faces[cursor + 1] = (a, d, c)
            cursor += 2
    boundary = np.zeros(n_theta * n_z, dtype=bool)
    boundary[:n_theta] = True
    boundary[-n_theta:] = True
    return vertices, faces, boundary


def _radius_errors(vertices, a: float):
    radius = np.hypot(vertices[:, 0], vertices[:, 1])
    exact = np.asarray(catenoid_radius(vertices[:, 2], a), dtype=float)
    err = np.abs(radius - exact)
    return {
        "max_abs": float(np.max(err)),
        "max_rel": float(np.max(err / exact)),
        "rms": float(np.sqrt(np.mean(err * err))),
    }


def relax_catenoid(
    a: float = 1.0,
    height: float = 0.5,
    n_theta: int = 48,
    n_z: int = 25,
    n_iter: int = 12,
    tol: float = 1e-12,
) -> CatenoidComparison:
    """Relax a cylinder to a discrete catenoid and compare with the analytic one.

    The rings have radius ``a cosh(height/a)`` and sit at ``z = ±height``,
    so the smooth catenoid of parameter ``a`` is an exact spanning surface
    of the two circles. The mesh uses inscribed polygons for those circles.
    Radius errors are ``|sqrt(x²+y²) - a cosh(z/a)|`` at the relaxed vertex
    positions, including the boundary (where the error is the gap between
    the polygon and the circle, which is zero in the radial coordinate
    because every boundary vertex is placed at the ring radius).
    """
    a = float(a)
    height = float(height)
    ring = float(catenoid_radius(height, a))
    vertices, faces, boundary = cylinder_mesh(ring, height, n_theta, n_z)
    initial = _radius_errors(vertices, a)
    relaxed = relax_to_minimal(vertices, faces, boundary, n_iter=n_iter, tol=tol)
    final = _radius_errors(relaxed.vertices, a)
    analytic = catenoid_area(a, height)
    return CatenoidComparison(
        a=a,
        height=height,
        ring_radius=ring,
        n_theta=int(n_theta),
        n_z=int(n_z),
        n_iter=int(n_iter),
        relaxation=relaxed,
        max_abs_radius_error=final["max_abs"],
        max_rel_radius_error=final["max_rel"],
        rms_radius_error=final["rms"],
        initial_max_abs_radius_error=initial["max_abs"],
        analytic_area=analytic,
        area_rel_error=(relaxed.area_final - analytic) / analytic,
    )
