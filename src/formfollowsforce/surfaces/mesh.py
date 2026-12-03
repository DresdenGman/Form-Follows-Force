"""Marching-cubes meshes, implicit trimming, and mesh measurements.

Marching cubes is Lewiner's method as implemented in scikit-image.
A mesh is closed when the zero level does not meet the grid boundary, which
is the usual result of intersecting the TPMS with a solid that sits inside
the grid (a box, a capped cylinder, a shade of revolution).
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
from skimage import measure
import trimesh

from formfollowsforce.surfaces.grid import as_coordinates, grid_axes, uniform_spacing

__all__ = [
    "MeshMetrics",
    "implicit_box",
    "implicit_cylinder",
    "implicit_inset_box",
    "implicit_sphere",
    "implicit_surface_of_revolution",
    "intersect_fields",
    "mesh_field",
    "relative_density",
    "voxel_volume_fraction",
]


@dataclass(frozen=True)
class MeshMetrics:
    """Measurements taken from the exported triangle mesh and the source grid.

    ``volume`` is the enclosed volume when ``is_watertight`` is true, and
    ``None`` otherwise. ``voxel_volume_fraction`` is the fraction of grid
    samples with ``field <= level``. That fraction is over the whole sampled
    box, which is not the same thing as the relative density inside a smaller
    trim region; use :func:`relative_density` for that.
    """

    n_vertices: int
    n_faces: int
    surface_area: float
    volume: float | None
    is_watertight: bool
    is_winding_consistent: bool
    voxel_volume_fraction: float
    level: float
    components_removed: int

    def as_dict(self) -> dict:
        return {
            "n_vertices": self.n_vertices,
            "n_faces": self.n_faces,
            "surface_area": self.surface_area,
            "volume": self.volume,
            "is_watertight": self.is_watertight,
            "is_winding_consistent": self.is_winding_consistent,
            "voxel_volume_fraction": self.voxel_volume_fraction,
            "level": self.level,
            "components_removed": self.components_removed,
        }


def voxel_volume_fraction(field, *, level: float = 0.0) -> float:
    """Fraction of samples with ``field <= level``."""
    data = np.asarray(field)
    if data.size == 0:
        raise ValueError("field is empty")
    return float(np.mean(data <= level))


def relative_density(field, region, *, level: float = 0.0) -> float:
    """Solid fraction inside ``region <= 0``.

    ``region`` is an implicit solid of the same shape as ``field``, negative
    inside. The result is the count of samples that are inside both the
    field solid and the region, divided by the count inside the region.
    """
    solid = np.asarray(field) <= level
    inside = np.asarray(region) <= 0.0
    if solid.shape != inside.shape:
        raise ValueError("region must have the same shape as field")
    denom = int(np.count_nonzero(inside))
    if denom == 0:
        raise ValueError("region contains no interior samples")
    return float(np.count_nonzero(solid & inside) / denom)


def intersect_fields(*fields):
    """Implicit intersection. Solid where every field is ``<= 0``.

    The combination is the pointwise maximum, which keeps the zero set of
    each boundary where that boundary is the active one.
    """
    if len(fields) < 2:
        raise ValueError("intersect_fields needs at least two fields")
    out = np.maximum(np.asarray(fields[0], dtype=float), np.asarray(fields[1], dtype=float))
    for field in fields[2:]:
        out = np.maximum(out, np.asarray(field, dtype=float))
    return out


def implicit_box(grid, lower, upper):
    """Signed distance of an axis-aligned box. Negative inside."""
    X, Y, Z = as_coordinates(grid)
    lo = np.asarray(lower, dtype=float).reshape(3)
    hi = np.asarray(upper, dtype=float).reshape(3)
    if not np.all(np.isfinite(lo)) or not np.all(np.isfinite(hi)):
        raise ValueError("box bounds must be finite")
    if np.any(hi <= lo):
        raise ValueError("upper must be strictly greater than lower on every axis")
    center = 0.5 * (lo + hi)
    half = 0.5 * (hi - lo)
    qx = np.abs(X - center[0]) - half[0]
    qy = np.abs(Y - center[1]) - half[1]
    qz = np.abs(Z - center[2]) - half[2]
    outside = np.sqrt(np.maximum(qx, 0.0) ** 2 + np.maximum(qy, 0.0) ** 2 + np.maximum(qz, 0.0) ** 2)
    inside = np.minimum(np.maximum(np.maximum(qx, qy), qz), 0.0)
    return outside + inside


def implicit_inset_box(grid, margin):
    """Box inset from the grid's bounding box by ``margin`` on every side.

    Intersect a periodic field with this box before meshing when you want a
    closed solid: the zero level then sits inside the grid instead of running
    off the boundary.
    """
    X, Y, Z = as_coordinates(grid)
    margin = float(margin)
    if not np.isfinite(margin) or margin <= 0.0:
        raise ValueError("margin must be positive and finite")
    lower = (
        float(np.min(X) + margin),
        float(np.min(Y) + margin),
        float(np.min(Z) + margin),
    )
    upper = (
        float(np.max(X) - margin),
        float(np.max(Y) - margin),
        float(np.max(Z) - margin),
    )
    if any(lo >= hi for lo, hi in zip(lower, upper)):
        raise ValueError("margin is larger than half of a grid axis")
    return implicit_box((X, Y, Z), lower, upper)


def implicit_sphere(grid, radius, *, center=(0.0, 0.0, 0.0)):
    """Signed distance of a sphere. Negative inside."""
    X, Y, Z = as_coordinates(grid)
    radius = float(radius)
    if not np.isfinite(radius) or radius <= 0.0:
        raise ValueError("radius must be positive and finite")
    c = np.asarray(center, dtype=float).reshape(3)
    if not np.all(np.isfinite(c)):
        raise ValueError("center must be finite")
    return np.sqrt((X - c[0]) ** 2 + (Y - c[1]) ** 2 + (Z - c[2]) ** 2) - radius


def implicit_cylinder(grid, radius, *, center=(0.0, 0.0), axial_min=None, axial_max=None):
    """Vertical cylinder along z. Negative inside.

    ``center`` is ``(cx, cy)``. If both ``axial_min`` and ``axial_max`` are
    set, the cylinder is a finite capped solid between those z values.
    """
    X, Y, Z = as_coordinates(grid)
    radius = float(radius)
    if not np.isfinite(radius) or radius <= 0.0:
        raise ValueError("radius must be positive and finite")
    c = np.asarray(center, dtype=float).reshape(-1)
    if c.size != 2 or not np.all(np.isfinite(c)):
        raise ValueError("center must be a finite (cx, cy) pair")
    radial = np.sqrt((X - c[0]) ** 2 + (Y - c[1]) ** 2) - radius
    if axial_min is None and axial_max is None:
        return radial
    if axial_min is None or axial_max is None:
        raise ValueError("set both axial_min and axial_max, or neither")
    z0 = float(axial_min)
    z1 = float(axial_max)
    if not np.isfinite(z0) or not np.isfinite(z1) or z1 <= z0:
        raise ValueError("axial_max must be finite and greater than axial_min")
    return np.maximum(radial, np.maximum(z0 - Z, Z - z1))


def implicit_surface_of_revolution(grid, radius_fn, *, center_xy=(0.0, 0.0), axial_min=None, axial_max=None):
    """Vertical solid of revolution. Negative inside.

    ``radius_fn(z)`` returns a non-negative radius and must accept the grid's
    z array. The field is the horizontal distance to the profile, ``ρ - r(z)``,
    so the zero set is the surface of revolution. It is a Euclidean signed
    distance only where the profile is vertical. Optional ``axial_min`` and
    ``axial_max`` cap it with planes, which is the lamp-shade envelope.
    """
    X, Y, Z = as_coordinates(grid)
    c = np.asarray(center_xy, dtype=float).reshape(-1)
    if c.size != 2 or not np.all(np.isfinite(c)):
        raise ValueError("center_xy must be a finite (cx, cy) pair")
    radius = np.asarray(radius_fn(Z), dtype=float)
    if radius.shape != Z.shape:
        try:
            radius = np.broadcast_to(radius, Z.shape)
        except ValueError as exc:
            raise ValueError("radius_fn(z) must broadcast to the shape of z") from exc
    if not np.all(np.isfinite(radius)) or np.any(radius < 0.0):
        raise ValueError("radius_fn must return finite non-negative radii")
    rho = np.sqrt((X - c[0]) ** 2 + (Y - c[1]) ** 2)
    field = rho - radius
    if axial_min is None and axial_max is None:
        return field
    if axial_min is None or axial_max is None:
        raise ValueError("set both axial_min and axial_max, or neither")
    z0 = float(axial_min)
    z1 = float(axial_max)
    if not np.isfinite(z0) or not np.isfinite(z1) or z1 <= z0:
        raise ValueError("axial_max must be finite and greater than axial_min")
    return np.maximum(field, np.maximum(z0 - Z, Z - z1))


def _discard_specks(mesh, min_fraction: float = 1e-4):
    """Drop marching-cubes specks that are tiny next to the main component.

    A component is kept when its watertight volume, or its area if it is
    open, is at least ``min_fraction`` of the largest component. Real
    separate bodies of comparable size stay. The return is the cleaned mesh
    and the number of components removed.
    """
    with warnings.catch_warnings():
        # A speck with vanishing volume makes trimesh divide by that volume
        # while it is scoring the component. The speck is discarded anyway.
        warnings.simplefilter("ignore", RuntimeWarning)
        return _discard_specks_scored(mesh, min_fraction)


def _discard_specks_scored(mesh, min_fraction: float):
    parts = mesh.split(only_watertight=False)
    if len(parts) <= 1:
        return mesh, 0

    def score(part) -> float:
        if part.is_watertight:
            volume = float(part.volume)
            if np.isfinite(volume):
                return abs(volume)
        return float(part.area)

    scores = [score(part) for part in parts]
    biggest = max(scores)
    if biggest <= 0.0:
        return mesh, 0
    kept = [part for part, value in zip(parts, scores) if value >= min_fraction * biggest]
    removed = len(parts) - len(kept)
    if removed == 0:
        return mesh, 0
    merged = trimesh.util.concatenate(kept)
    if merged.is_watertight and merged.volume < 0.0:
        merged.invert()
    return merged, removed


def mesh_field(field, grid, *, level: float = 0.0):
    """March a uniform rectilinear grid to a triangle mesh.

    Parameters
    ----------
    field:
        Scalar samples on ``grid``. The isosurface is ``field = level``.
        For fields from :func:`formfollowsforce.surfaces.tpms_field`, level 0 is the
        boundary of the solid.
    grid:
        ``(X, Y, Z)`` from :func:`make_grid` with ``sample="nodes"`` and a
        constant step on each axis. The step may differ between axes.
    level:
        Isovalue. Default 0.

    Returns
    -------
    mesh, metrics:
        A :class:`trimesh.Trimesh` in the coordinate system of ``grid``,
        and a :class:`MeshMetrics` record. Vertex coordinates are placed by
        adding the first grid sample to the marching-cubes output, so they
        line up with ``X, Y, Z``.

        Components smaller than ``1e-4`` of the largest component are
        discarded. Marching cubes sometimes emits a few tiny closed specks
        where the field just crosses the level; ``components_removed``
        counts them. Comparable separate bodies are kept.

    Raises
    ------
    ValueError
        If the field does not cross ``level`` inside the grid, or the grid
        is not uniform and rectilinear.
    """
    level = float(level)
    x, y, z = grid_axes(grid)
    dx = uniform_spacing(x)
    dy = uniform_spacing(y)
    dz = uniform_spacing(z)
    values = np.asarray(field, dtype=np.float64)
    if values.shape != (x.size, y.size, z.size):
        raise ValueError(
            f"field shape {values.shape} does not match the grid shape {(x.size, y.size, z.size)}"
        )
    if not np.all(np.isfinite(values)):
        raise ValueError("field must be finite before meshing")
    try:
        verts, faces, _normals, _interp = measure.marching_cubes(
            np.ascontiguousarray(values),
            level=level,
            spacing=(dx, dy, dz),
            allow_degenerate=False,
        )
    except (ValueError, RuntimeError) as exc:
        raise ValueError(
            "marching cubes found no isosurface at this level; "
            "the field may not change sign inside the grid"
        ) from exc
    origin = np.array([x[0], y[0], z[0]], dtype=float)
    mesh = trimesh.Trimesh(vertices=verts + origin, faces=faces, process=True)
    if mesh.is_watertight and mesh.volume < 0.0:
        mesh.invert()
    mesh, components_removed = _discard_specks(mesh)
    if len(mesh.faces) == 0 or len(mesh.vertices) == 0:
        raise ValueError("marching cubes produced an empty mesh")
    volume = float(mesh.volume) if mesh.is_watertight else None
    metrics = MeshMetrics(
        n_vertices=int(len(mesh.vertices)),
        n_faces=int(len(mesh.faces)),
        surface_area=float(mesh.area),
        volume=volume,
        is_watertight=bool(mesh.is_watertight),
        is_winding_consistent=bool(mesh.is_winding_consistent),
        voxel_volume_fraction=voxel_volume_fraction(values, level=level),
        level=level,
        components_removed=int(components_removed),
    )
    return mesh, metrics
