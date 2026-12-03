"""Rectilinear grids shared by the TPMS field and the mesher."""

from __future__ import annotations

import numpy as np

__all__ = ["as_coordinates", "grid_axes", "make_grid", "uniform_spacing"]


def _vec3(name: str, value) -> np.ndarray:
    arr = np.asarray(value, dtype=float)
    if arr.ndim == 0:
        return np.full(3, float(arr))
    if arr.shape != (3,):
        raise ValueError(f"{name} must be a number or three values, got shape {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must be finite")
    return arr


def make_grid(origin, size, shape, *, sample: str = "nodes"):
    """Build a rectilinear ``(X, Y, Z)`` meshgrid with ``indexing='ij'``.

    Parameters
    ----------
    origin, size:
        Corner and edge lengths. A single number is used on every axis.
        The grid covers the box ``[origin, origin + size]``.
    shape:
        Sample count per axis, or one integer used for all three.
    sample:
        ``"nodes"`` places samples on the corners, including both ends
        (spacing ``size / (n - 1)``). Use this for marching cubes.
        ``"centers"`` places one sample in the middle of each of ``n``
        equal voxels (spacing ``size / n``). Use this for volume fractions
        so the periodic boundary is not counted twice.

    Returns
    -------
    X, Y, Z : ndarray
        Coordinate arrays of shape ``shape``.
    """
    origin = _vec3("origin", origin)
    size = _vec3("size", size)
    if np.any(size <= 0):
        raise ValueError("size must be positive")
    if isinstance(shape, (int, np.integer)):
        shape = (int(shape), int(shape), int(shape))
    shape = tuple(int(s) for s in shape)
    if len(shape) != 3 or any(s < 1 for s in shape):
        raise ValueError("shape must be three positive integers")
    if sample not in ("nodes", "centers"):
        raise ValueError("sample must be 'nodes' or 'centers'")

    axes = []
    for i in range(3):
        if sample == "nodes":
            axes.append(np.linspace(origin[i], origin[i] + size[i], shape[i]))
        else:
            step = size[i] / shape[i]
            axes.append(origin[i] + (np.arange(shape[i]) + 0.5) * step)
    return np.meshgrid(*axes, indexing="ij")


def as_coordinates(grid):
    """Return ``X, Y, Z`` as broadcast float arrays.

    ``grid`` is a tuple ``(X, Y, Z)``. The arrays may be any shapes that
    broadcast together, which is what a uniform (scalar) cell size needs.
    Graded cell size and meshing additionally require a 3D rectilinear grid
    from :func:`make_grid`.
    """
    if not isinstance(grid, tuple) or len(grid) != 3:
        raise TypeError("grid must be a tuple (X, Y, Z) of coordinate arrays")
    try:
        arrays = np.broadcast_arrays(*[np.asarray(c, dtype=float) for c in grid])
    except ValueError as exc:
        raise ValueError("X, Y, Z could not be broadcast together") from exc
    return arrays


def grid_axes(grid):
    """Return the 1D ``x, y, z`` axes of a rectilinear ``indexing='ij'`` grid."""
    X, Y, Z = as_coordinates(grid)
    if X.ndim != 3:
        raise ValueError(
            "expected a 3D rectilinear grid from make_grid; "
            f"coordinates have ndim {X.ndim}"
        )
    x = np.ascontiguousarray(X[:, 0, 0])
    y = np.ascontiguousarray(Y[0, :, 0])
    z = np.ascontiguousarray(Z[0, 0, :])
    if X.shape != (x.size, y.size, z.size):
        raise ValueError("coordinate arrays do not form a 3D grid")
    scale = max(float(np.max(np.abs(X))), float(np.max(np.abs(Y))), float(np.max(np.abs(Z))), 1.0)
    atol = 1e-8 * scale + 1e-12
    if not (
        np.allclose(X, x[:, None, None], rtol=0.0, atol=atol)
        and np.allclose(Y, y[None, :, None], rtol=0.0, atol=atol)
        and np.allclose(Z, z[None, None, :], rtol=0.0, atol=atol)
    ):
        raise ValueError("grid is not rectilinear with indexing='ij'")
    for axis, name in ((x, "x"), (y, "y"), (z, "z")):
        if axis.size >= 2 and not np.all(np.diff(axis) > 0):
            raise ValueError(f"{name} axis must be strictly increasing")
    return x, y, z


def uniform_spacing(axis: np.ndarray) -> float:
    """Return the constant step of a 1D axis, or raise if it is not uniform."""
    if axis.size < 2:
        raise ValueError("meshing needs at least two samples on every axis")
    steps = np.diff(axis)
    if not np.allclose(steps, steps[0], rtol=1e-5, atol=1e-8 * max(abs(float(steps[0])), 1e-12)):
        raise ValueError("mesh_field requires uniform spacing along each axis")
    if steps[0] <= 0:
        raise ValueError("axis step must be positive")
    return float(steps[0])
