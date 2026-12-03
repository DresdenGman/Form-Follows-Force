"""Implicit triply periodic surfaces.

The level-set equations are classical (Schwarz 1890; Schoen 1970) and are
implemented here directly. Sheet solids use ``|φ| < t``. Network solids use
``φ < t``. ``t`` may be a scalar or an array on the same grid, which is how a
stress or density field grades the wall thickness.

No code is copied from TPMSgen or PyTopo3D. Those projects are cited as prior
art in ``docs/PRIOR_ART.md``.
"""

from __future__ import annotations

import numpy as np


def _k(period: float) -> float:
    return 2.0 * np.pi / period


def gyroid(x, y, z, period: float):
    """Schoen gyroid: sin x cos y + sin y cos z + sin z cos x."""
    w = _k(period)
    return np.sin(w * x) * np.cos(w * y) + np.sin(w * y) * np.cos(w * z) + np.sin(w * z) * np.cos(w * x)


def schwarz_p(x, y, z, period: float):
    """Schwarz primitive: cos x + cos y + cos z."""
    w = _k(period)
    return np.cos(w * x) + np.cos(w * y) + np.cos(w * z)


def schwarz_d(x, y, z, period: float):
    """Schwarz diamond."""
    w = _k(period)
    sx, sy, sz = np.sin(w * x), np.sin(w * y), np.sin(w * z)
    cx, cy, cz = np.cos(w * x), np.cos(w * y), np.cos(w * z)
    return sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz


SURFACES = {
    "gyroid": gyroid,
    "schwarz_p": schwarz_p,
    "schwarz_d": schwarz_d,
}


def sheet_mask(phi: np.ndarray, thickness) -> np.ndarray:
    """Solid where the surface is within ``thickness`` of the zero level."""
    return np.abs(phi) <= thickness


def network_mask(phi: np.ndarray, level) -> np.ndarray:
    """Solid on the negative side of a shifted level set."""
    return phi <= level


def sample_grid(shape: tuple[int, int, int], pitch: float, origin=(0.0, 0.0, 0.0)):
    """Cell-centered coordinates. ``shape`` is (nx, ny, nz)."""
    nx, ny, nz = shape
    ox, oy, oz = origin
    xs = ox + (np.arange(nx) + 0.5) * pitch
    ys = oy + (np.arange(ny) + 0.5) * pitch
    zs = oz + (np.arange(nz) + 0.5) * pitch
    return np.meshgrid(xs, ys, zs, indexing="ij")
