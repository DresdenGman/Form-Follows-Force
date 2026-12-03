"""Level-set helpers used by the lattice and geometry modules.

The formulas are implemented once, in :mod:`formfollowsforce.surfaces`.
These wrappers keep the calling convention already used by
``lattices.py`` and ``geometry.py``: ``period`` is the cell size, and
``sheet_mask`` / ``network_mask`` compare against the raw nodal function.
That threshold is not a wall thickness in millimetres. Physical thickness
is :func:`formfollowsforce.surfaces.tpms_field`.
"""

from __future__ import annotations

import numpy as np

from formfollowsforce.surfaces import tpms_phi


def _phi(kind: str, x, y, z, period: float):
    period = float(period)
    if period <= 0.0:
        raise ValueError("period must be positive")
    return tpms_phi(kind, (x, y, z), period)


def gyroid(x, y, z, period: float):
    """Schoen gyroid: sin X cos Y + sin Y cos Z + sin Z cos X."""
    return _phi("gyroid", x, y, z, period)


def schwarz_p(x, y, z, period: float):
    """Schwarz primitive: cos X + cos Y + cos Z."""
    return _phi("schwarz_p", x, y, z, period)


def schwarz_d(x, y, z, period: float):
    """Schwarz diamond, the standard four-term nodal approximation."""
    return _phi("schwarz_d", x, y, z, period)


SURFACES = {
    "gyroid": gyroid,
    "schwarz_p": schwarz_p,
    "schwarz_d": schwarz_d,
}


def sheet_mask(phi: np.ndarray, thickness) -> np.ndarray:
    """Solid where ``|φ|`` is within the nodal threshold ``thickness``.

    ``thickness`` is in the same dimensionless units as ``φ``, matching the
    lattice generator. It is not the physical wall thickness.
    """
    return np.abs(phi) <= thickness


def network_mask(phi: np.ndarray, level) -> np.ndarray:
    """Solid on the side ``φ <= level`` of the nodal function."""
    return phi <= level


def sample_grid(shape: tuple[int, int, int], pitch: float, origin=(0.0, 0.0, 0.0)):
    """Cell-centered coordinates. ``shape`` is (nx, ny, nz)."""
    nx, ny, nz = shape
    ox, oy, oz = origin
    xs = ox + (np.arange(nx) + 0.5) * pitch
    ys = oy + (np.arange(ny) + 0.5) * pitch
    zs = oz + (np.arange(nz) + 0.5) * pitch
    return np.meshgrid(xs, ys, zs, indexing="ij")
