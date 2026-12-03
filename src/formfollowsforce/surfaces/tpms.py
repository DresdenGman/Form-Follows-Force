"""Implicit triply periodic minimal surfaces.

The surfaces implemented here are the standard nodal (trigonometric)
approximations, not the exact Weierstrass–Enneper minimal immersions.
With ``X = 2πx/λ`` and the same scaling for ``Y`` and ``Z``, the
mid-surface is the level set ``φ(X, Y, Z) = 0``:

* gyroid: ``sin X cos Y + sin Y cos Z + sin Z cos X``
* Schwarz P: ``cos X + cos Y + cos Z``
* Schwarz D: ``sin X sin Y sin Z + sin X cos Y cos Z + cos X sin Y cos Z + cos X cos Y sin Z``
* Neovius: ``3(cos X + cos Y + cos Z) + 4 cos X cos Y cos Z``
* Fischer–Koch S: ``cos(2X) sin Y cos Z + cos X cos(2Y) sin Z + sin X cos Y cos(2Z)``

These Fourier truncations are the formulas used throughout the lattice
literature. Sources for the surfaces and the nodal approximations:

* H. A. Schwarz, Gesammelte Mathematische Abhandlungen, Springer, 1890.
* E. R. Neovius, Bestimmung zweier specieller periodischer Minimalflächen,
  Helsingfors, 1883.
* A. H. Schoen, Infinite periodic minimal surfaces without self-intersections,
  NASA Technical Note TN D-5541, 1970.
* H. G. von Schnering and R. Nesper, "Nodal surfaces of Fourier series:
  fundamental invariants of structured matter," Z. Phys. B 83, 407–412, 1991.
* M. Wohlgemuth, N. Yufa, J. Hoffman, and E. L. Thomas, "Triply periodic
  bicontinuous cubic microdomain morphologies by symmetries,"
  Macromolecules 34, 6083–6089, 2001.

A uniform cell size uses the phase ``2π * coordinate / λ``. A spatially
varying cell size on a rectilinear grid uses the trapezoidal cumulative
phase along each grid axis,

    X(x) = 2π x0 / λ(x0) + ∫_{x0}^{x} 2π / λ(s) ds

(and the same for Y and Z), where ``x0`` is the first sample on that axis.
When ``λ`` is constant this is exactly ``2π x / λ``. The integral is
path-dependent if ``λ`` varies in every direction at once, so grading
should change slowly compared with one cell.
"""

from __future__ import annotations

import numpy as np

from formfollowsforce.surfaces.grid import as_coordinates, grid_axes, make_grid

__all__ = [
    "CITATIONS",
    "TPMS_KINDS",
    "graded_cell_size",
    "graded_thickness",
    "level_set_formula",
    "sweep_cell_volume_fractions",
    "tpms_field",
    "tpms_phi",
]

TPMS_KINDS = ("gyroid", "schwarz_p", "schwarz_d", "neovius", "fischer_koch_s")

FORMULAS = {
    "gyroid": "sin(X) cos(Y) + sin(Y) cos(Z) + sin(Z) cos(X)",
    "schwarz_p": "cos(X) + cos(Y) + cos(Z)",
    "schwarz_d": (
        "sin(X) sin(Y) sin(Z) + sin(X) cos(Y) cos(Z)"
        " + cos(X) sin(Y) cos(Z) + cos(X) cos(Y) sin(Z)"
    ),
    "neovius": "3 (cos(X) + cos(Y) + cos(Z)) + 4 cos(X) cos(Y) cos(Z)",
    "fischer_koch_s": (
        "cos(2X) sin(Y) cos(Z) + cos(X) cos(2Y) sin(Z) + sin(X) cos(Y) cos(2Z)"
    ),
}

_ALIASES = {
    "gyroid": "gyroid",
    "schwarz_p": "schwarz_p",
    "schwarz-p": "schwarz_p",
    "primitive": "schwarz_p",
    "schwarz_d": "schwarz_d",
    "schwarz-d": "schwarz_d",
    "diamond": "schwarz_d",
    "neovius": "neovius",
    "fischer_koch_s": "fischer_koch_s",
    "fischer-koch-s": "fischer_koch_s",
    "fischer_koch": "fischer_koch_s",
    "fks": "fischer_koch_s",
}

CITATIONS = (
    "H. A. Schwarz, Gesammelte Mathematische Abhandlungen, Springer, 1890.",
    "E. R. Neovius, Bestimmung zweier specieller periodischer Minimalflächen, Helsingfors, 1883.",
    "A. H. Schoen, Infinite periodic minimal surfaces without self-intersections, NASA TN D-5541, 1970.",
    "H. G. von Schnering and R. Nesper, Nodal surfaces of Fourier series: fundamental invariants of structured matter, Z. Phys. B 83, 407-412, 1991.",
    "M. Wohlgemuth, N. Yufa, J. Hoffman, and E. L. Thomas, Triply periodic bicontinuous cubic microdomain morphologies by symmetries, Macromolecules 34, 6083-6089, 2001.",
)

_GRAD_FLOOR = 1e-14


def resolve_kind(kind: str) -> str:
    """Map a kind name or alias to a canonical :data:`TPMS_KINDS` entry."""
    if not isinstance(kind, str):
        raise TypeError("kind must be a string")
    key = kind.strip().lower().replace(" ", "_")
    if key not in _ALIASES:
        raise ValueError(f"unknown TPMS kind {kind!r}; expected one of {TPMS_KINDS}")
    return _ALIASES[key]


def level_set_formula(kind: str) -> str:
    """Return the nodal function ``φ(X, Y, Z)`` for ``kind``.

    The approximate surface is ``φ = 0``, with ``X = 2πx/λ`` and the same
    scaling for ``Y`` and ``Z``. ``λ`` is ``cell_size``.
    """
    return FORMULAS[resolve_kind(kind)]


def _eval_phi_and_phase_gradient(kind: str, X, Y, Z):
    """Return ``φ`` and ``(∂φ/∂X, ∂φ/∂Y, ∂φ/∂Z)`` for phases in radians."""
    sX, cX = np.sin(X), np.cos(X)
    sY, cY = np.sin(Y), np.cos(Y)
    sZ, cZ = np.sin(Z), np.cos(Z)
    if kind == "gyroid":
        phi = sX * cY + sY * cZ + sZ * cX
        dX = cX * cY - sX * sZ
        dY = cY * cZ - sX * sY
        dZ = cX * cZ - sY * sZ
    elif kind == "schwarz_p":
        phi = cX + cY + cZ
        dX, dY, dZ = -sX, -sY, -sZ
    elif kind == "schwarz_d":
        phi = sX * sY * sZ + sX * cY * cZ + cX * sY * cZ + cX * cY * sZ
        dX = cX * sY * sZ + cX * cY * cZ - sX * sY * cZ - sX * cY * sZ
        dY = sX * cY * sZ - sX * sY * cZ + cX * cY * cZ - cX * sY * sZ
        dZ = sX * sY * cZ - sX * cY * sZ - cX * sY * sZ + cX * cY * cZ
    elif kind == "neovius":
        phi = 3.0 * (cX + cY + cZ) + 4.0 * cX * cY * cZ
        dX = -3.0 * sX - 4.0 * sX * cY * cZ
        dY = -3.0 * sY - 4.0 * cX * sY * cZ
        dZ = -3.0 * sZ - 4.0 * cX * cY * sZ
    elif kind == "fischer_koch_s":
        s2X = 2.0 * sX * cX
        s2Y = 2.0 * sY * cY
        s2Z = 2.0 * sZ * cZ
        c2X = cX * cX - sX * sX
        c2Y = cY * cY - sY * sY
        c2Z = cZ * cZ - sZ * sZ
        phi = c2X * sY * cZ + cX * c2Y * sZ + sX * cY * c2Z
        dX = -2.0 * s2X * sY * cZ - sX * c2Y * sZ + cX * cY * c2Z
        dY = c2X * cY * cZ - 2.0 * cX * s2Y * sZ - sX * sY * c2Z
        dZ = -c2X * sY * sZ + cX * c2Y * cZ - 2.0 * sX * cY * s2Z
    else:
        raise ValueError(f"unknown TPMS kind {kind!r}")
    return phi, dX, dY, dZ


def _cumulative_phases(x, y, z, cell):
    """Trapezoidal phase along each axis. See the module docstring."""
    omega = 2.0 * np.pi / cell

    def along(coord, omega_axis0):
        phase = np.empty_like(omega_axis0)
        phase[0] = coord[0] * omega_axis0[0]
        if coord.size == 1:
            return phase
        delta = np.diff(coord)
        mid = 0.5 * (omega_axis0[:-1] + omega_axis0[1:])
        incr = mid * delta.reshape((delta.size,) + (1,) * (mid.ndim - 1))
        phase[1:] = phase[0] + np.cumsum(incr, axis=0)
        return phase

    phase_x = along(x, omega)
    phase_y = np.moveaxis(along(y, np.moveaxis(omega, 1, 0)), 0, 1)
    phase_z = np.moveaxis(along(z, np.moveaxis(omega, 2, 0)), 0, 2)
    return phase_x, phase_y, phase_z


def _phase_grad_norm(dX, dY, dZ, phase_x, phase_y, phase_z, x, y, z):
    edge = 2 if min(x.size, y.size, z.size) >= 3 else 1
    px = np.gradient(phase_x, x, y, z, edge_order=edge)
    py = np.gradient(phase_y, x, y, z, edge_order=edge)
    pz = np.gradient(phase_z, x, y, z, edge_order=edge)
    gx = dX * px[0] + dY * py[0] + dZ * pz[0]
    gy = dX * px[1] + dY * py[1] + dZ * pz[1]
    gz = dX * px[2] + dY * py[2] + dZ * pz[2]
    return np.sqrt(gx * gx + gy * gy + gz * gz)


def _phases_and_grad_norm(kind, X, Y, Z, cell_size):
    cell = np.asarray(cell_size, dtype=float)
    if cell.ndim == 0:
        if not np.isfinite(cell) or float(cell) <= 0.0:
            raise ValueError("cell_size must be positive and finite")
        lam = float(cell)
        omega = 2.0 * np.pi / lam
        phi, dX, dY, dZ = _eval_phi_and_phase_gradient(kind, omega * X, omega * Y, omega * Z)
        gnorm = omega * np.sqrt(dX * dX + dY * dY + dZ * dZ)
        return phi, gnorm

    try:
        cell_b = np.array(np.broadcast_to(cell, np.shape(X)), dtype=float, copy=True)
    except ValueError as exc:
        raise ValueError(
            f"cell_size has shape {cell.shape}, which does not broadcast to the grid shape {np.shape(X)}"
        ) from exc
    if not np.all(np.isfinite(cell_b)) or np.any(cell_b <= 0.0):
        raise ValueError("cell_size must be positive and finite")
    if np.min(cell_b) == np.max(cell_b):
        return _phases_and_grad_norm(kind, X, Y, Z, float(cell_b.flat[0]))

    x, y, z = grid_axes((X, Y, Z))
    phase_x, phase_y, phase_z = _cumulative_phases(x, y, z, cell_b)
    phi, dX, dY, dZ = _eval_phi_and_phase_gradient(kind, phase_x, phase_y, phase_z)
    gnorm = _phase_grad_norm(dX, dY, dZ, phase_x, phase_y, phase_z, x, y, z)
    return phi, gnorm


def tpms_phi(kind, grid, cell_size):
    """Raw nodal function ``φ`` on ``grid`` (before sheet or skeletal offset).

    ``grid`` is ``(X, Y, Z)``. ``cell_size`` is ``λ``, a positive number or a
    positive array broadcast to the grid. See the module docstring for the
    graded-phase definition. The returned array has the broadcast shape of
    the coordinates.
    """
    kind = resolve_kind(kind)
    X, Y, Z = as_coordinates(grid)
    phi, _gnorm = _phases_and_grad_norm(kind, X, Y, Z, cell_size)
    return phi


def _broadcast_thickness(thickness, shape):
    thick = np.asarray(thickness, dtype=float)
    if thick.ndim == 0:
        if not np.isfinite(thick):
            raise ValueError("thickness must be finite")
        return thick
    try:
        thick_b = np.broadcast_to(thick, shape)
    except ValueError as exc:
        raise ValueError(
            f"thickness has shape {thick.shape}, which does not broadcast to the grid shape {shape}"
        ) from exc
    if not np.all(np.isfinite(thick_b)):
        raise ValueError("thickness must be finite")
    return thick_b


def tpms_field(kind, grid, cell_size, thickness, *, variant: str = "sheet"):
    """Implicit TPMS solid. Negative inside the material, zero on the boundary.

    Parameters
    ----------
    kind:
        One of :data:`TPMS_KINDS` (hyphenated aliases such as ``"schwarz-p"``
        and ``"diamond"`` are accepted).
    grid:
        ``(X, Y, Z)`` coordinate arrays, usually from :func:`make_grid`.
    cell_size:
        Lattice period ``λ`` in the same length units as ``grid``. A positive
        scalar, or a positive array on a rectilinear grid for a graded period.
    thickness:
        Length in the same units as ``grid``. See ``variant``.
    variant:
        ``"sheet"`` (default) or ``"skeletal"``.

    Sheet
        A wall of approximate thickness ``thickness`` centered on ``φ = 0``:

            F = |φ| / ||∇φ|| - thickness / 2

        ``thickness`` must be ``>= 0``. ``thickness = 0`` is the zero-area
        mid-surface.

    Skeletal
        The solid network on the ``φ <= 0`` side, with the interface offset
        along the approximate normal by ``thickness``:

            F = φ / ||∇φ|| - thickness

        ``thickness = 0`` is the unshifted network. Positive thickness
        fattens it (the interface moves into the old void); negative
        thickness thins it. This is a signed offset of the mid-surface,
        not a strut diameter. Read the volume fraction off a grid count
        rather than guessing it from the offset.

    Both fields are a first-order (gradient) approximation to signed
    distance, so the true geometric thickness varies where ``||∇φ||``
    changes quickly. ``||∇φ||`` is floored at 1e-14 so isolated critical
    points do not divide by zero. ``φ`` itself is the nodal approximation
    documented in :func:`level_set_formula`, not an exact minimal surface.
    """
    if variant not in ("sheet", "skeletal"):
        raise ValueError("variant must be 'sheet' or 'skeletal'")
    kind = resolve_kind(kind)
    X, Y, Z = as_coordinates(grid)
    phi, gnorm = _phases_and_grad_norm(kind, X, Y, Z, cell_size)
    gnorm = np.maximum(gnorm, _GRAD_FLOOR)
    thick = _broadcast_thickness(thickness, np.shape(phi))
    if variant == "sheet":
        if np.any(np.asarray(thick) < 0.0):
            raise ValueError("sheet thickness must be non-negative")
        field = np.abs(phi) / gnorm - 0.5 * thick
    else:
        field = phi / gnorm - thick
    return np.asarray(field, dtype=float)


def _graded_map(scalar_field, low, high, *, gamma, name, positive):
    gamma = float(gamma)
    if not np.isfinite(gamma) or gamma <= 0.0:
        raise ValueError("gamma must be a positive finite number")
    low = float(low)
    high = float(high)
    if not np.isfinite(low) or not np.isfinite(high):
        raise ValueError(f"{name} bounds must be finite")
    if positive and (low <= 0.0 or high <= 0.0):
        raise ValueError(f"{name} bounds must be positive")
    data = np.asarray(scalar_field, dtype=float)
    if not np.all(np.isfinite(data)):
        raise ValueError("scalar field must be finite")
    clipped = np.clip(data, 0.0, 1.0)
    if gamma != 1.0:
        clipped = clipped**gamma
    return low + (high - low) * clipped


def graded_thickness(density_field, t_min, t_max, *, gamma: float = 1.0):
    """Map a density in ``[0, 1]`` to a local thickness.

    ``thickness = t_min + (t_max - t_min) * clip(density, 0, 1) ** gamma``.

    This is the hook for a later topology-optimization density: pass the
    result as ``thickness`` to :func:`tpms_field`. ``gamma = 1`` is linear.
    ``gamma > 1`` stays closer to ``t_min`` until the density is near 1.
    Values outside ``[0, 1]`` are clipped. For a sheet, keep both ends
    non-negative; :func:`tpms_field` rejects a negative sheet thickness.
    """
    return _graded_map(density_field, t_min, t_max, gamma=gamma, name="thickness", positive=False)


def graded_cell_size(scalar_field, size_min, size_max, *, gamma: float = 1.0):
    """Map a scalar in ``[0, 1]`` to a local cell size.

    Same affine-power map as :func:`graded_thickness`. Both ``size_min`` and
    ``size_max`` must be positive. Pass the result as ``cell_size`` to
    :func:`tpms_field` on a rectilinear grid. Grade slowly relative to one
    cell; see the module docstring.
    """
    return _graded_map(
        scalar_field, size_min, size_max, gamma=gamma, name="cell size", positive=True
    )


def sweep_cell_volume_fractions(
    thicknesses,
    *,
    kinds=TPMS_KINDS,
    variant: str = "sheet",
    cell_size: float = 1.0,
    n: int = 64,
):
    """Voxel volume fraction of one cell at each thickness.

    Samples ``n`` voxel centers along each axis of ``[0, cell_size)``.
    The fraction is ``count(F <= 0) / n**3``. It is a grid measurement of
    the implicit solid, not a manufactured relative density.

    Returns a dict mapping each canonical kind to a list of records
    ``{thickness, solid_count, sample_count, volume_fraction}``.
    """
    if variant not in ("sheet", "skeletal"):
        raise ValueError("variant must be 'sheet' or 'skeletal'")
    n = int(n)
    if n < 2:
        raise ValueError("n must be at least 2")
    cell_size = float(cell_size)
    if not np.isfinite(cell_size) or cell_size <= 0.0:
        raise ValueError("cell_size must be positive and finite")
    values = [float(t) for t in thicknesses]
    if variant == "sheet" and any(t < 0.0 for t in values):
        raise ValueError("sheet thicknesses must be non-negative")
    grid = make_grid((0.0, 0.0, 0.0), cell_size, n, sample="centers")
    out = {}
    for kind in kinds:
        canonical = resolve_kind(kind)
        rows = []
        for thickness in values:
            field = tpms_field(canonical, grid, cell_size, thickness, variant=variant)
            solid = int(np.count_nonzero(field <= 0.0))
            total = int(field.size)
            rows.append(
                {
                    "thickness": thickness,
                    "solid_count": solid,
                    "sample_count": total,
                    "volume_fraction": solid / total,
                }
            )
        out[canonical] = rows
    return out
