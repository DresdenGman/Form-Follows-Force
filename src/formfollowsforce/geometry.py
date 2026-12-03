"""Turn density fields into scale-model and full-size meshes.

Lengths below are the *intended* printed size and the *concept* full size.
They are geometric scales of the same mesh. They are not calibrated structural
prototypes.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage

from formfollowsforce.lattices import voronoi_struts
from formfollowsforce.meshing import field_to_mesh, save_mesh, scale_mesh, smooth_binary
from formfollowsforce.tpms import gyroid, sample_grid


@dataclass
class SizedMesh:
    report: dict
    pitch_mm: float
    scale_height_mm: float
    full_height_mm: float
    full_report: dict | None = None


def _threshold_field(density: np.ndarray, threshold: float, void: np.ndarray | None, sigma: float) -> np.ndarray:
    solid = density >= threshold
    if void is not None:
        solid = solid & ~void
    field = smooth_binary(solid, sigma=sigma)
    if void is not None:
        # Keep the reserved void from being blurred shut.
        field = field.copy()
        field[void] = 0.0
    return field


def mesh_from_density(
    density: np.ndarray,
    pitch_mm: float,
    *,
    threshold: float = 0.5,
    void: np.ndarray | None = None,
    sigma: float = 0.7,
    origin=(0.0, 0.0, 0.0),
):
    field = _threshold_field(density, threshold, void, sigma)
    return field_to_mesh(field, level=0.5, pitch=pitch_mm, origin=origin, outside=-0.1)


def extrude_chair_profile(
    density: np.ndarray,
    pitch_mm: float,
    *,
    threshold: float = 0.5,
    frame_mm: float = 8.0,
    gap_mm: float = 28.0,
    seat_z: tuple[float, float] = (0.38, 0.46),
    back_x: tuple[float, float] = (0.04, 0.20),
    void: np.ndarray | None = None,
) -> np.ndarray:
    """Two side frames from a 2-D density, plus seat and back webs between them.

    ``density`` is shaped (nely, nelx) = (z, x).
    """
    solid = density >= threshold
    if void is not None:
        solid = solid & ~void
    slab = np.transpose(solid)  # (x, z)
    nelx, nelz = slab.shape
    frame = max(2, int(round(frame_mm / pitch_mm)))
    gap = max(4, int(round(gap_mm / pitch_mm)))
    nely = gap + 2 * frame
    vol = np.zeros((nelx, nely, nelz), dtype=bool)
    vol[:, 0:frame, :] = slab[:, None, :]
    vol[:, nely - frame : nely, :] = slab[:, None, :]
    z0, z1 = int(seat_z[0] * nelz), int(seat_z[1] * nelz)
    x0, x1 = int(back_x[0] * nelx), int(back_x[1] * nelx)
    seat = np.zeros_like(slab)
    seat[:, z0:z1] = slab[:, z0:z1]
    back = np.zeros_like(slab)
    back[x0:x1, z1:] = slab[x0:x1, z1:]
    web = seat | back
    vol[:, frame : nely - frame, :] |= web[:, None, :]
    return vol


def graded_gyroid_in_density(
    density: np.ndarray,
    pitch_mm: float,
    *,
    zoom: int = 2,
    period_mm: float = 10.0,
    solid_cut: float = 0.72,
    void_cut: float = 0.18,
    t_min: float = 0.18,
    t_max: float = 0.85,
    deck_layers: int = 0,
) -> tuple[np.ndarray, float]:
    """Replace mid-density cells with a gyroid sheet whose thickness follows density.

    Fully solid cells (above ``solid_cut``) stay solid. Cells below ``void_cut``
    stay empty. Returns the fine boolean grid and its pitch.
    """
    fine_pitch = pitch_mm / zoom
    fine = ndimage.zoom(density.astype(float), zoom, order=1)
    x, y, z = sample_grid(fine.shape, fine_pitch, origin=(0.0, 0.0, 0.0))
    phi = gyroid(x, y, z, period_mm)
    span = np.clip((fine - void_cut) / max(1e-6, solid_cut - void_cut), 0.0, 1.0)
    thickness = t_min + (t_max - t_min) * span
    solid = (fine >= solid_cut) | ((fine >= void_cut) & (np.abs(phi) <= thickness))
    if deck_layers > 0:
        solid[:, :, -deck_layers * zoom :] = True
    return solid, fine_pitch


def lamp_fields(
    stand_density: np.ndarray,
    stand_pitch: float,
    *,
    shade_height_mm: float,
    shade_radius_mm: float,
    shade_pitch: float = 1.6,
    period_mm: float = 12.0,
    shell_t: float = 0.55,
) -> dict[str, tuple[np.ndarray, float]]:
    """Implicit lamp: optimized stand unioned with a gyroid shade, plus baselines.

    The shade is a flared drum. Its wall is a gyroid sheet clipped to a thin
    annular envelope. A second shade uses Voronoi struts in the same envelope.
    """
    nx, ny, nz = stand_density.shape
    stand_h = nz * stand_pitch
    stand_w = max(nx, ny) * stand_pitch
    total_h = stand_h + shade_height_mm * 0.92
    radius = max(stand_w * 0.55, shade_radius_mm * 1.15)
    gx = int(np.ceil(2 * radius / shade_pitch))
    gy = gx
    gz = int(np.ceil(total_h / shade_pitch))
    # Center the stand in x,y. Stand grid occupies z = 0..stand_h.
    origin_x = (gx * shade_pitch) / 2 - (nx * stand_pitch) / 2
    origin_y = (gy * shade_pitch) / 2 - (ny * stand_pitch) / 2

    def stand_to_fine(density: np.ndarray) -> np.ndarray:
        # Map fine cell centers back to the coarse density.
        xs = (np.arange(gx) + 0.5) * shade_pitch
        ys = (np.arange(gy) + 0.5) * shade_pitch
        zs = (np.arange(gz) + 0.5) * shade_pitch
        X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
        ix = (X - origin_x) / stand_pitch - 0.5
        iy = (Y - origin_y) / stand_pitch - 0.5
        iz = Z / stand_pitch - 0.5
        coords = np.vstack([ix.ravel(), iy.ravel(), iz.ravel()])
        sampled = ndimage.map_coordinates(density.astype(float), coords, order=1, cval=0.0)
        return sampled.reshape(gx, gy, gz)

    stand_field = stand_to_fine(stand_density)

    xs = (np.arange(gx) + 0.5) * shade_pitch
    ys = (np.arange(gy) + 0.5) * shade_pitch
    zs = (np.arange(gz) + 0.5) * shade_pitch
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    cx = gx * shade_pitch / 2
    cy = gy * shade_pitch / 2
    R = np.sqrt((X - cx) ** 2 + (Y - cy) ** 2)
    # Shade lives above the stand, with a short overlap so the union is connected.
    z0 = stand_h - 0.08 * shade_height_mm
    z1 = stand_h + shade_height_mm
    zt = np.clip((Z - z0) / max(1e-6, z1 - z0), 0.0, 1.0)
    r_outer = shade_radius_mm * (0.55 + 0.50 * np.sin(np.pi * np.clip(zt, 0, 1)))
    r_inner = np.maximum(0.0, r_outer - 3.2)
    envelope = (Z >= z0) & (Z <= z1) & (R <= r_outer) & (R >= r_inner)
    # Open the very top and leave the bottom ring so it can sit on the stand.
    envelope &= Z <= (z1 - 0.08 * shade_height_mm)

    phi = gyroid(X, Y, Z, period_mm)
    shade = envelope & (np.abs(phi) <= shell_t)
    # A solid rim where the shade meets the stand.
    rim = (Z >= z0) & (Z <= z0 + 2.4) & (R <= shade_radius_mm * 0.62) & (R >= shade_radius_mm * 0.28)
    shade = shade | rim

    combined = (stand_field >= 0.5) | shade

    # Plain shell baseline shade of similar wall, for the baseline lamp.
    plain = envelope & (R >= r_outer - 1.5)
    plain = plain | rim

    # Voronoi alternate shade.
    vor = voronoi_struts(envelope, shade_pitch, n_points=70, radius_mm=1.15, seed=11)
    vor = vor | rim

    return {
        "pitch": shade_pitch,
        "stand": stand_field,
        "lamp": combined.astype(float),
        "shade": shade.astype(float),
        "plain_shade": plain.astype(float),
        "voronoi_shade": vor.astype(float),
        "shade_only_volume_fraction": float(shade.mean()),
    }


def mesh_lamp_piece(field: np.ndarray, pitch: float, sigma: float = 0.6):
    blurred = ndimage.gaussian_filter(field.astype(float), sigma=sigma)
    return field_to_mesh(blurred, level=0.5, pitch=pitch, outside=-0.1)
