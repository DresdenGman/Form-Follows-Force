"""Lattices inside a design envelope: graded TPMS sheets and Voronoi struts.

Thickness follows a supplied scalar field (density or von Mises), normalized
to [0, 1]. This is a direct geometric grading, not the de-homogenization
projection of Pantz and Trabelsi or Groen and Sigmund. Those papers are the
reason the idea is interesting; this is the simplified version a scale model
can actually print.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage
from scipy.spatial import Voronoi

from formfollowsforce.tpms import SURFACES, sample_grid, sheet_mask


def grade_thickness(field: np.ndarray, t_min: float, t_max: float) -> np.ndarray:
    f = np.asarray(field, dtype=float)
    lo, hi = np.percentile(f, 5), np.percentile(f, 95)
    if hi <= lo:
        norm = np.zeros_like(f)
    else:
        norm = np.clip((f - lo) / (hi - lo), 0.0, 1.0)
    return t_min + (t_max - t_min) * norm


def tpms_sheet(
    shape: tuple[int, int, int],
    pitch: float,
    period: float,
    thickness,
    kind: str = "gyroid",
    origin=(0.0, 0.0, 0.0),
    envelope: np.ndarray | None = None,
) -> np.ndarray:
    x, y, z = sample_grid(shape, pitch, origin)
    phi = SURFACES[kind](x, y, z, period)
    solid = sheet_mask(phi, thickness)
    if envelope is not None:
        solid &= envelope
    return solid


def voronoi_struts(
    envelope: np.ndarray,
    pitch: float,
    n_points: int,
    radius_mm: float,
    seed: int = 7,
    grade: np.ndarray | None = None,
    radius_min_mm: float | None = None,
) -> np.ndarray:
    """Struts along finite Voronoi edges whose midpoints lie in ``envelope``.

    Edges are rasterized, then a Euclidean distance transform inflates them to
    a radius. If ``grade`` is set, the local radius interpolates from
    ``radius_min_mm`` to ``radius_mm``.
    """
    coords = np.argwhere(envelope)
    if len(coords) < 8:
        raise ValueError("envelope is empty")
    rng = np.random.default_rng(seed)
    take = min(n_points, len(coords))
    choice = rng.choice(len(coords), size=take, replace=False)
    pts = coords[choice].astype(float)
    # Jitter off the lattice so Voronoi is non-degenerate, and keep a margin
    # of points outside the box so ridges exist in the interior.
    pts = pts + rng.normal(0.0, 0.15, size=pts.shape)
    vor = Voronoi(pts)
    skel = np.zeros(envelope.shape, dtype=bool)
    for ridge in vor.ridge_vertices:
        if len(ridge) != 2 or -1 in ridge:
            continue
        p = vor.vertices[ridge[0]]
        q = vor.vertices[ridge[1]]
        mid = 0.5 * (p + q)
        mi = np.round(mid).astype(int)
        if np.any(mi < 0) or np.any(mi >= np.array(envelope.shape)):
            continue
        if not envelope[tuple(mi)]:
            continue
        _draw_segment(skel, p, q)
    skel &= envelope
    if not np.any(skel):
        # Fall back to the sample points themselves so the lattice is never empty.
        for c in coords[choice]:
            skel[tuple(np.clip(np.round(c).astype(int), 0, np.array(envelope.shape) - 1))] = True
    dist_mm = ndimage.distance_transform_edt(~skel) * pitch
    if grade is None or radius_min_mm is None:
        solid = dist_mm <= radius_mm
    else:
        local = grade_thickness(grade, radius_min_mm, radius_mm)
        solid = dist_mm <= local
    return solid & ndimage.binary_dilation(envelope, iterations=1)


def _draw_segment(grid: np.ndarray, p: np.ndarray, q: np.ndarray) -> None:
    length = float(np.linalg.norm(q - p))
    steps = max(int(np.ceil(length * 2)), 1)
    shape = np.array(grid.shape)
    for t in np.linspace(0.0, 1.0, steps + 1):
        point = p * (1.0 - t) + q * t
        idx = np.round(point).astype(int)
        if np.any(idx < 0) or np.any(idx >= shape):
            continue
        grid[tuple(idx)] = True
