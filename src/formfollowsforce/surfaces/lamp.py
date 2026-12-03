"""A thin gyroid shade: a sheet band on a surface of revolution.

The round-1 sample filled the solid of revolution with a gyroid. This shade
keeps material only where two things are true at once: the point lies in a
thin band around the meridian ``r(z)``, and it lies in the gyroid sheet.
Wall thickness and cell size follow an openness field that is 0 at the bulb
and 1 at the rim, so the shell is denser near the bulb and more open at the rim.

Light transmission is a ray-cast proxy on the voxel model, not a measured
lamp. Printability checks compare that same voxel model with stated FDM and
SLA rules of thumb. They are not print trials.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage

from formfollowsforce.surfaces.grid import grid_axes, make_grid
from formfollowsforce.surfaces.mesh import implicit_surface_of_revolution, intersect_fields, mesh_field
from formfollowsforce.surfaces.tpms import graded_cell_size, graded_thickness, tpms_field


@dataclass(frozen=True)
class ShadeSpec:
    """Millimetre geometry of the shade of revolution."""

    height: float = 72.0
    radius_bulb: float = 24.0
    radius_rim: float = 48.0
    band_half_width: float = 2.2
    thickness_bulb: float = 1.6
    thickness_rim: float = 0.9
    cell_bulb: float = 8.0
    cell_rim: float = 14.0
    pitch: float = 0.8
    margin: float = 3.0
    rim_height: float = 3.2
    seat_height: float = 12.0
    seat_inner: float = 13.2
    seat_outer: float = 18.5
    min_feature: float = 1.2

    def radius(self, z):
        """Flare from the bulb end (z = 0) to the rim (z = height)."""
        t = np.clip(np.asarray(z, dtype=float) / self.height, 0.0, 1.0)
        return self.radius_bulb + (self.radius_rim - self.radius_bulb) * t**1.15


@dataclass(frozen=True)
class Transmission:
    """Ray-cast fractions. Each is a count divided by the number of rays.

    ``pore_transmission`` ignores the open top and bottom: it is side exits
    divided by side exits plus hits. ``pore_lower`` and ``pore_upper`` are
    that same ratio for events in the bottom 40% and the top 30% of the
    height, which is where the openness grading should show up.
    """

    n_rays: int
    hit_solid: float
    escape_top: float
    escape_bottom: float
    escape_side: float
    pore_transmission: float
    pore_lower: float
    pore_upper: float
    n_lower: int
    n_upper: int

    def as_dict(self) -> dict:
        return {
            "n_rays": self.n_rays,
            "hit_solid": self.hit_solid,
            "escape_top": self.escape_top,
            "escape_bottom": self.escape_bottom,
            "escape_side": self.escape_side,
            "pore_transmission": self.pore_transmission,
            "pore_lower": self.pore_lower,
            "pore_upper": self.pore_upper,
            "n_lower": self.n_lower,
            "n_upper": self.n_upper,
        }


def shade_grid(spec: ShadeSpec):
    """Node grid that contains the band with ``spec.margin`` of empty space."""
    radius = max(spec.radius_bulb, spec.radius_rim) + spec.band_half_width + spec.margin
    size_xy = 2.0 * radius
    origin = (-radius, -radius, -spec.margin)
    size = (size_xy, size_xy, spec.height + 2.0 * spec.margin)
    shape = tuple(max(8, int(round(length / spec.pitch)) + 1) for length in size)
    return make_grid(origin, size, shape, sample="nodes")


def shade_field(spec: ShadeSpec, grid=None):
    """Implicit solid of the graded gyroid band. Negative inside the material.

    Openness is 0 at z = 0 and 1 at z = height. Thickness uses
    ``graded_thickness(1 - openness)`` so the bulb end is the thick end.
    Cell size uses ``graded_cell_size(openness)`` so the rim has the larger cells.
    """
    if grid is None:
        grid = shade_grid(spec)
    X, Y, Z = grid
    openness = np.clip(Z / spec.height, 0.0, 1.0)
    thickness = graded_thickness(1.0 - openness, spec.thickness_rim, spec.thickness_bulb)
    cell = graded_cell_size(openness, spec.cell_bulb, spec.cell_rim)
    sheet = tpms_field("gyroid", grid, cell, thickness, variant="sheet")
    # The band is a closed solid of revolution: a slab between z = 0 and the
    # rim, with radial half-width ``band_half_width`` about r(z).
    radial = np.hypot(X, Y) - spec.radius(Z)
    band = np.maximum(np.abs(radial) - spec.band_half_width, np.maximum(-Z, Z - spec.height))
    return intersect_fields(sheet, band), grid


def finished_shade_grid(spec: ShadeSpec):
    """Grid that includes the bulb-holder seat below z = 0."""
    radius = max(spec.radius_bulb, spec.radius_rim, spec.seat_outer) + spec.band_half_width + spec.margin
    size_xy = 2.0 * radius
    origin = (-radius, -radius, -spec.seat_height - spec.margin)
    size = (size_xy, size_xy, spec.height + spec.seat_height + 2.0 * spec.margin)
    shape = tuple(max(8, int(round(length / spec.pitch)) + 1) for length in size)
    return make_grid(origin, size, shape, sample="nodes")


def hardware_mask(grid, spec: ShadeSpec, band_half: float | None = None) -> np.ndarray:
    """Solid top rim, bottom rim, and the socket that slips over the stand.

    The socket inner radius is ``seat_inner``. Size it from the stand density
    in ``results/lamp_stand.npz``; it is a geometric clearance, not a measured fit.
    """
    X, Y, Z = grid
    radius = np.hypot(X, Y)
    wall = spec.radius(np.clip(Z, 0.0, spec.height))
    half = spec.band_half_width if band_half is None else float(band_half)
    # Overlap the gyroid window by one pitch so the rings and the sheet share
    # voxels. Without that, marching cubes and the component filter can drop a ring.
    overlap = max(spec.pitch, 0.8)
    top = (Z >= spec.height - spec.rim_height - overlap) & (Z <= spec.height) & (np.abs(radius - wall) <= half + 0.8)
    bottom = (Z >= 0.0) & (Z <= spec.rim_height + overlap) & (radius >= spec.seat_outer - 0.4) & (radius <= wall + half + 0.4)
    seat = (Z >= -spec.seat_height) & (Z <= spec.rim_height) & (radius >= spec.seat_inner) & (radius <= spec.seat_outer)
    return top | bottom | seat


def shade_voxels(spec: ShadeSpec, grid=None, field=None) -> np.ndarray:
    """Boolean voxel mask on the grid nodes, True inside the shade solid."""
    if field is None or grid is None:
        field, grid = shade_field(spec, grid)
    return np.asarray(field) <= 0.0


def connected_component_count(solid: np.ndarray) -> int:
    """Number of 6-connected solid components, including single-voxel specks."""
    _, count = ndimage.label(solid, structure=ndimage.generate_binary_structure(3, 1))
    return int(count)


def keep_largest_component(solid: np.ndarray) -> tuple[np.ndarray, float]:
    """Return the largest 6-connected component and the dropped solid fraction."""
    labels, count = ndimage.label(solid, structure=ndimage.generate_binary_structure(3, 1))
    if count <= 1:
        return solid, 0.0
    sizes = np.bincount(labels.ravel())
    sizes[0] = 0
    keep = int(np.argmax(sizes))
    dropped = 1.0 - float(sizes[keep] / sizes.sum())
    return labels == keep, dropped


def _ray_voxel(solid: np.ndarray, origin: np.ndarray, direction: np.ndarray, max_steps: int = 10000):
    """Walk a ray in index space. Return ('hit', face) or ('exit', face).

    ``origin`` and ``direction`` are both in continuous index coordinates
    (one unit per voxel). ``direction`` need not be a unit vector. ``face``
    is the axis the ray last crossed, signed by the step.
    """
    direction = np.asarray(direction, dtype=float)
    norm = float(np.linalg.norm(direction))
    if norm == 0.0 or not np.isfinite(norm):
        raise ValueError("ray direction must be nonzero and finite")
    direction = direction / norm
    shape = np.asarray(solid.shape)
    voxel = np.floor(np.asarray(origin, dtype=float)).astype(int)
    step = np.zeros(3, dtype=int)
    tmax = np.full(3, np.inf)
    tdelta = np.full(3, np.inf)
    for axis in range(3):
        if direction[axis] > 0.0:
            step[axis] = 1
            tmax[axis] = (voxel[axis] + 1.0 - origin[axis]) / direction[axis]
            tdelta[axis] = 1.0 / direction[axis]
        elif direction[axis] < 0.0:
            step[axis] = -1
            tmax[axis] = (voxel[axis] - origin[axis]) / direction[axis]
            tdelta[axis] = -1.0 / direction[axis]
    labels = ("+x", "-x", "+y", "-y", "+z", "-z")
    face = "inside"
    for _ in range(max_steps):
        if np.any(voxel < 0) or np.any(voxel >= shape):
            return "exit", face, None
        here = tuple(int(v) for v in voxel)
        if solid[here]:
            return "hit", face, int(voxel[2])
        axis = int(np.argmin(tmax))
        voxel[axis] += step[axis]
        tmax[axis] += tdelta[axis]
        face = labels[axis * 2 + (0 if step[axis] > 0 else 1)]
    return "exit", face, None


def fibonacci_directions(n_rays: int) -> np.ndarray:
    """Approximately uniform directions on the sphere. Shape (n, 3)."""
    if n_rays < 4:
        raise ValueError("need at least 4 rays")
    i = np.arange(n_rays)
    z = 1.0 - 2.0 * (i + 0.5) / n_rays
    radius = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    theta = np.pi * (1.0 + 5.0**0.5) * i
    return np.column_stack([radius * np.cos(theta), radius * np.sin(theta), z])


def _trace_shade_ray(solid, origin_index, direction_index, spec: ShadeSpec, origin_xyz, spacing) -> tuple[str, float | None]:
    """Classify one ray: hit, top, bottom, or side, plus the event z in mm.

    A side escape is a ray that crosses the outer edge of the band without
    having entered a solid voxel. That is a pore. Top and bottom are the
    open ends of the shade.
    """
    direction = np.asarray(direction_index, dtype=float)
    norm = float(np.linalg.norm(direction))
    direction = direction / norm
    shape = np.asarray(solid.shape)
    voxel = np.floor(np.asarray(origin_index, dtype=float)).astype(int)
    step = np.zeros(3, dtype=int)
    tmax = np.full(3, np.inf)
    tdelta = np.full(3, np.inf)
    for axis in range(3):
        if direction[axis] > 0.0:
            step[axis] = 1
            tmax[axis] = (voxel[axis] + 1.0 - origin_index[axis]) / direction[axis]
            tdelta[axis] = 1.0 / direction[axis]
        elif direction[axis] < 0.0:
            step[axis] = -1
            tmax[axis] = (voxel[axis] - origin_index[axis]) / direction[axis]
            tdelta[axis] = -1.0 / direction[axis]
    for _ in range(10000):
        if np.any(voxel < 0) or np.any(voxel >= shape):
            return "side", None
        # origin_index is the bulb in index space; origin_xyz is the same point in mm.
        center = origin_xyz + (voxel.astype(float) + 0.5 - origin_index) * spacing
        radius = float(np.hypot(center[0], center[1]))
        height = float(center[2])
        if height > spec.height:
            return "top", height
        if height < 0.0:
            return "bottom", height
        if solid[tuple(int(v) for v in voxel)]:
            return "hit", height
        if radius > spec.radius(height) + spec.band_half_width:
            return "side", height
        axis = int(np.argmin(tmax))
        voxel[axis] += step[axis]
        tmax[axis] += tdelta[axis]
    return "side", None


def transmission_from_bulb(solid: np.ndarray, spec: ShadeSpec, grid, n_rays: int = 2048) -> Transmission:
    """Fraction of rays from the bulb that miss the shade, by exit route.

    The bulb sits on the axis, 18% of the height up from the bottom, inside
    the open core. A ray that crosses the outer edge of the band without
    entering a solid voxel escapes through a pore. Rays that leave through
    the open top or bottom are counted separately. Pore transmission is side
    escapes divided by side escapes plus hits.
    """
    X, Y, Z = grid
    x, y, z = grid_axes((X, Y, Z))
    # Index space: voxel i occupies [i, i+1), sample coordinate x[i].
    bulb_z = 0.18 * spec.height
    origin_xyz = np.array([0.0, 0.0, bulb_z])
    spacing = np.array([x[1] - x[0], y[1] - y[0], z[1] - z[0]], dtype=float)
    origin = (origin_xyz - np.array([x[0], y[0], z[0]])) / spacing
    directions = fibonacci_directions(n_rays) / spacing
    hits = top = bottom = side = 0
    lower_hit = lower_side = upper_hit = upper_side = 0
    z_lo = 0.40 * spec.height
    z_hi = 0.70 * spec.height
    for direction in directions:
        kind, event_z = _trace_shade_ray(solid, origin, direction, spec, origin_xyz, spacing)
        if kind == "hit":
            hits += 1
        elif kind == "top":
            top += 1
        elif kind == "bottom":
            bottom += 1
        else:
            side += 1
        if kind in ("hit", "side") and event_z is not None:
            if event_z < z_lo:
                if kind == "hit":
                    lower_hit += 1
                else:
                    lower_side += 1
            elif event_z > z_hi:
                if kind == "hit":
                    upper_hit += 1
                else:
                    upper_side += 1
    total = float(n_rays)

    def _ratio(escaped: int, blocked: int) -> float:
        denom = escaped + blocked
        return (escaped / denom) if denom else 0.0

    return Transmission(
        n_rays=n_rays,
        hit_solid=hits / total,
        escape_top=top / total,
        escape_bottom=bottom / total,
        escape_side=side / total,
        pore_transmission=_ratio(side, hits),
        pore_lower=_ratio(lower_side, lower_hit),
        pore_upper=_ratio(upper_side, upper_hit),
        n_lower=lower_side + lower_hit,
        n_upper=upper_side + upper_hit,
    )


def wall_thickness_stats(solid: np.ndarray, pitch: float) -> dict:
    """Estimate wall thickness from the distance to the nearest void.

    Twice the distance transform, sampled on local maxima of that distance
    (a discrete medial axis). The 5th percentile is a robust minimum; a
    single-voxel glitch does not set it. Units are the same as ``pitch``.
    """
    if not np.any(solid):
        raise ValueError("shade solid is empty")
    dist = ndimage.distance_transform_edt(solid)
    neighborhood = ndimage.maximum_filter(dist, size=3)
    medial = solid & (dist + 1e-8 >= neighborhood) & (dist > 0.0)
    if not np.any(medial):
        medial = solid
    thickness = 2.0 * dist[medial] * float(pitch)
    return {
        "min_mm": float(np.min(thickness)),
        "p05_mm": float(np.percentile(thickness, 5)),
        "median_mm": float(np.median(thickness)),
        "max_mm": float(np.max(thickness)),
        "n_medial": int(np.count_nonzero(medial)),
    }


def overhang_fractions(mesh, build_axis: int = 2) -> dict:
    """Area fraction that violates a downward-facing overhang rule of thumb.

    The angle between a face and the horizontal build plate is
    ``arccos(|n · up|)``. A downward face (``n · up < 0``) steeper than the
    limit needs support under that rule. Upward faces are not counted.
    45° is the common FDM hobbyist rule. 30° is reported as a looser SLA-style
    cutoff. Neither number is a print trial.
    """
    normals = np.asarray(mesh.face_normals, dtype=float)
    areas = np.asarray(mesh.area_faces, dtype=float)
    total = float(areas.sum())
    if total <= 0.0:
        raise ValueError("mesh has no area")
    up = normals[:, build_axis]
    angle_from_horizontal = np.degrees(np.arccos(np.clip(np.abs(up), 0.0, 1.0)))
    downward = up < 0.0

    def failing(limit_deg: float) -> float:
        bad = downward & (angle_from_horizontal < limit_deg)
        return float(areas[bad].sum() / total)

    return {
        "fdm_45_deg_failing_area_fraction": failing(45.0),
        "sla_30_deg_failing_area_fraction": failing(30.0),
        "downward_area_fraction": float(areas[downward].sum() / total),
    }


def printability(solid: np.ndarray, mesh, spec: ShadeSpec) -> dict:
    """Min-wall and overhang checks against stated process limits."""
    walls = wall_thickness_stats(solid, spec.pitch)
    overhang = overhang_fractions(mesh)
    fdm_min = 0.8
    sla_min = 0.4
    return {
        "wall_mm": walls,
        "overhang": overhang,
        "limits_mm": {"fdm_min_wall": fdm_min, "sla_min_wall": sla_min},
        "fdm_wall_ok": walls["p05_mm"] >= fdm_min,
        "sla_wall_ok": walls["p05_mm"] >= sla_min,
        "design_thickness_bulb_mm": spec.thickness_bulb,
        "design_thickness_rim_mm": spec.thickness_rim,
    }


def _band_edges(spec: ShadeSpec, n_bands: int) -> list[tuple[float, float]]:
    z0 = spec.rim_height
    z1 = spec.height - spec.rim_height
    edges = np.linspace(z0, z1, n_bands + 1)
    return [(float(edges[i]), float(edges[i + 1])) for i in range(n_bands)]


def band_probe(solid, spec: ShadeSpec, grid, z0: float, z1: float, *, n_theta: int = 24, n_z: int = 3, band_half: float | None = None) -> float:
    """Fraction of radial rays that cross one height band of the shell.

    Each ray starts just inside the band, at that height, and travels
    horizontally outward. A pass reaches the outside of the band without
    hitting solid. This is the knob the grading loop turns: it does not
    count the open top, the open bottom, or the solid rims.
    """
    X, Y, Z = grid
    x, y, z = grid_axes((X, Y, Z))
    spacing = np.array([x[1] - x[0], y[1] - y[0], z[1] - z[0]], dtype=float)
    origin_xyz0 = np.array([x[0], y[0], z[0]])
    hits = passes = 0
    for height in np.linspace(z0, z1, n_z):
        radius = float(spec.radius(height))
        half = spec.band_half_width if band_half is None else float(band_half)
        start_r = max(spec.seat_inner + 1.0, radius - half - 0.6)
        for theta in np.linspace(0.0, 2.0 * np.pi, n_theta, endpoint=False):
            direction_xyz = np.array([np.cos(theta), np.sin(theta), 0.0])
            start = direction_xyz * start_r + np.array([0.0, 0.0, height])
            origin = (start - origin_xyz0) / spacing
            direction = direction_xyz / spacing
            kind, _event_z = _trace_shade_ray(solid, origin, direction, spec, start, spacing)
            if kind == "hit":
                hits += 1
            else:
                passes += 1
    total = hits + passes
    return (passes / total) if total else 0.0


def probe_bands(solid, spec: ShadeSpec, grid, n_bands: int = 4, *, band_halves=None, **kwargs) -> list[float]:
    edges = _band_edges(spec, n_bands)
    fractions = []
    for index, (z0, z1) in enumerate(edges):
        half = None if band_halves is None else float(band_halves[index])
        fractions.append(band_probe(solid, spec, grid, z0, z1, band_half=half, **kwargs))
    return fractions


def gyroid_band_mask(grid, spec: ShadeSpec, thickness_by_band, cell_by_band, band_halves=None) -> np.ndarray:
    """Gyroid sheet inside the band, with piecewise thickness and cell size.

    The sheet stops at the rim zones. Hardware is added separately so the
    gyroid cannot stick out past the solid rings.
    """
    X, Y, Z = grid
    edges = _band_edges(spec, len(thickness_by_band))
    thickness = np.zeros(Z.shape, dtype=float)
    cell = np.ones(Z.shape, dtype=float)
    half = np.full(Z.shape, spec.band_half_width, dtype=float)
    halves = list(band_halves) if band_halves is not None else [spec.band_half_width] * len(thickness_by_band)
    for (z0, z1), thick, size, local_half in zip(edges, thickness_by_band, cell_by_band, halves):
        mask = (Z >= z0) & (Z < z1) if z1 < spec.height - spec.rim_height - 1e-6 else (Z >= z0) & (Z <= z1)
        thickness = np.where(mask, thick, thickness)
        cell = np.where(mask, size, cell)
        half = np.where(mask, local_half, half)
    # Outside the gyroid window the phase is unused; keep the values finite.
    cell = np.where(cell > 0.0, cell, spec.cell_bulb)
    thickness = np.where(thickness > 0.0, thickness, spec.thickness_rim)
    sheet = tpms_field("gyroid", grid, cell, thickness, variant="sheet")
    radial = np.abs(np.hypot(X, Y) - spec.radius(np.clip(Z, 0.0, spec.height)))
    overlap = max(spec.pitch, 0.8)
    window = (Z >= spec.rim_height - overlap) & (Z <= spec.height - spec.rim_height + overlap)
    return (sheet <= 0.0) & window & (radial <= half)


def remove_small_features(solid: np.ndarray, pitch: float, min_feature: float, protect: np.ndarray) -> tuple[np.ndarray, int]:
    """Drop specks and thin stubs below ``min_feature`` millimetres.

    A morphological opening removes features thinner than the minimum.
    Protected voxels (rims and the seat) are painted back afterward so the
    hardware is not eaten. Components that are still smaller than a cube of
    the minimum feature, and are not attached to the protected set, are removed.
    """
    solid = np.asarray(solid, dtype=bool)
    protect = np.asarray(protect, dtype=bool)
    radius = 0.5 * float(min_feature)
    voxels = int(np.floor(radius / float(pitch)))
    opened = solid
    if voxels >= 1:
        size = 2 * voxels + 1
        axis = np.arange(size) - voxels
        xx, yy, zz = np.meshgrid(axis, axis, axis, indexing="ij")
        ball = (xx * xx + yy * yy + zz * zz) <= voxels * voxels
        opened = ndimage.binary_opening(solid, structure=ball)
    cleaned = opened | protect
    labels, count = ndimage.label(cleaned)
    if count == 0:
        return cleaned, 0
    protect_labels = set(np.unique(labels[protect])) - {0}
    min_voxels = max(8, int(round((min_feature / pitch) ** 3)))
    sizes = np.bincount(labels.ravel())
    keep = protect_labels | {i for i, size in enumerate(sizes) if i and size >= min_voxels}
    removed = int(count - len(keep))
    if not keep:
        return np.zeros(cleaned.shape, dtype=bool), removed
    return np.isin(labels, np.fromiter(keep, dtype=int)), removed


def build_finished_solid(spec: ShadeSpec, thickness_by_band, cell_by_band, grid=None, band_halves=None):
    """Gyroid shell plus solid rims and the bulb-holder seat, with specks removed."""
    if grid is None:
        grid = finished_shade_grid(spec)
    envelope = None if band_halves is None else float(np.max(band_halves))
    hardware = hardware_mask(grid, spec, envelope)
    gyroid = gyroid_band_mask(grid, spec, thickness_by_band, cell_by_band, band_halves)
    cleaned, removed = remove_small_features(gyroid | hardware, spec.pitch, spec.min_feature, hardware)
    kept, dropped = keep_largest_component(cleaned)
    return kept, grid, {"features_removed": removed, "largest_drop": dropped}


def tune_band_openness(
    spec: ShadeSpec,
    targets: list[float],
    *,
    iterations: int = 6,
    n_theta: int = 16,
    n_z: int = 2,
    grid=None,
) -> dict:
    """Adjust thickness, cell size, and band width until each probe nears its target.

    Targets increase toward the rim. Too little transmission thins the wall,
    enlarges the cell, and narrows the band. Thickness stays at or above
    0.85 mm so the stated 0.8 mm FDM wall limit is not the thing being
    optimized away. The returned history is the measured path, not a claim
    that every target was hit.
    """
    n_bands = len(targets)
    targets_arr = np.asarray(targets, dtype=float)
    thickness = np.linspace(2.0, 0.95, n_bands)
    cell = np.linspace(7.0, 16.0, n_bands)
    # A wider band blocks a radial ray; a narrower one lets it through. Thickness
    # alone did not, because a gyroid sheet still crosses most radial lines.
    half = np.linspace(min(2.15, spec.band_half_width), 0.95, n_bands)
    if grid is None:
        grid = finished_shade_grid(spec)
    history = []
    for _ in range(iterations):
        solid, _, _info = build_finished_solid(spec, thickness, cell, grid, half)
        achieved = np.array(
            probe_bands(solid, spec, grid, n_bands, band_halves=half, n_theta=n_theta, n_z=n_z)
        )
        history.append(
            {
                "thickness_mm": [float(v) for v in thickness],
                "cell_mm": [float(v) for v in cell],
                "band_half_mm": [float(v) for v in half],
                "achieved": [float(v) for v in achieved],
                "targets": [float(v) for v in targets_arr],
            }
        )
        error = achieved - targets_arr
        thickness = np.clip(thickness * np.exp(0.40 * error), 0.85, 2.4)
        cell = np.clip(cell * np.exp(-0.25 * error), 6.0, 22.0)
        half = np.clip(half * np.exp(0.50 * error), 0.80, spec.band_half_width)
    best = min(history, key=lambda row: sum(abs(a - t) for a, t in zip(row["achieved"], row["targets"])))
    return {
        "history": history,
        "thickness_mm": best["thickness_mm"],
        "cell_mm": best["cell_mm"],
        "band_half_mm": best["band_half_mm"],
        "achieved": best["achieved"],
        "targets": best["targets"],
        "mean_abs_error": sum(abs(a - t) for a, t in zip(best["achieved"], best["targets"])) / len(best["targets"]),
    }
