"""Finished shade, directional moduli, and the lamp assembly.

Run from the repository root:

    PYTHONPATH=src python examples/surfaces/measure_round3.py

Writes docs/surfaces/round3.md, docs/surfaces/round3.json, figures under
docs/surfaces/figures/, and the shade and stand STLs under examples/surfaces/.
Every number in the markdown is filled from this run.
"""

from __future__ import annotations

import json
import platform
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import trimesh
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from scipy import ndimage

from formfollowsforce.surfaces.anisotropy import (
    DIRECTIONS,
    cubic_constants,
    match_oriented,
    shear_modulus,
    zener_from_e111,
)
from formfollowsforce.surfaces.grid import grid_axes, make_grid
from formfollowsforce.surfaces.homogenize import compression_modulus, solid_reference
from formfollowsforce.surfaces.lamp import (
    ShadeSpec,
    build_finished_solid,
    overhang_fractions,
    probe_bands,
    transmission_from_bulb,
    tune_band_openness,
    wall_thickness_stats,
)
from formfollowsforce.surfaces.mesh import mesh_field
from formfollowsforce.surfaces.tpms import tpms_field

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs" / "surfaces"
FIGURES = DOCS / "figures"
SHADE_STL = ROOT / "examples" / "surfaces" / "gyroid_shade_finished.stl"
STAND_STL = ROOT / "examples" / "surfaces" / "lamp_stand_from_main.stl"

SHADE = ShadeSpec(
    height=60.0,
    radius_bulb=22.0,
    radius_rim=42.0,
    band_half_width=2.30,
    pitch=0.75,
    margin=2.5,
    rim_height=3.2,
    seat_height=9.0,
    seat_inner=15.5,
    seat_outer=21.0,
    min_feature=1.2,
)
EXPORT_PITCH = 0.75
TARGETS = [0.05, 0.14, 0.28, 0.40]
COUPON_N = 24
DENSITY_TARGET = 0.30
STAND_PITCH = 160.0 / 30.0
STAND_THRESHOLD = 0.3
BRIDGE_COMMIT = "4686d0dabf9585d4868ad6e7e9ea43a5fb272e9e"

LIGHT = np.array([0.35, -0.55, 0.76], dtype=float)
LIGHT = LIGHT / np.linalg.norm(LIGHT)


def _versions() -> dict:
    import scipy
    import skimage
    import trimesh as trimesh_mod

    return {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "scikit_image": skimage.__version__,
        "trimesh": trimesh_mod.__version__,
        "matplotlib": matplotlib.__version__,
    }


def _plain(value):
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, np.ndarray):
        return _plain(value.tolist())
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.integer):
        return int(value)
    return value


def voxels_to_mesh(solid: np.ndarray, grid, *, sigma: float = 0.6):
    """March a cleaned voxel mask. Padding keeps the isosurface off the boundary."""
    padded = np.pad(np.asarray(solid, dtype=float), 1, constant_values=0.0)
    blurred = ndimage.gaussian_filter(padded, sigma=sigma)
    field = 0.5 - blurred
    x, y, z = grid_axes(grid)
    spacing = np.array([x[1] - x[0], y[1] - y[0], z[1] - z[0]], dtype=float)
    origin = np.array([x[0], y[0], z[0]]) - spacing
    size = spacing * (np.array(padded.shape) - 1)
    mesh_grid = make_grid(origin, size, padded.shape, sample="nodes")
    return mesh_field(field, mesh_grid)


def _lambert(mesh, rgb, *, glow=None) -> np.ndarray:
    ndot = np.clip(mesh.face_normals @ LIGHT, 0.0, 1.0)
    intensity = np.clip(0.34 + 0.50 * ndot, 0.0, 1.0)
    color = intensity[:, None] * np.asarray(rgb, dtype=float)
    if glow is not None:
        color = color + glow[:, None] * np.array([0.55, 0.28, 0.08])
    color = np.clip(color, 0.0, 0.92)
    alpha = np.ones((len(mesh.faces), 1))
    return np.concatenate([color, alpha], axis=1)


def _style_ax(ax, bounds) -> None:
    lo, hi = bounds
    center = 0.5 * (lo + hi)
    span = float(np.max(hi - lo)) * 0.55
    ax.set_xlim(center[0] - span, center[0] + span)
    ax.set_ylim(center[1] - span, center[1] + span)
    ax.set_zlim(center[2] - span, center[2] + span)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=16, azim=-62)
    ax.set_axis_off()
    grey = (0.56, 0.56, 0.56, 1.0)
    for pane in (ax.xaxis.pane, ax.yaxis.pane, ax.zaxis.pane):
        pane.set_facecolor(grey)
        pane.set_edgecolor(grey)


def plot_meshes(path: Path, meshes, colors, title: str, *, glows=None) -> None:
    fig = plt.figure(figsize=(6.4, 7.4), facecolor="#8f8f8f")
    ax = fig.add_subplot(111, projection="3d", facecolor="#8f8f8f")
    for mesh, rgb, glow in zip(meshes, colors, glows or [None] * len(meshes)):
        collection = Poly3DCollection(
            mesh.vertices[mesh.faces],
            facecolors=_lambert(mesh, rgb, glow=glow),
            linewidths=0.0,
            shade=False,
            antialiased=False,
        )
        ax.add_collection3d(collection)
    lows = np.vstack([mesh.bounds[0] for mesh in meshes])
    highs = np.vstack([mesh.bounds[1] for mesh in meshes])
    _style_ax(ax, (lows.min(axis=0), highs.max(axis=0)))
    ax.set_title(title, color="#1c1c1c", fontsize=11)
    fig.savefig(path, dpi=140, facecolor=fig.get_facecolor(), bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)


def _bulb_glow(mesh, bulb: np.ndarray) -> np.ndarray:
    centers = mesh.triangles_center
    toward = bulb - centers
    distance = np.linalg.norm(toward, axis=1)
    direction = toward / np.maximum(distance[:, None], 1e-9)
    facing = np.clip(-np.einsum("ij,ij->i", mesh.face_normals, direction), 0.0, 1.0)
    falloff = np.clip(1.0 - distance / 90.0, 0.0, 1.0)
    return facing * falloff


def rim_coverage(solid, spec: ShadeSpec, grid, band_half: float | None = None) -> dict:
    """How much of each solid ring is actually occupied, and whether gyroid sticks past it."""
    from formfollowsforce.surfaces.lamp import hardware_mask

    X, Y, Z = grid
    hardware = hardware_mask(grid, spec, band_half)
    top = hardware & (Z >= spec.height - spec.rim_height) & (Z <= spec.height)
    bottom = hardware & (Z >= 0.0) & (Z <= spec.rim_height)
    seat = hardware & (Z >= -spec.seat_height) & (Z <= 0.0)
    gyroid_zone = (Z > spec.rim_height) & (Z < spec.height - spec.rim_height)
    above = solid & (Z > spec.height) & ~hardware
    return {
        "top_rim_occupancy": float(solid[top].mean()) if np.any(top) else 0.0,
        "bottom_rim_occupancy": float(solid[bottom].mean()) if np.any(bottom) else 0.0,
        "seat_occupancy": float(solid[seat].mean()) if np.any(seat) else 0.0,
        "top_ring_voxels": int(np.count_nonzero(top)),
        "seat_voxels": int(np.count_nonzero(seat)),
        "gyroid_window_voxels": int(np.count_nonzero(solid & gyroid_zone)),
        "solid_above_rim_window_outside_ring": int(np.count_nonzero(above)),
    }


def stand_mesh():
    density = np.load(ROOT / "results" / "lamp_stand.npz")["xphys"]
    mask = np.asarray(density >= STAND_THRESHOLD, dtype=float)
    zoom = 3
    fine = ndimage.zoom(mask, zoom, order=1)
    pitch = STAND_PITCH / zoom
    padded = np.pad(fine, 1, constant_values=0.0)
    blurred = ndimage.gaussian_filter(padded, sigma=0.55)
    field = 0.5 - blurred
    origin = np.array([-pitch, -pitch, -pitch]) - np.array([7.0 * STAND_PITCH, 7.0 * STAND_PITCH, 0.0])
    size = pitch * (np.array(padded.shape) - 1)
    grid = make_grid(origin, size, padded.shape, sample="nodes")
    mesh, metrics = mesh_field(field, grid)
    return mesh, metrics, {
        "source": "results/lamp_stand.npz",
        "threshold": STAND_THRESHOLD,
        "pitch_mm": STAND_PITCH,
        "shape": [int(v) for v in density.shape],
        "solid_elements": int(mask.sum()),
        "volume_fraction": float(mask.mean()),
        "zoom": zoom,
    }


def interference(stand, shade_seat_inner: float, shade_seat_height: float) -> dict:
    """Stand voxels, in the socket's z range, that land inside the socket bore."""
    density = np.load(ROOT / "results" / "lamp_stand.npz")["xphys"]
    solid = density >= STAND_THRESHOLD
    nelx, nely, nelz = solid.shape
    pitch = STAND_PITCH
    # Element centers, stand xy centered on the shade axis, top at z = nelz * pitch.
    xs = (np.arange(nelx) + 0.5 - nelx / 2.0) * pitch
    ys = (np.arange(nely) + 0.5 - nely / 2.0) * pitch
    zs = (np.arange(nelz) + 0.5) * pitch
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    z_top = nelz * pitch
    in_socket = solid & (Z >= z_top - shade_seat_height) & (Z <= z_top)
    radius = np.hypot(X, Y)
    clash = in_socket & (radius > shade_seat_inner)
    return {
        "socket_overlap_mm": shade_seat_height,
        "stand_elements_in_overlap": int(np.count_nonzero(in_socket)),
        "elements_outside_bore": int(np.count_nonzero(clash)),
        "max_radius_in_overlap_mm": float(radius[in_socket].max()) if np.any(in_socket) else 0.0,
        "bore_radius_mm": shade_seat_inner,
        "clearance_mm": float(shade_seat_inner - (radius[in_socket].max() if np.any(in_socket) else 0.0)),
    }


def directional_study() -> dict:
    es = solid_reference(COUPON_N)["young"]
    solid_shear = shear_modulus(np.ones((COUPON_N, COUPON_N, COUPON_N), dtype=bool))["shear"]
    lattices = {}
    for kind in ("gyroid", "grid"):
        directions = {}
        for name, vector in DIRECTIONS.items():
            matched = match_oriented(kind, COUPON_N, DENSITY_TARGET, vector, cells=1)
            modulus = compression_modulus(matched["solid"])
            directions[name] = {
                "parameter": matched["parameter"],
                "volume_fraction": matched["volume_fraction"],
                "density_gap": matched["gap"],
                "young": modulus["young"],
                "young_over_es": modulus["young"] / es,
                "dropped_solid_fraction": modulus["dropped_solid_fraction"],
            }
            print(
                f"  {kind} [{name}] rho {matched['volume_fraction']:.4f} "
                f"gap {matched['gap']:.4f} E/Es {modulus['young'] / es:.4f}"
            )
        shear_match = match_oriented(kind, COUPON_N, DENSITY_TARGET, DIRECTIONS["100"], cells=1)
        shear = shear_modulus(shear_match["solid"])
        e100 = directions["100"]["young"]
        e110 = directions["110"]["young"]
        e111 = directions["111"]["young"]
        constants = cubic_constants(e100, e110, shear["shear"])
        lattices[kind] = {
            "directions": directions,
            "shear": shear["shear"],
            "shear_over_solid_shear": shear["shear"] / solid_shear,
            "shear_volume_fraction": shear_match["volume_fraction"],
            "zener_from_e110": constants["zener_from_e110"],
            "zener_from_e111": zener_from_e111(e100, e111, shear["shear"]),
            "S11": constants["S11"],
            "S12": constants["S12"],
            "S44": constants["S44"],
        }
        print(f"  {kind} G {shear['shear']:.4f} A110 {constants['zener_from_e110']:.3f}")
    return {
        "n": COUPON_N,
        "cells": 1,
        "target_volume_fraction": DENSITY_TARGET,
        "nu": 0.3,
        "solid_young": es,
        "solid_shear": solid_shear,
        "continuum_shear_for_nu_0.3": 1.0 / (2.0 * 1.3),
        "lattices": lattices,
        "boundary_conditions": (
            "Compression fixes uz on the bottom face plus three rigid-body anchors "
            "and puts a unit compressive force on the top. Shear fixes the whole "
            "bottom face and the top face's uy and uz, and puts a unit force in x "
            f"on the top. These are engineering moduli of a {COUPON_N} cubed coupon, not a "
            "periodic RVE. The solid coupon's shear is below E/2(1+nu); that bias "
            "is reported rather than corrected."
        ),
    }


def bridge_check() -> dict:
    """Graded gyroid on the bridge density that is on main, coarsened by 2."""
    raw = np.load(ROOT / "results" / "bridge.npz")["xphys"]
    coarse = raw.reshape(40, 2, 8, 2, 12, 2).mean(axis=(1, 3, 5))
    design = coarse >= 0.5
    table = json.loads((DOCS / "measured.json").read_text(encoding="utf-8"))["sheet"]["gyroid"]
    fractions = np.array([row["volume_fraction"] for row in table])
    thicknesses = np.array([row["thickness"] for row in table])
    order = np.argsort(fractions)
    fractions, thicknesses = fractions[order], thicknesses[order]
    period = 8.0
    local = np.clip(coarse, float(fractions[0]), float(fractions[-1]))
    base = np.where(coarse >= 0.15, np.interp(local, fractions, thicknesses) * period, 0.0)
    axes = [np.arange(n) + 0.5 for n in coarse.shape]
    grid = np.meshgrid(*axes, indexing="ij")
    target = int(design.sum())

    def at_scale(scale: float) -> np.ndarray:
        thickness = base * float(scale)
        field = tpms_field("gyroid", grid, period, np.maximum(thickness, 1e-6), variant="sheet")
        return (field <= 0.0) & (thickness > 0.0)

    low, high = 0.4, 6.0
    best = None
    for _ in range(16):
        mid = 0.5 * (low + high)
        solid = at_scale(mid)
        count = int(solid.sum())
        if best is None or abs(count - target) < abs(best[1] - target):
            best = (mid, count, solid)
        if count < target:
            low = mid
        else:
            high = mid
    scale, count, gyroid = best
    note = (
        f"results/bridge.npz on main at {BRIDGE_COMMIT} (no newer bridge density "
        "had landed). The field is 80×16×24. This check averages it to 40×8×12 and "
        "maps local density through the n=64 gyroid sheet table, with one cell of "
        "8 voxels and no sheet where the averaged density is below 0.15. A global "
        "scale on that thickness matches the voxel count of the density cut at 0.5."
    )
    try:
        gyroid_mod = compression_modulus(gyroid)
        solid_mod = compression_modulus(design)
        gyroid_young = gyroid_mod["young"]
        solid_young = solid_mod["young"]
        error = None
        stiffer = "gyroid" if gyroid_young > solid_young else "solid_threshold"
        gyroid_vf = gyroid_mod["raw_volume_fraction"]
        solid_vf = solid_mod["raw_volume_fraction"]
        dropped = {
            "gyroid": gyroid_mod["dropped_solid_fraction"],
            "solid": solid_mod["dropped_solid_fraction"],
        }
    except ValueError as exc:
        gyroid_young = solid_young = None
        stiffer = None
        gyroid_vf = float(gyroid.mean())
        solid_vf = float(design.mean())
        dropped = None
        error = str(exc)
    return {
        "source": "results/bridge.npz",
        "commit": BRIDGE_COMMIT,
        "raw_shape": [int(v) for v in raw.shape],
        "coarse_shape": [int(v) for v in coarse.shape],
        "threshold": 0.5,
        "thickness_scale": scale,
        "target_solid_voxels": target,
        "gyroid_solid_voxels": count,
        "gyroid_volume_fraction": gyroid_vf,
        "solid_volume_fraction": solid_vf,
        "gyroid_young": gyroid_young,
        "solid_young": solid_young,
        "dropped_solid_fraction": dropped,
        "stiffer": stiffer,
        "error": error,
        "note": note,
    }


def main() -> None:
    print("Tuning shade bands...")
    tuned = tune_band_openness(SHADE, TARGETS, iterations=6, n_theta=24, n_z=3)
    print("  chosen", tuned["thickness_mm"], tuned["cell_mm"], tuned["band_half_mm"], "search", tuned["achieved"])
    halves = tuned["band_half_mm"]
    solid, grid, info = build_finished_solid(SHADE, tuned["thickness_mm"], tuned["cell_mm"], band_halves=halves)
    confirmed = probe_bands(solid, SHADE, grid, len(TARGETS), band_halves=halves, n_theta=48, n_z=3)
    print("  confirmed", [round(v, 4) for v in confirmed])
    coverage = rim_coverage(solid, SHADE, grid, max(halves))
    walls = wall_thickness_stats(solid, SHADE.pitch)
    bulb = transmission_from_bulb(solid, SHADE, grid, n_rays=3000)
    print(
        f"  rims top {coverage['top_rim_occupancy']:.3f} seat {coverage['seat_occupancy']:.3f} "
        f"wall p05 {walls['p05_mm']:.2f} features {info['features_removed']}"
    )

    print("Meshing shade...")
    export = ShadeSpec(
        height=SHADE.height,
        radius_bulb=SHADE.radius_bulb,
        radius_rim=SHADE.radius_rim,
        band_half_width=SHADE.band_half_width,
        pitch=EXPORT_PITCH,
        margin=SHADE.margin,
        rim_height=SHADE.rim_height,
        seat_height=SHADE.seat_height,
        seat_inner=SHADE.seat_inner,
        seat_outer=SHADE.seat_outer,
        min_feature=SHADE.min_feature,
    )
    export_solid, export_grid, export_info = build_finished_solid(
        export, tuned["thickness_mm"], tuned["cell_mm"], band_halves=halves
    )
    shade_mesh, shade_metrics = voxels_to_mesh(export_solid, export_grid, sigma=0.55)
    SHADE_STL.parent.mkdir(parents=True, exist_ok=True)
    shade_mesh.export(SHADE_STL)
    shade_bytes = SHADE_STL.stat().st_size
    overhang = overhang_fractions(shade_mesh)
    print(f"  faces {shade_metrics.n_faces} bytes {shade_bytes} watertight {shade_metrics.is_watertight}")
    if shade_bytes > 9_000_000:
        raise RuntimeError(f"shade STL is {shade_bytes} bytes")

    print("Stand and assembly...")
    stand, stand_metrics, stand_meta = stand_mesh()
    stand.export(STAND_STL)
    placed = shade_mesh.copy()
    placed.apply_translation([0.0, 0.0, 30.0 * STAND_PITCH])
    fit = interference(stand, SHADE.seat_inner, SHADE.seat_height)
    assembly = trimesh.util.concatenate([stand, placed])
    assembly_path = ROOT / "examples" / "surfaces" / "lamp_assembly_two_parts.stl"
    assembly.export(assembly_path)
    print(f"  clearance {fit['clearance_mm']:.2f} mm clash {fit['elements_outside_bore']}")

    print("Anisotropy...")
    anisotropy = directional_study()

    print("Bridge de-homogenization...")
    bridge = bridge_check()
    print(
        "  gyroid",
        bridge["gyroid_young"],
        "solid",
        bridge["solid_young"],
        "stiffer",
        bridge["stiffer"],
        bridge["error"],
    )

    FIGURES.mkdir(parents=True, exist_ok=True)
    plot_meshes(
        FIGURES / "shade_finished.png",
        [shade_mesh],
        [(0.45, 0.55, 0.62)],
        "Shade with solid rims and a socket",
    )
    _plot_bands(FIGURES / "shade_bands.png", TARGETS, confirmed, tuned)
    _plot_anisotropy(FIGURES / "anisotropy.png", anisotropy)
    plot_meshes(
        FIGURES / "lamp_assembly.png",
        [stand, placed],
        [(0.62, 0.58, 0.52), (0.42, 0.52, 0.60)],
        "Lamp: optimized stand and gyroid shade",
    )
    bulb_point = np.array([0.0, 0.0, 30.0 * STAND_PITCH + 0.22 * SHADE.height])
    plot_meshes(
        FIGURES / "lamp_glow.png",
        [stand, placed],
        [(0.55, 0.50, 0.46), (0.50, 0.55, 0.60)],
        "Shading stand-in for an emissive bulb",
        glows=[None, _bulb_glow(placed, bulb_point)],
    )

    bands = []
    for index, (target, achieved) in enumerate(zip(TARGETS, confirmed)):
        bands.append(
            {
                "band": index + 1,
                "z_mm": _edges(index),
                "thickness_mm": tuned["thickness_mm"][index],
                "cell_mm": tuned["cell_mm"][index],
                "band_half_mm": halves[index],
                "target": target,
                "achieved": achieved,
                "error": achieved - target,
            }
        )
    payload = {
        "schema": 1,
        "versions": _versions(),
        "bridge_density_commit": BRIDGE_COMMIT,
        "shade": {
            "height_mm": SHADE.height,
            "radius_bulb_mm": SHADE.radius_bulb,
            "radius_rim_mm": SHADE.radius_rim,
            "band_half_width_mm": SHADE.band_half_width,
            "pitch_mm": SHADE.pitch,
            "export_pitch_mm": EXPORT_PITCH,
            "rim_height_mm": SHADE.rim_height,
            "seat_height_mm": SHADE.seat_height,
            "seat_inner_mm": SHADE.seat_inner,
            "seat_outer_mm": SHADE.seat_outer,
            "min_feature_mm": SHADE.min_feature,
            "targets": TARGETS,
            "search": tuned,
            "bands": bands,
            "mean_abs_error": float(np.mean([abs(row["error"]) for row in bands])),
            "features_removed": info["features_removed"],
            "largest_drop": info["largest_drop"],
            "export_features_removed": export_info["features_removed"],
            "coverage": coverage,
            "bulb_rays": bulb.as_dict(),
            "wall_mm": walls,
            "overhang": overhang,
            "fdm_wall_ok": walls["p05_mm"] >= 0.8,
            "sla_wall_ok": walls["p05_mm"] >= 0.4,
            "mesh": shade_metrics.as_dict(),
            "stl_bytes": shade_bytes,
            "mesh_components": len(shade_mesh.split(only_watertight=False)),
        },
        "stand": stand_meta | {
            "mesh": stand_metrics.as_dict(),
            "stl_bytes": STAND_STL.stat().st_size,
            "fit": fit,
            "assembly_stl": "examples/surfaces/lamp_assembly_two_parts.stl",
            "assembly_bytes": assembly_path.stat().st_size,
            "assembly_watertight": bool(assembly.is_watertight),
            "assembly_bodies": len(assembly.split(only_watertight=False)),
        },
        "anisotropy": anisotropy,
        "bridge": bridge,
    }
    DOCS.mkdir(parents=True, exist_ok=True)
    (DOCS / "round3.json").write_text(json.dumps(_plain(payload), indent=2) + "\n", encoding="utf-8")
    (DOCS / "round3.md").write_text(_markdown(payload), encoding="utf-8")
    print(f"Wrote {DOCS / 'round3.md'}")


def _edges(index: int) -> list[float]:
    z0 = SHADE.rim_height
    z1 = SHADE.height - SHADE.rim_height
    edges = np.linspace(z0, z1, len(TARGETS) + 1)
    return [float(edges[index]), float(edges[index + 1])]


def _plot_bands(path, targets, achieved, tuned) -> None:
    fig, ax = plt.subplots(figsize=(6.6, 3.8), facecolor="#f4f4f4")
    ax.set_facecolor("#f4f4f4")
    x = np.arange(len(targets))
    ax.plot(x, targets, color="#1c1c1c", marker="o", lw=1.4, label="target")
    ax.plot(x, achieved, color="#1d4e89", marker="s", lw=1.4, label="achieved")
    ax.set_xticks(x, [f"band {i + 1}" for i in x])
    ax.set_ylim(0, 1)
    ax.set_ylabel("radial pass fraction")
    ax.set_title("Height bands, bulb end to rim")
    ax.legend(frameon=False)
    fig.savefig(path, dpi=140, facecolor=fig.get_facecolor(), bbox_inches="tight")
    plt.close(fig)


def _plot_anisotropy(path, data) -> None:
    fig, ax = plt.subplots(figsize=(6.6, 4.2), facecolor="#f4f4f4")
    ax.set_facecolor("#f4f4f4")
    labels = ["[100]", "[110]", "[111]"]
    x = np.arange(3)
    width = 0.36
    for offset, name, color in ((-width / 2, "gyroid", "#1d4e89"), (width / 2, "grid", "#b45309")):
        values = [data["lattices"][name]["directions"][key]["young_over_es"] for key in ("100", "110", "111")]
        ax.bar(x + offset, values, width=width, color=color, label=name)
    ax.set_xticks(x, labels)
    ax.set_ylabel("E / Es")
    ax.set_title(f"Directional modulus at ρ ≈ {data['target_volume_fraction']:.2f}")
    ax.legend(frameon=False)
    fig.savefig(path, dpi=140, facecolor=fig.get_facecolor(), bbox_inches="tight")
    plt.close(fig)


def _markdown(data: dict) -> str:
    s = data["shade"]
    stand = data["stand"]
    a = data["anisotropy"]
    b = data["bridge"]
    wall = s["wall_mm"]
    hang = s["overhang"]
    lines = [
        "# Finished shade, anisotropy, and the lamp",
        "",
        "These numbers were produced by `examples/surfaces/measure_round3.py`. "
        "They are voxel simulations. Nothing here was printed, weighed, or photometered. "
        "The uniaxial Gibson–Ashby comparison, in which the grid was stiffer along the cube axis, "
        "is unchanged in `lamp_and_modulus.md`.",
        "",
        "## Shade rims and a transmission target",
        "",
        "The shade is still a gyroid sheet on the meridian",
        "",
        "```",
        f"r(z) = {s['radius_bulb_mm']:.0f} + "
        f"({s['radius_rim_mm']:.0f} - {s['radius_bulb_mm']:.0f}) (z / {s['height_mm']:.0f})^1.15",
        "```",
        "",
        f"The grid is sized for a band of ±{s['band_half_width_mm']:.2f} mm, and each height band "
        "then gets its own half-width. Thickness and cell size alone did not open the rim: a gyroid "
        "sheet still crosses most radial lines. Narrowing the band is what lets a ray through. "
        "Solid rings, "
        f"{s['rim_height_mm']:.1f} mm tall, close the top and the bottom so the gyroid cannot end "
        "in loose stubs. The gyroid is clipped out of those rings. A socket of inner radius "
        f"{s['seat_inner_mm']:.1f} mm, outer radius {s['seat_outer_mm']:.1f} mm, and depth "
        f"{s['seat_height_mm']:.1f} mm hangs below z = 0. Components smaller than a "
        f"{s['min_feature_mm']:.1f} mm cube, and not attached to the rings or the socket, are removed. "
        f"The analysis grid removed {s['features_removed']} such pieces "
        f"(largest-component drop {s['largest_drop']:.4f}).",
        "",
        "Openness is four height bands between the rings. The target is a radial pass fraction "
        "that rises toward the rim: less glare beside the bulb, more light at the rim. "
        "Each probe ray starts just inside the band and travels horizontally outward. "
        "Thickness and cell size are updated from the miss, then the best measured step is rebuilt "
        f"and probed again with more rays (48 angles, 3 heights). Analysis pitch {s['pitch_mm']:.2f} mm. "
        f"Mean absolute error on that confirmation is {s['mean_abs_error']:.4f}.",
        "",
        "| band | z (mm) | thickness (mm) | cell (mm) | half-width (mm) | target | achieved | error |",
        "| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in s["bands"]:
        z0, z1 = row["z_mm"]
        lines.append(
            f"| {row['band']} | {z0:.1f}–{z1:.1f} | {row['thickness_mm']:.2f} | "
            f"{row['cell_mm']:.2f} | {row['band_half_mm']:.2f} | {row['target']:.2f} | "
            f"{row['achieved']:.4f} | {row['error']:+.4f} |"
        )
    tx = s["bulb_rays"]
    cov = s["coverage"]
    lines.extend(
        [
            "",
            f"Top-ring occupancy {cov['top_rim_occupancy']:.3f}, bottom-ring occupancy "
            f"{cov['bottom_rim_occupancy']:.3f}, socket occupancy {cov['seat_occupancy']:.3f}. "
            f"Solid voxels above the gyroid window and outside the top ring: "
            f"{cov['solid_above_rim_window_outside_ring']}.",
            "",
            "A separate bulb-sphere proxy, the same kind used in round 2, is reported and is not "
            "the quantity the loop controlled.",
            "",
            f"- Rays: {tx['n_rays']}",
            f"- Hit solid: {tx['hit_solid']:.4f}",
            f"- Out the top: {tx['escape_top']:.4f}",
            f"- Out the bottom: {tx['escape_bottom']:.4f}",
            f"- Through a pore: {tx['escape_side']:.4f}",
            f"- Pore transmission: {tx['pore_transmission']:.4f}",
            f"- Bottom 40% ({tx['n_lower']} rays): {tx['pore_lower']:.4f}",
            f"- Top 30% ({tx['n_upper']} rays): {tx['pore_upper']:.4f}",
            "",
            "### Printability checks",
            "",
            "Wall thickness is twice the distance to the nearest void on the analysis grid. "
            f"Overhang is measured on the exported mesh (pitch {s['export_pitch_mm']:.2f} mm). "
            "The 0.8 mm and 0.4 mm limits are stated process thresholds, not print trials.",
            "",
            f"- Medial thickness min / 5th percentile / median / max: "
            f"{wall['min_mm']:.2f} / {wall['p05_mm']:.2f} / {wall['median_mm']:.2f} / {wall['max_mm']:.2f} mm",
            f"- FDM 0.8 mm threshold met by the 5th percentile: {s['fdm_wall_ok']}",
            f"- SLA 0.4 mm threshold met by the 5th percentile: {s['sla_wall_ok']}",
            f"- Downward-facing area fraction: {hang['downward_area_fraction']:.4f}",
            f"- Fraction of area failing a 45° FDM overhang rule: {hang['fdm_45_deg_failing_area_fraction']:.4f}",
            f"- Fraction of area failing a 30° SLA overhang rule: {hang['sla_30_deg_failing_area_fraction']:.4f}",
            "",
            "The STL is the analysis pitch. At 0.95 mm and coarser the thin top band fell apart and "
            "the component filter dropped the top ring, so the coarser file was not the shade.",
            "",
            f"The STL has {s['mesh']['n_vertices']} vertices and {s['mesh']['n_faces']} faces, "
            f"area {s['mesh']['surface_area']:.1f} mm², enclosed volume {s['mesh']['volume']:.1f} mm³, "
            f"watertight {s['mesh']['is_watertight']}, {s['mesh_components']} piece, "
            f"{s['stl_bytes']} bytes (`examples/surfaces/gyroid_shade_finished.stl`).",
            "",
            "![Finished shade](figures/shade_finished.png)",
            "",
            "![Target and achieved radial transmission](figures/shade_bands.png)",
            "",
            "## Directional stiffness",
            "",
            f"Coupons are {a['n']}³ voxels, one cell, target relative density "
            f"{a['target_volume_fraction']:.2f}. On a 16³ grid the circular-strut volume jumps by more "
            "than 0.005, so the coupons are 24³. Thickness or strut radius is bisected separately "
            "for each crystal direction, because rotating the lattice onto the voxels changes the count. "
            f"The solid coupon under the same compression has Es = {a['solid_young']:.4f}. "
            f"Its shear modulus is {a['solid_shear']:.4f}, against {a['continuum_shear_for_nu_0.3']:.4f} "
            "for an isotropic continuum with E = 1 and ν = 0.3. The gap is the boundary condition, "
            "and it is left in the numbers.",
            "",
            a["boundary_conditions"],
            "",
            "The Zener ratio is `A = 2(S11 − S12) / S44`. `S12` is recovered from E110. "
            "A second value uses E111 instead. If those two disagree, or if one is negative, the coupon "
            "is not behaving as one homogeneous cubic continuum at this resolution. Both values are kept.",
            "",
            "| lattice | ρ100 | ρ110 | ρ111 | E100/Es | E110/Es | E111/Es | G | G/Gsolid | A from E110 | A from E111 |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for name in ("gyroid", "grid"):
        lat = a["lattices"][name]
        d100 = lat["directions"]["100"]
        d110 = lat["directions"]["110"]
        d111 = lat["directions"]["111"]
        lines.append(
            f"| {name} | {d100['volume_fraction']:.4f} | {d110['volume_fraction']:.4f} | "
            f"{d111['volume_fraction']:.4f} | {d100['young_over_es']:.4f} | {d110['young_over_es']:.4f} | "
            f"{d111['young_over_es']:.4f} | {lat['shear']:.4f} | {lat['shear_over_solid_shear']:.4f} | "
            f"{lat['zener_from_e110']:.3f} | {lat['zener_from_e111']:.3f} |"
        )
    lines.extend(
        [
            "",
            "![Directional modulus](figures/anisotropy.png)",
            "",
            "## Lamp assembly",
            "",
            f"The stand is `results/lamp_stand.npz`, shape {stand['shape']}, threshold "
            f"{stand['threshold']} ({stand['solid_elements']} solid elements, volume fraction "
            f"{stand['volume_fraction']:.4f}). Pitch is 160 mm / 30 = {stand['pitch_mm']:.4f} mm, "
            "the same scale the portfolio uses. The optimization code was not run again and was not edited. "
            f"The stand mesh is watertight {stand['mesh']['is_watertight']} and is "
            f"{stand['stl_bytes']} bytes (`examples/surfaces/lamp_stand_from_main.stl`).",
            "",
            "The shade sits with z = 0 on the top of the stand, so the socket drops over the top puck. "
            f"In that {stand['fit']['socket_overlap_mm']:.1f} mm overlap the stand's farthest element "
            f"center is {stand['fit']['max_radius_in_overlap_mm']:.2f} mm from the axis and the bore is "
            f"{stand['fit']['bore_radius_mm']:.1f} mm, a clearance of {stand['fit']['clearance_mm']:.2f} mm. "
            f"Elements whose center falls outside the bore: {stand['fit']['elements_outside_bore']}. "
            "This is a geometric clearance on the voxel centers, not a fitted joint.",
            "",
            f"The two meshes are also written, unfused, as `examples/surfaces/lamp_assembly_two_parts.stl` "
            f"({stand['assembly_bytes']} bytes, {stand['assembly_bodies']} bodies, "
            f"watertight {stand['assembly_watertight']}). A concatenated file of two bodies is not a "
            "single printable solid. The joint is the socket.",
            "",
            "![Assembled lamp](figures/lamp_assembly.png)",
            "",
            "![Emissive-bulb shading](figures/lamp_glow.png)",
            "",
            "The glow image adds a warm term on shade faces that point toward a point on the axis. "
            "It is a matplotlib shading approximation, not a path-traced render and not a photograph.",
            "",
            "## Bridge density, mapped to a gyroid",
            "",
            b["note"],
            "",
        ]
    )
    if b["error"]:
        lines.append(f"The voxel solve did not finish: {b['error']}")
    else:
        lines.append(
            f"Coarse solid cut: volume fraction {b['solid_volume_fraction']:.4f}, "
            f"E = {b['solid_young']:.4f}. Graded gyroid: volume fraction {b['gyroid_volume_fraction']:.4f} "
            f"({b['gyroid_solid_voxels']} voxels against a target of {b['target_solid_voxels']}, "
            f"thickness scale {b['thickness_scale']:.3f}), E = {b['gyroid_young']:.4f}. "
            f"Stiffer in this check: {b['stiffer']}. "
            f"Dropped disconnected fraction, gyroid {b['dropped_solid_fraction']['gyroid']:.4f}, "
            f"solid {b['dropped_solid_fraction']['solid']:.4f}."
        )
    lines.extend(
        [
            "",
            "The load is vertical compression of the coarsened coupon, the same boundary condition "
            "as the lattice coupons. It is not the bridge's bearing-and-deck load case, and the "
            "coarsening throws away detail. A full-resolution solve of the 80×16×24 mesh was not run.",
            "",
            "## Limitations",
            "",
            "- Radial pass fraction is a geometric ray count on voxels. It is not illuminance.",
            "- The loop can miss a target when the thickness and cell-size clamps, or the voxel staircase, "
            "leave no design that hits it. The table is the miss, not a rounded success.",
            "- Overhang and wall checks use stated FDM and SLA thresholds. No part was printed.",
            "- Directional moduli are finite coupons with the boundary conditions above. The two Zener "
            "estimates are a check on that, not a claim of a measured single crystal.",
            "- The socket clearance is computed from element centers at the recorded pitch. It is not a tolerance stack-up.",
            "- The bridge comparison uses the density file on main at the commit named above, averaged down by 2.",
            "",
            f"Python {data['versions']['python']}, NumPy {data['versions']['numpy']}, "
            f"SciPy {data['versions']['scipy']}, scikit-image {data['versions']['scikit_image']}, "
            f"trimesh {data['versions']['trimesh']}.",
            "",
        ]
    )
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    main()
