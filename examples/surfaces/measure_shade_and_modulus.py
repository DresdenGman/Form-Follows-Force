"""Graded gyroid shade and matched-density Gibson–Ashby coupons.

Run from the repository root:

    PYTHONPATH=src python examples/surfaces/measure_shade_and_modulus.py

Writes docs/surfaces/lamp_and_modulus.md, docs/surfaces/lamp_and_modulus.json,
figures, and examples/surfaces/gyroid_shade_shell.stl. Every number in the
markdown is filled from this run.
"""

from __future__ import annotations

import json
import platform
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LightSource
from scipy.sparse.linalg import spsolve

from formfollowsforce.fem3d import assemble, element_dof_map, element_stiffness, ndof
from formfollowsforce.surfaces.homogenize import (
    _node_id,
    _solid_face_nodes,
    cartesian_lattice,
    compression_modulus,
    fit_gibson_ashby,
    gyroid_sheet,
    match_parameter,
    solid_reference,
)
from formfollowsforce.surfaces.lamp import (
    ShadeSpec,
    keep_largest_component,
    overhang_fractions,
    shade_field,
    transmission_from_bulb,
    wall_thickness_stats,
)
from formfollowsforce.surfaces.mesh import mesh_field
from formfollowsforce.surfaces.tpms import tpms_field

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs" / "surfaces"
FIGURES = DOCS / "figures"
STL_PATH = ROOT / "examples" / "surfaces" / "gyroid_shade_shell.stl"
TABLE_PATH = DOCS / "measured.json"

SHADE = ShadeSpec(
    height=60.0,
    radius_bulb=20.0,
    radius_rim=40.0,
    band_half_width=2.0,
    thickness_bulb=1.6,
    thickness_rim=0.9,
    cell_bulb=8.0,
    cell_rim=15.0,
    pitch=0.7,
    margin=2.0,
)
PREVIEW = ShadeSpec(
    height=SHADE.height,
    radius_bulb=SHADE.radius_bulb,
    radius_rim=SHADE.radius_rim,
    band_half_width=SHADE.band_half_width,
    thickness_bulb=SHADE.thickness_bulb,
    thickness_rim=SHADE.thickness_rim,
    cell_bulb=SHADE.cell_bulb,
    cell_rim=SHADE.cell_rim,
    pitch=1.25,
    margin=2.0,
)

COUPON_N = 24
COUPON_CELLS = 1
TARGETS = (0.20, 0.30, 0.40)
N_RAYS = 4000
LIGHT = LightSource(azdeg=315, altdeg=35)


def _versions():
    import scipy
    import skimage
    import trimesh

    return {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "scikit_image": skimage.__version__,
        "trimesh": trimesh.__version__,
    }


def _plain(value):
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def _direct_young(n: int) -> float:
    """Direct factorization of a solid coupon, to check fem3d.solve."""
    solid = np.ones((n, n, n), dtype=bool)
    ke0 = element_stiffness(1.0, 0.3)
    edof = element_dof_map(n, n, n)
    stiffness = assemble(np.ones((n, n, n)), ke0, edof)
    nd = ndof(n, n, n)
    fixed = np.zeros(nd, dtype=bool)
    forces = np.zeros(nd)
    for ix, iy in _solid_face_nodes(solid, top=False):
        nid = _node_id(ix, iy, 0, n, n)
        fixed[3 * nid + 2] = True
    origin = _node_id(0, 0, 0, n, n)
    fixed[3 * origin] = True
    fixed[3 * origin + 1] = True
    fixed[3 * _node_id(0, n, 0, n, n)] = True
    loaded = _solid_face_nodes(solid, top=True)
    share = -1.0 / len(loaded)
    for ix, iy in loaded:
        forces[3 * _node_id(ix, iy, n, n, n) + 2] += share
    free = np.flatnonzero(~fixed)
    displacement = np.zeros(nd)
    displacement[free] = spsolve(stiffness[free][:, free], forces[free])
    compliance = float(displacement @ forces)
    return n / (n * n * compliance)


def _coupon_pair(target: float, es: float) -> dict:
    thickness, gyroid, gyroid_vf = match_parameter(
        lambda value: gyroid_sheet(COUPON_N, COUPON_CELLS, value),
        target,
        0.4,
        6.0,
    )
    radius, grid, grid_vf = match_parameter(
        lambda value: cartesian_lattice(COUPON_N, COUPON_CELLS, value),
        gyroid_vf,
        0.5,
        8.5,
    )
    gyroid_mod = compression_modulus(gyroid)
    grid_mod = compression_modulus(grid)
    return {
        "target_volume_fraction": target,
        "gyroid": {
            "thickness_voxels": thickness,
            "volume_fraction": gyroid_vf,
            "dropped_solid_fraction": gyroid_mod["dropped_solid_fraction"],
            "young": gyroid_mod["young"],
            "young_over_es": gyroid_mod["young"] / es,
            "compliance": gyroid_mod["compliance"],
        },
        "cartesian_grid": {
            "radius_voxels": radius,
            "volume_fraction": grid_vf,
            "dropped_solid_fraction": grid_mod["dropped_solid_fraction"],
            "young": grid_mod["young"],
            "young_over_es": grid_mod["young"] / es,
            "compliance": grid_mod["compliance"],
        },
        "abs_density_gap": abs(gyroid_vf - grid_vf),
        "stiffer": "gyroid" if gyroid_mod["young"] > grid_mod["young"] else "cartesian_grid",
    }


def _plot_mesh(path: Path, mesh, title: str) -> None:
    fig = plt.figure(figsize=(5.2, 6.2))
    ax = fig.add_subplot(111, projection="3d")
    ax.plot_trisurf(
        mesh.vertices[:, 0],
        mesh.vertices[:, 1],
        mesh.vertices[:, 2],
        triangles=mesh.faces,
        color="#1d4e89",
        shade=True,
        lightsource=LIGHT,
        linewidth=0.0,
        antialiased=False,
    )
    lo, hi = mesh.bounds
    center = 0.5 * (lo + hi)
    span = float(np.max(hi - lo)) * 0.55
    ax.set_xlim(center[0] - span, center[0] + span)
    ax.set_ylim(center[1] - span, center[1] + span)
    ax.set_zlim(center[2] - span, center[2] + span)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=18, azim=-58)
    ax.set_axis_off()
    ax.set_title(title)
    fig.savefig(path, dpi=140, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def _plot_transmission(path: Path, tx) -> None:
    labels = ["hit solid", "out the top", "out the bottom", "through a pore"]
    values = [tx.hit_solid, tx.escape_top, tx.escape_bottom, tx.escape_side]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.bar(labels, values, color=["#1d4e89", "#94a3b8", "#64748b", "#b45309"])
    ax.set_ylim(0, 1)
    ax.set_ylabel("fraction of rays")
    ax.set_title(f"Bulb rays, n = {tx.n_rays}")
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def _plot_gibson(path: Path, rows, fits, es: float) -> None:
    fig, ax = plt.subplots(figsize=(6.2, 4.4))
    rho_line = np.linspace(0.15, 0.5, 80)
    colors = {"gyroid": "#1d4e89", "cartesian_grid": "#b45309"}
    for name, fit in fits.items():
        ax.plot(rho_line, fit["C"] * rho_line ** fit["n"], color=colors[name], lw=1.5)
        xs = [row[name]["volume_fraction"] for row in rows]
        ys = [row[name]["young_over_es"] for row in rows]
        ax.scatter(xs, ys, color=colors[name], s=40, zorder=3, label=f"{name}  C={fit['C']:.3f}, n={fit['n']:.2f}")
    ax.set_xlabel("achieved relative density")
    ax.set_ylabel("E / Es")
    ax.set_title(f"Unit-cell compression, Es = {es:.4f} on the solid coupon")
    ax.legend(frameon=False, fontsize=8)
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def _dehomogenize(sheet_rows: list[dict]) -> dict:
    """Map a flange-beam density to gyroid thickness and compare with a solid cut."""
    n = 16
    # Flanges at the loaded ends, plus a high-density cross so the solid
    # threshold at the gyroid's volume still connects those ends.
    density = np.full((n, n, n), 0.28)
    density[:, :, :3] = 0.75
    density[:, :, -3:] = 0.75
    core = slice(n // 2 - 1, n // 2 + 1)
    density[core, :, :] = 0.95
    density[:, core, :] = 0.95
    thicknesses = np.array([row["thickness"] for row in sheet_rows])
    fractions = np.array([row["volume_fraction"] for row in sheet_rows])
    order = np.argsort(fractions)
    fractions = fractions[order]
    thicknesses = thicknesses[order]
    local = np.clip(density, float(fractions[0]), float(fractions[-1]))
    # Table thicknesses are for a cell of size 1. This coupon is one cell of size n.
    # A sheet thinner than about two voxels does not stay connected on this grid,
    # so the mapped thickness is floored. The floor is a resolution limit.
    thickness = np.maximum(np.interp(local, fractions, thicknesses) * n, 2.0)
    coord = np.arange(n) + 0.5
    grid = np.meshgrid(coord, coord, coord, indexing="ij")
    gyroid = tpms_field("gyroid", grid, float(n), thickness, variant="sheet") <= 0.0
    target_count = int(gyroid.sum())
    flat = density.ravel()
    keep = np.argsort(flat)[::-1][:target_count]
    solid = np.zeros(density.size, dtype=bool)
    solid[keep] = True
    solid = solid.reshape(density.shape)
    gyroid_mod = compression_modulus(gyroid)
    solid_mod = compression_modulus(solid)
    return {
        "n": n,
        "cells": 1,
        "note": (
            "Synthetic beam, not the bridge mesh: dense flanges, a denser cross-shaped "
            "web, and a light infill. Local gyroid thickness is the inverse of the n=64 "
            "sheet table, scaled by the cell size, then floored at 2 voxels so the sheet "
            "can span a 16 cubed grid. The solid coupon keeps the highest-density voxels "
            "until the solid count matches."
        ),
        "thickness_floor_voxels": 2.0,
        "gyroid_volume_fraction": gyroid_mod["volume_fraction"],
        "solid_volume_fraction": solid_mod["volume_fraction"],
        "gyroid_young": gyroid_mod["young"],
        "solid_young": solid_mod["young"],
        "stiffer": "gyroid" if gyroid_mod["young"] > solid_mod["young"] else "solid_threshold",
    }


def _fmt(value: float, digits: int) -> str:
    return f"{value:.{digits}f}"


def main():
    print("Solid reference and solver check...")
    reference = solid_reference(COUPON_N)
    es = reference["young"]
    check_n = 12
    cg_small = solid_reference(check_n)["young"]
    direct_small = _direct_young(check_n)
    print(f"  Es({COUPON_N}) = {es:.4f}; n={check_n} cg {cg_small:.6f} direct {direct_small:.6f}")

    print("Matched-density coupons...")
    rows = []
    for target in TARGETS:
        row = _coupon_pair(target, es)
        rows.append(row)
        print(
            f"  target {target:.2f}  gyroid vf {row['gyroid']['volume_fraction']:.4f} "
            f"E/Es {row['gyroid']['young_over_es']:.4f}  grid vf {row['cartesian_grid']['volume_fraction']:.4f} "
            f"E/Es {row['cartesian_grid']['young_over_es']:.4f}  stiffer {row['stiffer']}"
        )
    gyroid_fit = fit_gibson_ashby(
        [row["gyroid"]["volume_fraction"] for row in rows],
        [row["gyroid"]["young_over_es"] for row in rows],
    )
    grid_fit = fit_gibson_ashby(
        [row["cartesian_grid"]["volume_fraction"] for row in rows],
        [row["cartesian_grid"]["young_over_es"] for row in rows],
    )
    print(f"  gyroid C={gyroid_fit['C']:.4f} n={gyroid_fit['n']:.3f}")
    print(f"  grid   C={grid_fit['C']:.4f} n={grid_fit['n']:.3f}")

    print("Shade...")
    field, grid = shade_field(SHADE)
    raw = field <= 0.0
    solid, dropped = keep_largest_component(raw)
    field = np.array(field, copy=True)
    field[~solid] = 1.0
    tx = transmission_from_bulb(solid, SHADE, grid, n_rays=N_RAYS)
    walls = wall_thickness_stats(solid, SHADE.pitch)
    print(
        f"  pore {tx.pore_transmission:.4f} lower {tx.pore_lower:.4f} upper {tx.pore_upper:.4f} "
        f"wall p05 {walls['p05_mm']:.2f} mm"
    )
    # The voxel study uses pitch 0.7 mm. The committed STL is the same design
    # on a coarser pitch so the file stays small enough to review.
    export_spec = ShadeSpec(
        height=SHADE.height,
        radius_bulb=SHADE.radius_bulb,
        radius_rim=SHADE.radius_rim,
        band_half_width=SHADE.band_half_width,
        thickness_bulb=SHADE.thickness_bulb,
        thickness_rim=SHADE.thickness_rim,
        cell_bulb=SHADE.cell_bulb,
        cell_rim=SHADE.cell_rim,
        pitch=1.15,
        margin=SHADE.margin,
    )
    export_field, export_grid = shade_field(export_spec)
    export_solid, _export_dropped = keep_largest_component(export_field <= 0.0)
    export_field = np.array(export_field, copy=True)
    export_field[~export_solid] = 1.0
    mesh, metrics = mesh_field(export_field, export_grid)
    parts = mesh.split(only_watertight=False)
    STL_PATH.parent.mkdir(parents=True, exist_ok=True)
    mesh.export(STL_PATH)
    stl_bytes = STL_PATH.stat().st_size
    overhang = overhang_fractions(mesh)
    checks = {
        "wall_mm": walls,
        "overhang": overhang,
        "limits_mm": {"fdm_min_wall": 0.8, "sla_min_wall": 0.4},
        "fdm_wall_ok": walls["p05_mm"] >= 0.8,
        "sla_wall_ok": walls["p05_mm"] >= 0.4,
        "overhang_mesh_pitch_mm": export_spec.pitch,
        "wall_mesh_pitch_mm": SHADE.pitch,
    }
    print(f"  export faces {metrics.n_faces} stl {stl_bytes} overhang45 {overhang['fdm_45_deg_failing_area_fraction']:.3f}")
    if stl_bytes > 3_500_000:
        raise RuntimeError(f"shade STL is {stl_bytes} bytes")
    if not metrics.is_watertight or len(parts) != 1:
        raise RuntimeError("shade mesh is not one watertight piece")

    preview_field, preview_grid = shade_field(PREVIEW)
    preview_solid, _ = keep_largest_component(preview_field <= 0.0)
    preview_field = np.array(preview_field, copy=True)
    preview_field[~preview_solid] = 1.0
    preview, _preview_metrics = mesh_field(preview_field, preview_grid)

    print("De-homogenization spot check...")
    sheet_rows = json.loads(TABLE_PATH.read_text(encoding="utf-8"))["sheet"]["gyroid"]
    dehom = _dehomogenize(sheet_rows)
    print(
        f"  gyroid E {dehom['gyroid_young']:.4f} solid E {dehom['solid_young']:.4f} "
        f"stiffer {dehom['stiffer']}"
    )

    FIGURES.mkdir(parents=True, exist_ok=True)
    _plot_mesh(FIGURES / "shade_shell.png", preview, "Gyroid sheet band on a flared shade")
    _plot_transmission(FIGURES / "shade_transmission.png", tx)
    _plot_gibson(FIGURES / "gibson_ashby.png", rows, {"gyroid": gyroid_fit, "cartesian_grid": grid_fit}, es)

    payload = {
        "schema": 1,
        "versions": _versions(),
        "solver_check": {
            "n": check_n,
            "cg_young": cg_small,
            "direct_young": direct_small,
            "abs_difference": abs(cg_small - direct_small),
        },
        "coupons": {
            "n": COUPON_N,
            "cells": COUPON_CELLS,
            "nu": 0.3,
            "void_modulus": 1e-6,
            "solid_young": es,
            "rows": rows,
            "gibson_ashby": {"gyroid": gyroid_fit, "cartesian_grid": grid_fit},
        },
        "shade": {
            "height_mm": SHADE.height,
            "radius_bulb_mm": SHADE.radius_bulb,
            "radius_rim_mm": SHADE.radius_rim,
            "band_half_width_mm": SHADE.band_half_width,
            "thickness_bulb_mm": SHADE.thickness_bulb,
            "thickness_rim_mm": SHADE.thickness_rim,
            "cell_bulb_mm": SHADE.cell_bulb,
            "cell_rim_mm": SHADE.cell_rim,
            "pitch_mm": SHADE.pitch,
            "export_pitch_mm": export_spec.pitch,
            "dropped_solid_fraction": dropped,
            "transmission": tx.as_dict(),
            "printability": checks,
            "mesh": metrics.as_dict(),
            "stl_bytes": stl_bytes,
            "mesh_components": len(parts),
            "preview_pitch_mm": PREVIEW.pitch,
        },
        "dehomogenization": dehom,
    }
    # Fit objects contain lists already. young_over_es is float.
    DOCS.mkdir(parents=True, exist_ok=True)
    (DOCS / "lamp_and_modulus.json").write_text(
        json.dumps(_plain(payload), indent=2) + "\n", encoding="utf-8"
    )
    (DOCS / "lamp_and_modulus.md").write_text(_markdown(payload), encoding="utf-8")
    print(f"Wrote {DOCS / 'lamp_and_modulus.md'}")


def _markdown(data: dict) -> str:
    c = data["coupons"]
    s = data["shade"]
    tx = s["transmission"]
    wall = s["printability"]["wall_mm"]
    hang = s["printability"]["overhang"]
    gfit = c["gibson_ashby"]["gyroid"]
    cfit = c["gibson_ashby"]["cartesian_grid"]
    d = data["dehomogenization"]
    lines = [
        "# Shade shell and matched-density modulus",
        "",
        "These numbers were produced by `examples/surfaces/measure_shade_and_modulus.py`. "
        "They are voxel simulations. Nothing here was printed or photometered.",
        "",
        "## Thin gyroid shade",
        "",
        "The shade is a gyroid sheet clipped to a band around the surface of revolution",
        "",
        "```",
        f"r(z) = {s['radius_bulb_mm']:.0f} + "
        f"({s['radius_rim_mm']:.0f} - {s['radius_bulb_mm']:.0f}) (z / {s['height_mm']:.0f})^1.15",
        "```",
        "",
        f"for z from 0 to {s['height_mm']:.0f} mm. The band is ±{s['band_half_width_mm']:.1f} mm "
        "about that meridian, so the interior of the shade stays empty. Openness runs from 0 at "
        f"the bulb to 1 at the rim. Wall thickness goes from {s['thickness_bulb_mm']:.1f} mm to "
        f"{s['thickness_rim_mm']:.1f} mm, and cell size from {s['cell_bulb_mm']:.0f} mm to "
        f"{s['cell_rim_mm']:.0f} mm. Voxel pitch {s['pitch_mm']:.2f} mm.",
        "",
        f"Fragments outside the largest 6-connected component were {s['dropped_solid_fraction']:.4f} "
        "of the solid voxels on the analysis grid and were removed. "
        f"The committed STL uses pitch {s['export_pitch_mm']:.2f} mm and has "
        f"{s['mesh']['n_vertices']} vertices and {s['mesh']['n_faces']} faces, surface area "
        f"{s['mesh']['surface_area']:.1f} mm², enclosed volume {s['mesh']['volume']:.1f} mm³. "
        f"It is watertight and has {s['mesh_components']} connected piece. "
        f"The file is {s['stl_bytes']} bytes (`examples/surfaces/gyroid_shade_shell.stl`).",
        "",
        "### Light-transmission proxy",
        "",
        f"{tx['n_rays']} rays on a Fibonacci sphere, from a bulb on the axis at 18% of the height. "
        "A ray that crosses the outer edge of the band without entering a solid voxel escapes "
        "through a pore. Rays out the open top or bottom are not called transmission through the shade.",
        "",
        f"- Hit solid: {tx['hit_solid']:.4f}",
        f"- Out the top: {tx['escape_top']:.4f}",
        f"- Out the bottom: {tx['escape_bottom']:.4f}",
        f"- Through a pore (side of the band): {tx['escape_side']:.4f}",
        f"- Pore transmission, side / (side + hits): {tx['pore_transmission']:.4f}",
        f"- Same ratio in the bottom 40% of the height ({tx['n_lower']} rays): {tx['pore_lower']:.4f}",
        f"- Same ratio in the top 30% of the height ({tx['n_upper']} rays): {tx['pore_upper']:.4f}",
        "",
        "### Printability checks",
        "",
        "Wall thickness is twice the distance to the nearest void on the analysis grid "
        f"(pitch {s['pitch_mm']:.2f} mm), sampled on the discrete medial voxels. "
        "The 5th percentile is the robust minimum. Overhang fractions are measured on the "
        f"exported mesh (pitch {s['export_pitch_mm']:.2f} mm). The limits 0.8 mm (FDM) and "
        "0.4 mm (SLA) are stated process thresholds, not measurements from a printer.",
        "",
        f"- Medial thickness min / 5th percentile / median / max: "
        f"{wall['min_mm']:.2f} / {wall['p05_mm']:.2f} / {wall['median_mm']:.2f} / {wall['max_mm']:.2f} mm",
        f"- FDM 0.8 mm threshold met by the 5th percentile: {s['printability']['fdm_wall_ok']}",
        f"- SLA 0.4 mm threshold met by the 5th percentile: {s['printability']['sla_wall_ok']}",
        f"- Downward-facing area fraction: {hang['downward_area_fraction']:.4f}",
        f"- Fraction of area failing a 45° FDM overhang rule: {hang['fdm_45_deg_failing_area_fraction']:.4f}",
        f"- Fraction of area failing a 30° SLA overhang rule: {hang['sla_30_deg_failing_area_fraction']:.4f}",
        "",
        "The overhang rules count a downward face whose angle with the horizontal build plate "
        "is below the cutoff. Upward faces are not counted. A flared shade has an inner surface "
        "that faces somewhat downward, so a nonzero failing fraction is expected.",
        "",
        "![Gyroid sheet clipped to a thin flared band](figures/shade_shell.png)",
        "",
        "The picture is the same design at pitch "
        f"{s['preview_pitch_mm']:.2f} mm, so the holes read on the page. "
        f"Transmission and wall thickness use pitch {s['pitch_mm']:.2f} mm. "
        f"The STL uses pitch {s['export_pitch_mm']:.2f} mm.",
        "",
        "The upper band was not more transmissive than the lower band in this ray set "
        f"({tx['pore_upper']:.4f} versus {tx['pore_lower']:.4f}). The rim is drawn with a "
        "thinner wall and a larger cell; this proxy did not turn that into a higher escape fraction.",
        "",
        "![Ray fractions from the bulb](figures/shade_transmission.png)",
        "",
        "## Gyroid sheet versus a cubic strut grid",
        "",
        "One cell, 24 voxels on a side, unit element size. Circular struts along x, y, and z. "
        "The grid radius is bisected to the gyroid's achieved volume fraction, because a voxel "
        "strut cannot hit every density. `fem3d.solve` supplies the displacements. Solid modulus "
        f"Es under the same boundary conditions is {c['solid_young']:.4f} (input modulus 1). "
        f"On a fully solid {data['solver_check']['n']}³ coupon, that CG solve and a direct "
        f"factorization of the same matrix differ by {data['solver_check']['abs_difference']:.6e} "
        f"({data['solver_check']['cg_young']:.6f} versus {data['solver_check']['direct_young']:.6f}).",
        "",
        "| target | gyroid ρ | gyroid E/Es | grid ρ | grid E/Es | stiffer |",
        "| ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for row in c["rows"]:
        lines.append(
            "| {target:.2f} | {gv:.4f} | {ge:.4f} | {cv:.4f} | {ce:.4f} | {who} |".format(
                target=row["target_volume_fraction"],
                gv=row["gyroid"]["volume_fraction"],
                ge=row["gyroid"]["young_over_es"],
                cv=row["cartesian_grid"]["volume_fraction"],
                ce=row["cartesian_grid"]["young_over_es"],
                who=row["stiffer"],
            )
        )
    lines.extend(
        [
            "",
            f"Gibson–Ashby fit `E/Es = C ρ^n`, three points, log least squares.",
            "",
            f"- Gyroid: C = {gfit['C']:.4f}, n = {gfit['n']:.3f}, max |residual| = {gfit['max_abs_residual']:.4f}",
            f"- Grid: C = {cfit['C']:.4f}, n = {cfit['n']:.3f}, max |residual| = {cfit['max_abs_residual']:.4f}",
            "",
            "A three-point fit is not a material law. The residual is the miss at those three densities. "
            "Void elements use modulus 1e-6. Sides are free; the bottom face is fixed in z.",
            "",
            "![E/Es against achieved density, with the power-law fits](figures/gibson_ashby.png)",
            "",
            "## A first de-homogenization check",
            "",
            d["note"],
            "",
            f"On a {d['n']}³ coupon the graded gyroid has volume fraction {d['gyroid_volume_fraction']:.4f} "
            f"and effective modulus {d['gyroid_young']:.4f}. The solid threshold was filled to the same "
            f"solid count, then both coupons dropped voxels that do not connect the loaded faces. "
            f"After that filter the solid fraction is {d['solid_volume_fraction']:.4f} and its modulus "
            f"is {d['solid_young']:.4f}. Stiffer in this check: {d['stiffer']}.",
            "",
            "TODO(Dresden): run this map on the bridge or chair density field once that pipeline "
            "stops moving, and compare it with the solid optimized design on the same mesh.",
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
