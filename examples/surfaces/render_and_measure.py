"""Measure TPMS volume fractions, relax a catenoid, and write the docs artifacts.

Run from the repository root:

    PYTHONPATH=. python examples/surfaces/render_and_measure.py

Writes ``docs/surfaces/measured.json``, ``docs/surfaces/README.md``,
``docs/surfaces/figures/*.png``, and ``examples/surfaces/gyroid_lampshade_sample.stl``.
Every number in the README is filled from this run.
"""

from __future__ import annotations

import json
import platform
import warnings
from pathlib import Path
from string import Template

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LightSource

from fff.surfaces import (
    CITATIONS,
    TPMS_KINDS,
    graded_cell_size,
    graded_thickness,
    implicit_inset_box,
    implicit_surface_of_revolution,
    intersect_fields,
    level_set_formula,
    make_grid,
    mesh_field,
    relative_density,
    relax_catenoid,
    sweep_cell_volume_fractions,
    tpms_field,
)

warnings.filterwarnings(
    "ignore",
    message=r"Setting the shape on a NumPy array has been deprecated",
    category=DeprecationWarning,
)

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs" / "surfaces"
FIGURES = DOCS / "figures"
STL_PATH = ROOT / "examples" / "surfaces" / "gyroid_lampshade_sample.stl"

SHEET_THICKNESS = (0.04, 0.08, 0.12, 0.16, 0.20)
SKELETAL_THICKNESS = (-0.08, -0.04, 0.0, 0.04, 0.08)
TABLE_N = 64
CONVERGENCE_N = (32, 64, 128)
CELL_SIZE = 1.0

# Sample shade: r(z) = RADIUS_BASE + RADIUS_RISE * (1 - clip(z, 0, 1)) ** RADIUS_POWER
# on z in [0, 1], held constant outside that interval so the end caps are finite.
RADIUS_BASE = 0.20
RADIUS_RISE = 0.28
RADIUS_POWER = 1.35
SAMPLE_CELL = 0.32
SAMPLE_THICKNESS = 0.04
SAMPLE_ORIGIN = (-0.70, -0.70, -0.12)
SAMPLE_SIZE = (1.40, 1.40, 1.24)
SAMPLE_SHAPE = (42, 42, 36)

DISPLAY = {
    "gyroid": "gyroid",
    "schwarz_p": "Schwarz P",
    "schwarz_d": "Schwarz D",
    "neovius": "Neovius",
    "fischer_koch_s": "Fischer–Koch S",
}
COLORS = {
    "gyroid": "#1d4e89",
    "schwarz_p": "#0f766e",
    "schwarz_d": "#b45309",
    "neovius": "#6d28d9",
    "fischer_koch_s": "#be123c",
}
LIGHT = LightSource(azdeg=315, altdeg=40)


def lamp_radius(z):
    """Shade profile used by the sample STL. See the constants above."""
    t = np.clip(np.asarray(z, dtype=float), 0.0, 1.0)
    return RADIUS_BASE + RADIUS_RISE * (1.0 - t) ** RADIUS_POWER


def _versions():
    import matplotlib as mpl
    import scipy
    import skimage
    import trimesh

    return {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "scikit_image": skimage.__version__,
        "trimesh": trimesh.__version__,
        "matplotlib": mpl.__version__,
    }


def _plain(value):
    if isinstance(value, dict):
        return {str(key): _plain(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(item) for item in value]
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def _markdown_table(sweep, thicknesses):
    header = "| surface | " + " | ".join(f"{t:.2f}" for t in thicknesses) + " |"
    rule = "| --- | " + " | ".join("---:" for _ in thicknesses) + " |"
    lines = [header, rule]
    for kind in TPMS_KINDS:
        cells = [f"{row['volume_fraction']:.4f}" for row in sweep[kind]]
        lines.append("| " + DISPLAY[kind] + " | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def _convergence_table(by_n, thicknesses):
    header = "| n | " + " | ".join(f"{t:.2f}" for t in thicknesses) + " |"
    rule = "| ---: | " + " | ".join("---:" for _ in thicknesses) + " |"
    lines = [header, rule]
    for n in CONVERGENCE_N:
        cells = [f"{value:.4f}" for value in by_n[n]]
        lines.append(f"| {n} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def _row(sweep, kind, thickness):
    for row in sweep[kind]:
        if row["thickness"] == thickness:
            return row
    raise KeyError((kind, thickness))


def _plot_mesh(ax, mesh, color, title):
    ax.plot_trisurf(
        mesh.vertices[:, 0],
        mesh.vertices[:, 1],
        mesh.vertices[:, 2],
        triangles=mesh.faces,
        color=color,
        shade=True,
        lightsource=LIGHT,
        linewidth=0.0,
        antialiased=False,
    )
    lo, hi = mesh.bounds
    center = 0.5 * (lo + hi)
    span = float(np.max(hi - lo)) * 0.55
    if span <= 0.0:
        span = 1.0
    ax.set_xlim(center[0] - span, center[0] + span)
    ax.set_ylim(center[1] - span, center[1] + span)
    ax.set_zlim(center[2] - span, center[2] + span)
    ax.set_box_aspect((1.0, 1.0, 1.0))
    try:
        ax.set_proj_type("ortho")
    except AttributeError:
        pass
    ax.view_init(elev=22, azim=-58)
    ax.set_axis_off()
    ax.set_title(title, fontsize=11, pad=2)


def _save(fig, name):
    FIGURES.mkdir(parents=True, exist_ok=True)
    path = FIGURES / name
    fig.savefig(path, dpi=140, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    return path


def _open_surface(kind, *, cell_size, thickness, shape, variant="skeletal"):
    grid = make_grid((0.0, 0.0, 0.0), 1.0, shape)
    field = tpms_field(kind, grid, cell_size, thickness, variant=variant)
    mesh, _metrics = mesh_field(field, grid)
    return mesh


def _closed_surface(kind, *, cell_size, thickness, shape, variant, thickness_field=None, cell_field=None):
    grid = make_grid((0.0, 0.0, 0.0), 1.0, shape)
    spacing = float(grid[0][1, 0, 0] - grid[0][0, 0, 0])
    if thickness_field is None:
        thickness_field = thickness
    if cell_field is None:
        cell_field = cell_size
    field = tpms_field(kind, grid, cell_field, thickness_field, variant=variant)
    closed = intersect_fields(field, implicit_inset_box(grid, 1.5 * spacing))
    mesh, metrics = mesh_field(closed, grid)
    if not metrics.is_watertight:
        raise RuntimeError(f"{kind} {variant} preview mesh is not watertight")
    return mesh


def render_figures(catenoid):
    gallery_shape = 34
    fig, axes = plt.subplots(1, 5, figsize=(15.2, 3.5), subplot_kw={"projection": "3d"})
    for ax, kind in zip(axes, TPMS_KINDS):
        mesh = _open_surface(kind, cell_size=1.0, thickness=0.0, shape=gallery_shape, variant="skeletal")
        _plot_mesh(ax, mesh, COLORS[kind], DISPLAY[kind])
    fig.suptitle("Nodal surfaces φ = 0, one unit cell (open at the cell boundary)", fontsize=12, y=0.98)
    _save(fig, "tpms_gallery.png")

    fig, axes = plt.subplots(1, 2, figsize=(8.2, 4.0), subplot_kw={"projection": "3d"})
    sheet = _closed_surface("gyroid", cell_size=1.0, thickness=0.08, shape=36, variant="sheet")
    skeletal = _closed_surface("gyroid", cell_size=1.0, thickness=0.0, shape=36, variant="skeletal")
    _plot_mesh(axes[0], sheet, COLORS["gyroid"], "Sheet, thickness 0.08")
    _plot_mesh(axes[1], skeletal, "#0f766e", "Skeletal network, offset 0")
    fig.suptitle("Same gyroid cell, two ways to turn the surface into a solid", fontsize=12)
    _save(fig, "sheet_vs_skeletal.png")

    grid = make_grid((0.0, 0.0, 0.0), 1.0, 40)
    density_z = (grid[2] - grid[2].min()) / (grid[2].max() - grid[2].min())
    graded = _closed_surface(
        "gyroid",
        cell_size=0.5,
        thickness=0.0,
        shape=40,
        variant="sheet",
        thickness_field=graded_thickness(density_z, 0.025, 0.12),
    )
    fig, ax = plt.subplots(figsize=(4.6, 4.4), subplot_kw={"projection": "3d"})
    _plot_mesh(ax, graded, COLORS["gyroid"], "Thickness graded from 0.025 to 0.12 along z")
    _save(fig, "graded_thickness.png")

    density_x = (grid[0] - grid[0].min()) / (grid[0].max() - grid[0].min())
    graded_cells = _closed_surface(
        "gyroid",
        cell_size=0.4,
        thickness=0.045,
        shape=40,
        variant="sheet",
        cell_field=graded_cell_size(density_x, 0.22, 0.55),
    )
    fig, ax = plt.subplots(figsize=(4.6, 4.4), subplot_kw={"projection": "3d"})
    _plot_mesh(ax, graded_cells, COLORS["schwarz_d"], "Cell size graded from 0.22 to 0.55 along x")
    _save(fig, "graded_cell_size.png")

    sample_mesh, _sample_metrics, _density, _spacing = build_sample()
    fig, ax = plt.subplots(figsize=(4.8, 5.2), subplot_kw={"projection": "3d"})
    _plot_mesh(ax, sample_mesh, COLORS["gyroid"], "Gyroid sheet trimmed to a shade envelope")
    _save(fig, "lampshade_trim.png")

    vertices = catenoid.relaxation.vertices
    radius = np.hypot(vertices[:, 0], vertices[:, 1])
    z = vertices[:, 2]
    exact = catenoid.a * np.cosh(z / catenoid.a)
    z_line = np.linspace(-catenoid.height, catenoid.height, 400)
    r_line = catenoid.a * np.cosh(z_line / catenoid.a)
    fig = plt.figure(figsize=(11.2, 4.0))
    ax3 = fig.add_subplot(1, 3, 1, projection="3d")
    # Build a lightweight trimesh-free plot from the raw faces.
    ax3.plot_trisurf(
        vertices[:, 0],
        vertices[:, 1],
        vertices[:, 2],
        triangles=catenoid.relaxation.faces,
        color=COLORS["gyroid"],
        shade=True,
        lightsource=LIGHT,
        linewidth=0.0,
        antialiased=False,
    )
    ax3.set_box_aspect((1.0, 1.0, 1.0))
    try:
        ax3.set_proj_type("ortho")
    except AttributeError:
        pass
    ax3.view_init(elev=18, azim=-60)
    ax3.set_axis_off()
    ax3.set_title("Relaxed mesh")

    axp = fig.add_subplot(1, 3, 2)
    axp.plot(z_line, r_line, color="black", lw=2.0, label="a cosh(z/a)", zorder=2)
    axp.scatter(z, radius, s=8, c="#1d4e89", alpha=0.65, linewidths=0, label="mesh vertices", zorder=3)
    axp.axvline(0.0, color="#d0d0d0", lw=0.6)
    axp.set_xlabel("z")
    axp.set_ylabel("radius")
    axp.set_title("Profile")
    axp.legend(frameon=False, fontsize=8)
    axp.set_xlim(-catenoid.height - 0.05, catenoid.height + 0.05)

    axe = fig.add_subplot(1, 3, 3)
    axe.axhline(0.0, color="black", lw=0.8)
    axe.scatter(z, (radius - exact) * 1e3, s=8, c="#b45309", alpha=0.7, linewidths=0)
    axe.set_xlabel("z")
    axe.set_ylabel("radius error × 10⁻³")
    axe.set_title(f"max |Δr| = {catenoid.max_abs_radius_error:.6f}")
    axe.set_xlim(-catenoid.height - 0.05, catenoid.height + 0.05)
    fig.suptitle(
        f"Cylinder relaxed to a discrete catenoid (a = {catenoid.a:g}, rings at z = ±{catenoid.height:g})",
        fontsize=12,
    )
    fig.tight_layout()
    _save(fig, "catenoid_comparison.png")
    return sample_mesh


def build_sample():
    grid = make_grid(SAMPLE_ORIGIN, SAMPLE_SIZE, SAMPLE_SHAPE)
    spacing = (
        float(grid[0][1, 0, 0] - grid[0][0, 0, 0]),
        float(grid[1][0, 1, 0] - grid[1][0, 0, 0]),
        float(grid[2][0, 0, 1] - grid[2][0, 0, 0]),
    )
    sheet = tpms_field("gyroid", grid, SAMPLE_CELL, SAMPLE_THICKNESS, variant="sheet")
    shade = implicit_surface_of_revolution(grid, lamp_radius, axial_min=0.0, axial_max=1.0)
    trimmed = intersect_fields(sheet, shade)
    shell = np.concatenate(
        [
            trimmed[0].ravel(),
            trimmed[-1].ravel(),
            trimmed[:, 0].ravel(),
            trimmed[:, -1].ravel(),
            trimmed[:, :, 0].ravel(),
            trimmed[:, :, -1].ravel(),
        ]
    )
    if np.any(shell <= 0.0):
        raise RuntimeError("sample solid touches the grid boundary; the mesh would be open")
    mesh, metrics = mesh_field(trimmed, grid)
    if not metrics.is_watertight or metrics.volume is None or metrics.volume <= 0.0:
        raise RuntimeError("sample mesh is not a closed solid with positive volume")
    density = relative_density(trimmed, shade)
    rho = np.hypot(mesh.vertices[:, 0], mesh.vertices[:, 1])
    slack = 1.5 * max(spacing)
    if np.any(rho > lamp_radius(mesh.vertices[:, 2]) + slack):
        raise RuntimeError("sample vertices leave the shade envelope")
    if np.any(mesh.vertices[:, 2] < -slack) or np.any(mesh.vertices[:, 2] > 1.0 + slack):
        raise RuntimeError("sample vertices leave the shade's z caps")
    return mesh, metrics, density, spacing


def _speck_sentence(removed: int) -> str:
    if removed <= 0:
        return "The exported mesh is a single connected solid."
    return (
        f"Marching cubes also produced {removed} closed specks smaller than "
        "1e-4 of the main volume; they were discarded before export, and the "
        "area and volume above are the remaining solid."
    )


def _area_sentence(catenoid) -> str:
    final = catenoid.relaxation.area_final
    exact = catenoid.analytic_area
    rel = catenoid.area_rel_error
    if rel < 0.0:
        return (
            f"The meshed area is {final:.6f}, below the smooth area {exact:.6f} "
            f"by a relative amount of {-rel:.6f}. Flat triangles and a polygonal "
            "boundary cut inside the smooth catenoid, so a small negative gap is expected."
        )
    return (
        f"The meshed area is {final:.6f} and the smooth area is {exact:.6f} "
        f"(signed relative difference {rel:.6f})."
    )


def render_readme(ctx) -> str:
    text = Template(
        """# TPMS and minimal surfaces

This is the geometry kernel for the lamp shade and for lattice infill in the chair and bridge. It builds triply periodic surfaces, thickens them or fills one side, grades the thickness from a density field, trims the solid to a shape such as a cylinder or a shade, and writes a triangle mesh. It also relaxes a cylinder mesh onto a catenoid and checks that mesh against the exact formula.

Nothing here is a shop measurement. Volume fractions are voxel counts. The catenoid error is the gap between a triangle mesh and the smooth formula. There is no printed part and no load test in this folder.

## The idea in plain language

A minimal surface is one that is locally as small as it can be. A soap film is the picture: it bends the same amount both ways, so the mean curvature is zero.

Some of those surfaces repeat in x, y, and z. They are called triply periodic minimal surfaces, or TPMS. One surface splits space into two interlocked labyrinths. You can use that in two ways:

* **Sheet.** Thicken the surface into a wall. This is the lamp-shade skin and a thin lattice wall.
* **Skeletal.** Fill one labyrinth and leave the other empty. This is a solid network of struts. The wall-thickness idea does not apply; the whole labyrinth is material, and a signed offset fattens or thins it.

The exact soap-film surfaces are defined with complex analysis (the Weierstrass–Enneper representation) and do not hand you a formula in x, y, z. The formulas below are the standard trigonometric stand-ins, called nodal surfaces. They have the same symmetry and almost the same shape. They are not exactly minimal.

Alan Schoen described the gyroid in 1970 in a NASA technical note. Schwarz's P and D surfaces are nineteenth-century, and the Neovius surface is from 1883. Fischer–Koch S is a later crystallographic surface. The trigonometric approximations used here are the ones collected by von Schnering and Nesper and by Wohlgemuth, Yufa, Hoffman, and Thomas. Studios such as [Nervous System](https://n-e-r-v-o-u-s.com/) (Jessica Rosenkrantz and Jesse Louis-Rosenberg) showed that periodic and cellular geometry can become lamps, jewelry, and other objects. That is a design precedent for this project, not a claim about any specific piece of theirs.

## The five surfaces

One cell has side length `cell_size`, written λ below. The phases are `X = 2πx/λ`, and the same for Y and Z. The mid-surface is φ = 0.

```
${formula_block}
```

`X = 2πx/λ`, `Y = 2πy/λ`, `Z = 2πz/λ`.

## Sheet, skeletal, and grading

For a uniform cell the code evaluates φ and its exact derivative. The implicit field `F` is negative inside the solid.

* Sheet: `F = |φ| / ||∇φ|| − thickness / 2`. `thickness` is a target wall thickness in the same units as the grid. This is a first-order (gradient) estimate, so the true geometric thickness still varies a little.
* Skeletal: `F = φ / ||∇φ|| − thickness`. `thickness = 0` is the unshifted network. A positive value moves the boundary into the old void and fattens the network. It is a signed offset, not a strut diameter. The volume fraction has to be counted; it is not assumed from the offset.

`graded_thickness(density, t_min, t_max)` maps a density in `[0, 1]` to that thickness:

```
thickness = t_min + (t_max − t_min) * clip(density, 0, 1) ** gamma
```

`gamma = 1` is linear. This is the hook for a topology-optimization density later. The function does not run a finite-element analysis. It only rescales a scalar field.

`graded_cell_size` is the same map for the period λ. On a grid, a varying λ is integrated along each axis with the trapezoid rule:

```
X(x) = 2π x0 / λ(x0) + ∫ 2π/λ(s) ds
```

from the first sample `x0` on that axis. If λ is constant this is exactly `2πx/λ`. If λ changes in all three directions at once, the phase depends on the path, so the grading should change slowly compared with one cell.

```python
from fff.surfaces import (
    graded_thickness,
    implicit_cylinder,
    intersect_fields,
    make_grid,
    mesh_field,
    tpms_field,
)

grid = make_grid((0.0, 0.0, 0.0), 1.0, 48)
density = (grid[2] - grid[2].min()) / (grid[2].max() - grid[2].min())
thickness = graded_thickness(density, 0.02, 0.10)
field = tpms_field("gyroid", grid, cell_size=0.5, thickness=thickness)
bound = implicit_cylinder(grid, radius=0.45, axial_min=0.05, axial_max=0.95)
mesh, metrics = mesh_field(intersect_fields(field, bound), grid)
mesh.export("gyroid_cylinder.stl")
```

## Meshing and trimming

`mesh_field` runs marching cubes (scikit-image's Lewiner implementation) on a uniform grid and returns a trimesh mesh. It reports surface area, whether every edge is shared by two faces (`is_watertight`), whether the winding is consistent, and the enclosed volume when the mesh is watertight. Components smaller than 1e-4 of the largest one are dropped. Those are the tiny closed specks marching cubes sometimes emits; the sample section records how many were removed from that mesh.

A TPMS that runs off the edge of the grid produces an open mesh. Intersect it with a solid that sits inside the grid and the result closes. `intersect_fields` is the pointwise maximum, which is the implicit-solid intersection: a point is inside only if it is inside both. Helpers cover a box, an inset box, a sphere, a vertical cylinder, and a vertical surface of revolution. The revolution field is the horizontal distance to a radius profile `r(z)`. The zero set is the surface of revolution; it is a true distance only where the profile is vertical.

## Relative density vs thickness

One cell, `cell_size = ${cell_size}`, sampled at voxel centers on `[0, 1)` with **n = ${n}** per axis (`${sample_count}` samples). The fraction is the number of samples with `F ≤ 0`, divided by the sample count. It is a grid count, not a physical measurement. Full precision, including the integer counts, is in [`measured.json`](measured.json). The table entries below are those fractions rounded to 4 decimal places.

Sheet thickness:

${sheet_table}

Skeletal offset:

${skeletal_table}

On this grid the gyroid sheet at thickness 0.08 has fraction ${gyroid_sheet_008}, and the unshifted gyroid skeletal network (`thickness = 0`) has fraction ${gyroid_skeletal_0}. Every sheet row increases as the thickness parameter increases, and every skeletal row increases as the offset goes from negative to positive. That is what the offset definition does; the table is the measured size of the effect, not a fitted curve. The skeletal rows are also complements: the largest value of `|fraction(t) + fraction(−t) − 1|`, or `|fraction(0) − 1/2|`, across this table is ${symmetry_gap}.

The same gyroid sheet, recounted at other resolutions (again rounded to 4 decimals):

${convergence_table}

The largest absolute difference between the n = 64 and n = 128 gyroid-sheet fractions above is ${gyroid_sheet_max_delta}. The unshifted skeletal gyroid fraction is ${skel0_32} at n = 32, ${skel0_64} at n = 64, and ${skel0_128} at n = 128.

## Does the relaxation find a minimal surface?

The catenoid is the exact minimal surface between two coaxial circles. With rings at `z = ±h` and radius `R = a cosh(h/a)`, the meridian is `r(z) = a cosh(z/a)`. Its lateral area is `2πah + πa² sinh(2h/a)`.

The demo starts from a triangle mesh of a cylinder on those rings and moves only the interior vertices. Each step solves the cotangent-Laplace equation of Pinkall and Polthier (1993) with the boundary fixed, then rebuilds the cotangent weights from the new triangles. That is a discrete area-critical relaxation: the gradient of mesh area is the cotangent operator, and the iteration drives it toward zero. It is not a physical soap film.

This run uses `a = ${catenoid_a}`, `h = ${catenoid_height}`, ring radius ${ring_radius}, `${n_theta}` angles by `${n_z}` heights, and ${iterations} iterations (the cap was ${n_iter}). The boundary vertices stay on the rings.

The largest absolute radius error `|√(x²+y²) − a cosh(z/a)|` is ${max_abs} (largest relative error ${max_rel}, RMS ${rms}). The starting cylinder's largest absolute error was ${initial_max_abs}. The area gradient on interior vertices dropped from ${residual_initial} to ${residual_final}.

${area_sentence}

The rings of the mesh are polygons inscribed in the true circles, so a nonzero gap is the discretization, not a second physical catenoid. The check is numerical.

## Sample shade mesh

`examples/surfaces/gyroid_lampshade_sample.stl` is a gyroid sheet with cell size ${sample_cell} and thickness ${sample_thickness}, trimmed to

```
r(z) = ${radius_base} + ${radius_rise} (1 − clip(z, 0, 1))^${radius_power}
```

for z between 0 and 1, and capped by planes at the ends. The grid origin is ${sample_origin}, the size is ${sample_size}, and the shape is ${sample_shape} (spacing ${sample_spacing}).

The mesh has ${n_vertices} vertices and ${n_faces} faces. Surface area ${sample_area}, enclosed volume ${sample_volume}. trimesh reports it watertight, with consistent winding. ${speck_sentence} Of the voxel centers inside the shade envelope, the wall occupies fraction ${rel_density}. For scale, thickness/cell size is ${thickness_over_cell}, near the flat-cell gyroid sheet at thickness 0.12, whose fraction on the n = ${n} grid is ${gyroid_sheet_012}. The shade fraction is the same kind of voxel count on a curved region, not a separate experiment. The file is ${stl_bytes} bytes. This is a geometric demo of the trim, not a finished lamp.

## Figures

![Five nodal surfaces, one open unit cell each](figures/tpms_gallery.png)

![Gyroid sheet beside the gyroid skeletal network](figures/sheet_vs_skeletal.png)

![Gyroid sheet with thickness increasing along z](figures/graded_thickness.png)

![Gyroid sheet with cell size increasing along x](figures/graded_cell_size.png)

![Gyroid sheet trimmed to a flared surface of revolution](figures/lampshade_trim.png)

![Relaxed catenoid mesh, radius profile, and radius error](figures/catenoid_comparison.png)

The gallery is the mid-surface `φ = 0`, cut open where it meets the cell boundary. The sheet, skeletal, graded, and shade views are closed solids. The catenoid panel is the mesh from the run above; the orange points are `(mesh radius − analytic radius)` at each vertex, in thousandths of the length unit.

## What this does not do

* The nodal surfaces are Fourier approximations. Do not describe them as exact minimal surfaces.
* Sheet thickness is a first-order gradient estimate. Where `||∇φ||` nearly vanishes the distance approximation is not meaningful; those critical points sit away from the mid-surface, and the code floors the gradient at `1e-14` so it does not divide by zero.
* Graded cell size is a slow-variation construction. A cell size that jumps inside one cell will distort the lattice.
* Voxel fractions move a little with `n`, as the gyroid recount shows. Quote the `n` with the number.
* TODO(Dresden): pass a topology-optimization density into `graded_thickness` once `fff/topopt/` is merged, then mesh chair and bridge infill with `mesh_field`.
* TODO(Dresden): coarse voxel finite-element homogenization of relative stiffness. It was not run, so this module reports geometry only.
* TODO(Dresden): the lamp shade's profile should be chosen for the lamp design. `implicit_surface_of_revolution` is the trim hook; the STL here is only a demo envelope.

## Regenerate

From the repository root, with the dependencies in `requirements-surfaces.txt`:

```
PYTHONPATH=. python examples/surfaces/render_and_measure.py
PYTHONPATH=. python -m pytest tests/surfaces
```

This environment was Python ${python_version}, NumPy ${numpy_version}, SciPy ${scipy_version}, scikit-image ${skimage_version}, trimesh ${trimesh_version}, matplotlib ${matplotlib_version}.

## Packaging

`requirements-surfaces.txt` lists the extra dependencies (`numpy`, `scipy`, `scikit-image`, `trimesh`, `matplotlib`). They still need to be merged into `pyproject.toml` with the rest of the package. `fff/__init__.py` is empty on purpose. Tests live in `tests/surfaces` and add the repository root to `sys.path` until the project is installed. pytest itself is a test tool, not one of those runtime dependencies.

## References

${citations}

* U. Pinkall and K. Polthier, Computing discrete minimal surfaces and their conjugates, Experimental Mathematics 2, 15–36, 1993.
* Nervous System, Jessica Rosenkrantz and Jesse Louis-Rosenberg, https://n-e-r-v-o-u-s.com/
"""
    )
    return text.substitute(ctx)


def main():
    versions = _versions()
    sheet = sweep_cell_volume_fractions(
        SHEET_THICKNESS, variant="sheet", cell_size=CELL_SIZE, n=TABLE_N
    )
    skeletal = sweep_cell_volume_fractions(
        SKELETAL_THICKNESS, variant="skeletal", cell_size=CELL_SIZE, n=TABLE_N
    )
    convergence = {}
    for n in CONVERGENCE_N:
        rows = sweep_cell_volume_fractions(
            SHEET_THICKNESS, kinds=("gyroid",), variant="sheet", cell_size=CELL_SIZE, n=n
        )["gyroid"]
        convergence[n] = [row["volume_fraction"] for row in rows]
    skel0 = {}
    for n in CONVERGENCE_N:
        rows = sweep_cell_volume_fractions(
            (0.0,), kinds=("gyroid",), variant="skeletal", cell_size=CELL_SIZE, n=n
        )["gyroid"]
        skel0[n] = rows[0]["volume_fraction"]
    delta = max(abs(a - b) for a, b in zip(convergence[64], convergence[128]))
    symmetry_gap = 0.0
    for rows in skeletal.values():
        by_t = {row["thickness"]: row["volume_fraction"] for row in rows}
        symmetry_gap = max(symmetry_gap, abs(by_t[0.0] - 0.5))
        for thickness in (0.04, 0.08):
            symmetry_gap = max(symmetry_gap, abs(by_t[thickness] + by_t[-thickness] - 1.0))

    print("Relaxing catenoid...")
    catenoid = relax_catenoid()
    print(
        f"  max |dr| = {catenoid.max_abs_radius_error:.6e}  "
        f"area rel = {catenoid.area_rel_error:.6e}  "
        f"iterations = {catenoid.relaxation.iterations}"
    )

    print("Rendering figures and sample mesh...")
    sample_mesh = render_figures(catenoid)
    # render_figures already built and checked the sample; rebuild metrics via export of that mesh.
    # build_sample is called inside render_figures. Call it once more for the file so the
    # exported mesh is the same construction. Two builds is cheap relative to the sweeps.
    mesh, metrics, density, spacing = build_sample()
    # The figure used one build and the file uses another. They must match.
    if len(mesh.faces) != len(sample_mesh.faces) or not np.allclose(mesh.vertices, sample_mesh.vertices):
        raise RuntimeError("sample mesh used in the figure does not match the exported mesh")
    STL_PATH.parent.mkdir(parents=True, exist_ok=True)
    mesh.export(STL_PATH)
    stl_bytes = STL_PATH.stat().st_size
    if stl_bytes > 1_500_000:
        raise RuntimeError(f"sample STL is {stl_bytes} bytes; lower SAMPLE_SHAPE")

    payload = {
        "schema": 1,
        "definitions": {
            "sheet": "F = |phi| / ||grad phi|| - thickness/2; solid where F <= 0",
            "skeletal": "F = phi / ||grad phi|| - thickness; solid where F <= 0",
            "volume_fraction": "count of voxel centers in [0, cell_size)^3 with F <= 0, divided by n**3",
            "cell_size": CELL_SIZE,
            "n": TABLE_N,
            "sampling": "voxel centers",
        },
        "versions": versions,
        "formulas": {kind: level_set_formula(kind) for kind in TPMS_KINDS},
        "sheet": sheet,
        "skeletal": skeletal,
        "convergence": {
            "gyroid_sheet": {
                "thicknesses": list(SHEET_THICKNESS),
                "by_n": {str(n): convergence[n] for n in CONVERGENCE_N},
            },
            "gyroid_skeletal_zero": {str(n): skel0[n] for n in CONVERGENCE_N},
            "gyroid_sheet_max_abs_diff_n64_n128": delta,
            "skeletal_complement_gap": symmetry_gap,
        },
        "catenoid": {
            "a": catenoid.a,
            "height": catenoid.height,
            "ring_radius": catenoid.ring_radius,
            "n_theta": catenoid.n_theta,
            "n_z": catenoid.n_z,
            "n_iter": catenoid.n_iter,
            "iterations": catenoid.relaxation.iterations,
            "converged": catenoid.relaxation.converged,
            "max_abs_radius_error": catenoid.max_abs_radius_error,
            "max_rel_radius_error": catenoid.max_rel_radius_error,
            "rms_radius_error": catenoid.rms_radius_error,
            "initial_max_abs_radius_error": catenoid.initial_max_abs_radius_error,
            "area_initial": catenoid.relaxation.area_initial,
            "area_final": catenoid.relaxation.area_final,
            "analytic_area": catenoid.analytic_area,
            "area_rel_error": catenoid.area_rel_error,
            "residual_initial": catenoid.relaxation.residual_initial,
            "residual_final": catenoid.relaxation.residual_final,
        },
        "sample_mesh": {
            "path": "examples/surfaces/gyroid_lampshade_sample.stl",
            "cell_size": SAMPLE_CELL,
            "thickness": SAMPLE_THICKNESS,
            "radius_base": RADIUS_BASE,
            "radius_rise": RADIUS_RISE,
            "radius_power": RADIUS_POWER,
            "origin": list(SAMPLE_ORIGIN),
            "size": list(SAMPLE_SIZE),
            "shape": list(SAMPLE_SHAPE),
            "spacing": list(spacing),
            "relative_density_in_shade": density,
            "stl_bytes": stl_bytes,
            **metrics.as_dict(),
        },
    }
    DOCS.mkdir(parents=True, exist_ok=True)
    (DOCS / "measured.json").write_text(json.dumps(_plain(payload), indent=2) + "\n", encoding="utf-8")

    formula_block = "\n".join(
        f"{DISPLAY[kind]:16} {level_set_formula(kind)} = 0" for kind in TPMS_KINDS
    )
    ctx = {
        "formula_block": formula_block,
        "sheet_table": _markdown_table(sheet, SHEET_THICKNESS),
        "skeletal_table": _markdown_table(skeletal, SKELETAL_THICKNESS),
        "convergence_table": _convergence_table(convergence, SHEET_THICKNESS),
        "n": str(TABLE_N),
        "cell_size": f"{CELL_SIZE:g}",
        "sample_count": str(TABLE_N**3),
        "gyroid_sheet_008": f"{_row(sheet, 'gyroid', 0.08)['volume_fraction']:.4f}",
        "gyroid_sheet_012": f"{_row(sheet, 'gyroid', 0.12)['volume_fraction']:.4f}",
        "gyroid_skeletal_0": f"{_row(skeletal, 'gyroid', 0.0)['volume_fraction']:.4f}",
        "thickness_over_cell": f"{SAMPLE_THICKNESS / SAMPLE_CELL:.3f}",
        "speck_sentence": _speck_sentence(metrics.components_removed),
        "gyroid_sheet_max_delta": f"{delta:.6f}",
        "symmetry_gap": f"{symmetry_gap:.6f}",
        "skel0_32": f"{skel0[32]:.4f}",
        "skel0_64": f"{skel0[64]:.4f}",
        "skel0_128": f"{skel0[128]:.4f}",
        "catenoid_a": f"{catenoid.a:g}",
        "catenoid_height": f"{catenoid.height:g}",
        "ring_radius": f"{catenoid.ring_radius:.6f}",
        "n_theta": str(catenoid.n_theta),
        "n_z": str(catenoid.n_z),
        "n_iter": str(catenoid.n_iter),
        "iterations": str(catenoid.relaxation.iterations),
        "max_abs": f"{catenoid.max_abs_radius_error:.6f}",
        "max_rel": f"{catenoid.max_rel_radius_error:.6f}",
        "rms": f"{catenoid.rms_radius_error:.6f}",
        "initial_max_abs": f"{catenoid.initial_max_abs_radius_error:.6f}",
        "residual_initial": f"{catenoid.relaxation.residual_initial:.3e}",
        "residual_final": f"{catenoid.relaxation.residual_final:.3e}",
        "area_sentence": _area_sentence(catenoid),
        "sample_cell": f"{SAMPLE_CELL:g}",
        "sample_thickness": f"{SAMPLE_THICKNESS:g}",
        "radius_base": f"{RADIUS_BASE:g}",
        "radius_rise": f"{RADIUS_RISE:g}",
        "radius_power": f"{RADIUS_POWER:g}",
        "sample_origin": str(SAMPLE_ORIGIN),
        "sample_size": str(SAMPLE_SIZE),
        "sample_shape": str(SAMPLE_SHAPE),
        "sample_spacing": "(" + ", ".join(f"{step:.6f}" for step in spacing) + ")",
        "n_vertices": str(metrics.n_vertices),
        "n_faces": str(metrics.n_faces),
        "sample_area": f"{metrics.surface_area:.4f}",
        "sample_volume": f"{metrics.volume:.4f}",
        "rel_density": f"{density:.4f}",
        "stl_bytes": str(stl_bytes),
        "python_version": versions["python"],
        "numpy_version": versions["numpy"],
        "scipy_version": versions["scipy"],
        "skimage_version": versions["scikit_image"],
        "trimesh_version": versions["trimesh"],
        "matplotlib_version": versions["matplotlib"],
        "citations": "\n".join(f"* {item}" for item in CITATIONS),
    }
    readme = render_readme(ctx)
    (DOCS / "README.md").write_text(readme, encoding="utf-8")
    print(f"Wrote {DOCS / 'README.md'}")
    print(f"Wrote {STL_PATH} ({stl_bytes} bytes, {metrics.n_faces} faces, watertight={metrics.is_watertight})")
    print(f"Shade relative density {density:.4f}, volume {metrics.volume:.4f}, area {metrics.surface_area:.4f}")


if __name__ == "__main__":
    main()
