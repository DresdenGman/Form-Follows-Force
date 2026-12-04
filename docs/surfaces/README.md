# TPMS and minimal surfaces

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
gyroid           sin(X) cos(Y) + sin(Y) cos(Z) + sin(Z) cos(X) = 0
Schwarz P        cos(X) + cos(Y) + cos(Z) = 0
Schwarz D        sin(X) sin(Y) sin(Z) + sin(X) cos(Y) cos(Z) + cos(X) sin(Y) cos(Z) + cos(X) cos(Y) sin(Z) = 0
Neovius          3 (cos(X) + cos(Y) + cos(Z)) + 4 cos(X) cos(Y) cos(Z) = 0
Fischer–Koch S   cos(2X) sin(Y) cos(Z) + cos(X) cos(2Y) sin(Z) + sin(X) cos(Y) cos(2Z) = 0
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
from formfollowsforce.surfaces import (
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

One cell, `cell_size = 1`, sampled at voxel centers on `[0, 1)` with **n = 64** per axis (`262144` samples). The fraction is the number of samples with `F ≤ 0`, divided by the sample count. It is a grid count, not a physical measurement. Full precision, including the integer counts, is in [`measured.json`](measured.json). The table entries below are those fractions rounded to 4 decimal places.

Sheet thickness:

| surface | 0.04 | 0.08 | 0.12 | 0.16 | 0.20 |
| --- | ---: | ---: | ---: | ---: | ---: |
| gyroid | 0.1206 | 0.2378 | 0.3470 | 0.4398 | 0.5233 |
| Schwarz P | 0.0922 | 0.1844 | 0.2751 | 0.3587 | 0.4364 |
| Schwarz D | 0.1467 | 0.2910 | 0.4180 | 0.5251 | 0.6079 |
| Neovius | 0.1429 | 0.2778 | 0.4066 | 0.5387 | 0.6470 |
| Fischer–Koch S | 0.2101 | 0.3954 | 0.5439 | 0.6564 | 0.7384 |

Skeletal offset:

| surface | -0.08 | -0.04 | 0.00 | 0.04 | 0.08 |
| --- | ---: | ---: | ---: | ---: | ---: |
| gyroid | 0.2801 | 0.3811 | 0.5000 | 0.6189 | 0.7199 |
| Schwarz P | 0.3206 | 0.4078 | 0.5000 | 0.5922 | 0.6794 |
| Schwarz D | 0.2374 | 0.3545 | 0.5000 | 0.6455 | 0.7626 |
| Neovius | 0.2307 | 0.3611 | 0.5000 | 0.6389 | 0.7693 |
| Fischer–Koch S | 0.1718 | 0.3023 | 0.5000 | 0.6977 | 0.8282 |

On this grid the gyroid sheet at thickness 0.08 has fraction 0.2378, and the unshifted gyroid skeletal network (`thickness = 0`) has fraction 0.5000. Every sheet row increases as the thickness parameter increases, and every skeletal row increases as the offset goes from negative to positive. That is what the offset definition does; the table is the measured size of the effect, not a fitted curve. The skeletal rows are also complements: the largest value of `|fraction(t) + fraction(−t) − 1|`, or `|fraction(0) − 1/2|`, across this table is 0.000000.

The same gyroid sheet, recounted at other resolutions (again rounded to 4 decimals):

| n | 0.04 | 0.08 | 0.12 | 0.16 | 0.20 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 0.1230 | 0.2383 | 0.3496 | 0.4287 | 0.5264 |
| 64 | 0.1206 | 0.2378 | 0.3470 | 0.4398 | 0.5233 |
| 128 | 0.1220 | 0.2401 | 0.3464 | 0.4398 | 0.5202 |

The largest absolute difference between the n = 64 and n = 128 gyroid-sheet fractions above is 0.003113. The unshifted skeletal gyroid fraction is 0.5000 at n = 32, 0.5000 at n = 64, and 0.5000 at n = 128.

## Does the relaxation find a minimal surface?

The catenoid is the exact minimal surface between two coaxial circles. With rings at `z = ±h` and radius `R = a cosh(h/a)`, the meridian is `r(z) = a cosh(z/a)`. Its lateral area is `2πah + πa² sinh(2h/a)`.

The demo starts from a triangle mesh of a cylinder on those rings and moves only the interior vertices. Each step solves the cotangent-Laplace equation of Pinkall and Polthier (1993) with the boundary fixed, then rebuilds the cotangent weights from the new triangles. That is a discrete area-critical relaxation: the gradient of mesh area is the cotangent operator, and the iteration drives it toward zero. It is not a physical soap film.

This run uses `a = 1`, `h = 0.5`, ring radius 1.127626, `48` angles by `25` heights, and 12 iterations (the cap was 12). The boundary vertices stay on the rings.

The largest absolute radius error `|√(x²+y²) − a cosh(z/a)|` is 0.000624 (largest relative error 0.000624, RMS 0.000448). The starting cylinder's largest absolute error was 0.127626. The area gradient on interior vertices dropped from 5.450e-03 to 1.639e-07.

The meshed area is 6.827993, below the smooth area 6.833596 by a relative amount of 0.000820. Flat triangles and a polygonal boundary cut inside the smooth catenoid, so a small negative gap is expected.

The rings of the mesh are polygons inscribed in the true circles, so a nonzero gap is the discretization, not a second physical catenoid. The check is numerical.

## Sample shade mesh

`examples/surfaces/gyroid_lampshade_sample.stl` is a gyroid sheet with cell size 0.32 and thickness 0.04, trimmed to

```
r(z) = 0.2 + 0.28 (1 − clip(z, 0, 1))^1.35
```

for z between 0 and 1, and capped by planes at the ends. The grid origin is (-0.7, -0.7, -0.12), the size is (1.4, 1.4, 1.24), and the shape is (42, 42, 36) (spacing (0.034146, 0.034146, 0.035429)).

The mesh has 8639 vertices and 17566 faces. Surface area 6.7576, enclosed volume 0.1086. trimesh reports it watertight, with consistent winding. Marching cubes also produced 5 closed specks smaller than 1e-4 of the main volume; they were discarded before export, and the area and volume above are the remaining solid. Of the voxel centers inside the shade envelope, the wall occupies fraction 0.3583. For scale, thickness/cell size is 0.125, near the flat-cell gyroid sheet at thickness 0.12, whose fraction on the n = 64 grid is 0.3470. The shade fraction is the same kind of voxel count on a curved region, not a separate experiment. The file is 878384 bytes. This is a geometric demo of the trim, not a finished lamp.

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
* The cube-axis gyroid-versus-grid comparison is in `lamp_and_modulus.md`. The finished shade, the directional moduli, and a coarsened mapping of `results/bridge.npz` are in `round3.md`.
* TODO(Dresden): the chair density is not mapped to a TPMS here. The chair scripts are owned by the design pipeline and are not edited in this folder.

## Regenerate

From the repository root, with the dependencies in `requirements-surfaces.txt`:

```
PYTHONPATH=src python examples/surfaces/render_and_measure.py
PYTHONPATH=src python examples/surfaces/measure_shade_and_modulus.py
PYTHONPATH=src python examples/surfaces/measure_round3.py
PYTHONPATH=src python -m pytest tests/surfaces
```

This environment was Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, scikit-image 0.26.0, trimesh 5.2.2, matplotlib 3.11.2.

## Packaging

Runtime dependencies (`numpy`, `scipy`, `scikit-image`, `trimesh`, `matplotlib`) are already in `pyproject.toml`. Import the kernel as `formfollowsforce.surfaces`. Tests live in `tests/surfaces`. pytest is the `dev` extra.

## References

* H. A. Schwarz, Gesammelte Mathematische Abhandlungen, Springer, 1890.
* E. R. Neovius, Bestimmung zweier specieller periodischer Minimalflächen, Helsingfors, 1883.
* A. H. Schoen, Infinite periodic minimal surfaces without self-intersections, NASA TN D-5541, 1970.
* H. G. von Schnering and R. Nesper, Nodal surfaces of Fourier series: fundamental invariants of structured matter, Z. Phys. B 83, 407-412, 1991.
* M. Wohlgemuth, N. Yufa, J. Hoffman, and E. L. Thomas, Triply periodic bicontinuous cubic microdomain morphologies by symmetries, Macromolecules 34, 6083-6089, 2001.

* U. Pinkall and K. Polthier, Computing discrete minimal surfaces and their conjugates, Experimental Mathematics 2, 15–36, 1993.
* Nervous System, Jessica Rosenkrantz and Jesse Louis-Rosenberg, https://n-e-r-v-o-u-s.com/

## Round 4

- [`round4_lamp_fit.md`](round4_lamp_fit.md): the finished shade seated on the 0.5-threshold binary stand, checked on the STL meshes. It replaces the round-3 element-center clearance, which used the 0.3-threshold stand. The same page has the Cycles glow render (`figures/lamp_glow.png`) that replaces the round-3 matplotlib schematic (`figures/lamp_glow_schematic.png`).
