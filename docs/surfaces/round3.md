# Finished shade, anisotropy, and the lamp

These numbers were produced by `examples/surfaces/measure_round3.py`. They are voxel simulations. Nothing here was printed, weighed, or photometered. The uniaxial Gibson–Ashby comparison, in which the grid was stiffer along the cube axis, is unchanged in `lamp_and_modulus.md`.

## Shade rims and a transmission target

The shade is still a gyroid sheet on the meridian

```
r(z) = 22 + (42 - 22) (z / 60)^1.15
```

The grid is sized for a band of ±2.30 mm, and each height band then gets its own half-width. Thickness and cell size alone did not open the rim: a gyroid sheet still crosses most radial lines. Narrowing the band is what lets a ray through. Solid rings, 3.2 mm tall, close the top and the bottom so the gyroid cannot end in loose stubs. The gyroid is clipped out of those rings. A socket of inner radius 15.5 mm, outer radius 21.0 mm, and depth 9.0 mm hangs below z = 0. Components smaller than a 1.2 mm cube, and not attached to the rings or the socket, are removed. The analysis grid removed 141 such pieces (largest-component drop 0.0045).

Openness is four height bands between the rings. The target is a radial pass fraction that rises toward the rim: less glare beside the bulb, more light at the rim. Each probe ray starts just inside the band and travels horizontally outward. Thickness and cell size are updated from the miss, then the best measured step is rebuilt and probed again with more rays (48 angles, 3 heights). Analysis pitch 0.75 mm. Mean absolute error on that confirmation is 0.0369.

| band | z (mm) | thickness (mm) | cell (mm) | half-width (mm) | target | achieved | error |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 3.2–16.6 | 1.88 | 7.27 | 1.99 | 0.05 | 0.0000 | -0.0500 |
| 2 | 16.6–30.0 | 1.52 | 10.51 | 1.59 | 0.14 | 0.1111 | -0.0289 |
| 3 | 30.0–43.4 | 1.19 | 13.72 | 1.21 | 0.28 | 0.2639 | -0.0161 |
| 4 | 43.4–56.8 | 0.85 | 17.48 | 0.80 | 0.40 | 0.3472 | -0.0528 |

Top-ring occupancy 1.000, bottom-ring occupancy 1.000, socket occupancy 1.000. Solid voxels above the gyroid window and outside the top ring: 0.

A separate bulb-sphere proxy, the same kind used in round 2, is reported and is not the quantity the loop controlled.

- Rays: 3000
- Hit solid: 0.6337
- Out the top: 0.1070
- Out the bottom: 0.2087
- Through a pore: 0.0507
- Pore transmission: 0.0740
- Bottom 40% (1495 rays): 0.0227
- Top 30% (181 rays): 0.2762

### Printability checks

Wall thickness is twice the distance to the nearest void on the analysis grid. Overhang is measured on the exported mesh (pitch 0.75 mm). The 0.8 mm and 0.4 mm limits are stated process thresholds, not print trials.

- Medial thickness min / 5th percentile / median / max: 1.50 / 1.50 / 1.50 / 6.18 mm
- FDM 0.8 mm threshold met by the 5th percentile: True
- SLA 0.4 mm threshold met by the 5th percentile: True
- Downward-facing area fraction: 0.4850
- Fraction of area failing a 45° FDM overhang rule: 0.1380
- Fraction of area failing a 30° SLA overhang rule: 0.1035

The STL is the analysis pitch. At 0.95 mm and coarser the thin top band fell apart and the component filter dropped the top ring, so the coarser file was not the shade.

The STL has 74017 vertices and 149390 faces, area 27757.2 mm², enclosed volume 24661.3 mm³, watertight True, 1 piece, 7469584 bytes (`examples/surfaces/gyroid_shade_finished.stl`).

![Finished shade](figures/shade_finished.png)

![Target and achieved radial transmission](figures/shade_bands.png)

## Periodic stiffness

An earlier table compressed finite coupons after rotating the lattice so that the load axis was [100], [110], or [111]. Those boundary conditions are not a periodic unit cell. The Zener ratio inferred from that E111 was negative for the grid, which cannot be a Young's modulus, so the table and its figure were removed.

One periodic cell. Six unit macro-strains, Voigt order xx, yy, zz, xy, yz, xz. Fluctuation displacement is periodic and one node is fixed against translation. C* is the volume-averaged stress. Void elements are omitted. E(n) = 1/(n_i n_j n_k n_l S_ijkl) with S = C*^{-1}. A = 2 C44/(C11-C12) from the cubic averages of C*.

The solid check is a fully solid 4³ cell, ν = 0.3, input modulus 1. The largest entrywise gap between C* and the analytic isotropic matrix is 1.332e-15. Recovered C11 = 1.346154 (analytic 1.346154), C44 = 0.384615 (analytic 0.384615), Zener ratio 1.000000, E100 = 1.000000, E110 = 1.000000, E111 = 1.000000. Smallest eigenvalue of C* is 0.3846.

Lattices are one cell of 24³ voxels. Solid modulus is 1, so the numbers below are already E/Es and the components of C*. Every directional modulus on a 48×25 spherical sample was positive. The Zener ratio uses the cubic averages C11 = (Cxx+Cyy+Czz)/3, C12 = (Cxy+Cxz+Cyz)/3, and C44 = (C_xyxy+C_yzyz+C_xzxz)/3.

| nominal ρ | lattice | achieved ρ | pair gap | E100 | E110 | E111 | sphere min | sphere max | A |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.20 | gyroid | 0.1875 | 0.0017 | 0.0629 | 0.0647 | 0.0654 | 0.0629 | 0.0654 | 1.046 |
| 0.20 | grid | 0.1858 | 0.0017 | 0.0849 | 0.0177 | 0.0140 | 0.0140 | 0.0849 | 0.125 |
| 0.30 | gyroid | 0.2940 | 0.0029 | 0.1065 | 0.1195 | 0.1246 | 0.1065 | 0.1245 | 1.199 |
| 0.30 | grid | 0.2969 | 0.0029 | 0.1507 | 0.0537 | 0.0442 | 0.0443 | 0.1507 | 0.235 |
| 0.40 | gyroid | 0.4051 | 0.0035 | 0.1713 | 0.1864 | 0.1921 | 0.1713 | 0.1920 | 1.143 |
| 0.40 | grid | 0.4086 | 0.0035 | 0.2277 | 0.1113 | 0.0951 | 0.0953 | 0.2277 | 0.353 |

C* at the pair nearest nominal density 0.30. Voigt order xx, yy, zz, xy, yz, xz.

gyroid, ρ = 0.2940, cubic deviation 5.5511e-17, asymmetry 1.8041e-16

```
    0.1494    0.0684    0.0684    0.0000   -0.0000    0.0000
    0.0684    0.1494    0.0684    0.0000    0.0000   -0.0000
    0.0684    0.0684    0.1494   -0.0000    0.0000    0.0000
    0.0000    0.0000   -0.0000    0.0486   -0.0000    0.0000
   -0.0000    0.0000    0.0000   -0.0000    0.0486   -0.0000
    0.0000   -0.0000    0.0000    0.0000   -0.0000    0.0486
```

grid, ρ = 0.2969, cubic deviation 1.9429e-16, asymmetry 1.3137e-17

```
    0.1552    0.0196    0.0196    0.0000    0.0000    0.0000
    0.0196    0.1552    0.0196    0.0000    0.0000    0.0000
    0.0196    0.0196    0.1552    0.0000    0.0000    0.0000
    0.0000    0.0000    0.0000    0.0160    0.0000    0.0000
    0.0000    0.0000    0.0000    0.0000    0.0160    0.0000
    0.0000    0.0000    0.0000    0.0000    0.0000    0.0160
```

On a 24³ cell the circular grid cannot land on 0.20 or 0.40 within 0.005. Those gyroid sheets are matched to the grid's nearest density, and the pair gaps are 0.0017 and 0.0035. At nominal 0.30 the grid is 0.0031 from 0.30. The gyroid matched to that grid is 0.0060 from 0.30, and the pair gap is 0.0029.

![E(n) on the unit sphere. Yellow is stiffer.](figures/anisotropy.png)

![Polar slice through E(n)](figures/anisotropy_polar.png)

## Lamp assembly

The stand is `results/lamp_stand.npz`, shape [14, 14, 30], threshold 0.3 (992 solid elements, volume fraction 0.1687). Pitch is 160 mm / 30 = 5.3333 mm, the same scale the portfolio uses. The optimization code was not run again and was not edited. The stand mesh is watertight True and is 1110084 bytes (`examples/surfaces/lamp_stand_from_main.stl`).

The shade sits with z = 0 on the top of the stand, so the socket drops over the top puck. In that 9.0 mm overlap the stand's farthest element center is 11.31 mm from the axis and the bore is 15.5 mm, a clearance of 4.19 mm. Elements whose center falls outside the bore: 0. This is a geometric clearance on the voxel centers, not a fitted joint.

The two meshes are also written, unfused, as `examples/surfaces/lamp_assembly_two_parts.stl` (8579584 bytes, 2 bodies, watertight True). A concatenated file of two bodies is not a single printable solid. The joint is the socket.

![Assembled lamp](figures/lamp_assembly.png)

![Emissive-bulb shading, matplotlib schematic](figures/lamp_glow_schematic.png)

*Round 4 note:* a Cycles path-traced render now exists as `figures/lamp_glow.png`; see [`round4_lamp_fit.md`](round4_lamp_fit.md#glow-render-cycles). The round-3 figure above was renamed `lamp_glow_schematic.png` and is unchanged.

Blender and Cycles are not installed in this environment, so there is no path-traced glow. The figure is a matplotlib stand-in: a warm tint on shade faces that point toward a point on the axis, on the same mid-grey backdrop as the assembly view. It is not a photograph and not a Cycles render. The stand mesh was not changed.

## Bridge density, mapped to a gyroid

results/bridge.npz on main at 4686d0dabf9585d4868ad6e7e9ea43a5fb272e9e (no newer bridge density had landed). The field is 80×16×24. This check averages it to 40×8×12 and maps local density through the n=64 gyroid sheet table, with one cell of 8 voxels and no sheet where the averaged density is below 0.15. A global scale on that thickness matches the voxel count of the density cut at 0.5.

Coarse solid cut: volume fraction 0.2271, E = 0.0056. Graded gyroid: volume fraction 0.2271 (872 voxels against a target of 872, thickness scale 1.931), E = 0.0103. Stiffer in this check: gyroid. Dropped disconnected fraction, gyroid 0.0241, solid 0.0115.

The load is vertical compression of the coarsened coupon, with the bottom face supported and the top face loaded. It is not the periodic cell used for C*, and it is not the bridge's bearing-and-deck load case. The coarsening throws away detail. A full-resolution solve of the 80×16×24 mesh was not run.

## Limitations

- Radial pass fraction is a geometric ray count on voxels. It is not illuminance.
- The loop can miss a target when the thickness and cell-size clamps, or the voxel staircase, leave no design that hits it. The table is the miss, not a rounded success.
- Overhang and wall checks use stated FDM and SLA thresholds. No part was printed.
- C* is a voxel unit cell with void elements omitted. It is not a printed-lattice test. The 0.20 and 0.40 grid densities are the nearest voxel counts, not the nominal targets.
- The socket clearance is computed from element centers at the recorded pitch. It is not a tolerance stack-up.
- The bridge comparison uses the density file on main at the commit named above, averaged down by 2.

Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, scikit-image 0.26.0, trimesh 5.2.2.

