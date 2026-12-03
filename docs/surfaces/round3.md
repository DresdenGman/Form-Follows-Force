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

## Directional stiffness

Coupons are 24³ voxels, one cell, target relative density 0.30. On a 16³ grid the circular-strut volume jumps by more than 0.005, so the coupons are 24³. Thickness or strut radius is bisected separately for each crystal direction, because rotating the lattice onto the voxels changes the count. The solid coupon under the same compression has Es = 0.9907. Its shear modulus is 0.2590, against 0.3846 for an isotropic continuum with E = 1 and ν = 0.3. The gap is the boundary condition, and it is left in the numbers.

Compression fixes uz on the bottom face plus three rigid-body anchors and puts a unit compressive force on the top. Shear fixes the whole bottom face and the top face's uy and uz, and puts a unit force in x on the top. These are engineering moduli of a 24 cubed coupon, not a periodic RVE. The solid coupon's shear is below E/2(1+nu); that bias is reported rather than corrected.

The Zener ratio is `A = 2(S11 − S12) / S44`. `S12` is recovered from E110. A second value uses E111 instead. If those two disagree, or if one is negative, the coupon is not behaving as one homogeneous cubic continuum at this resolution. Both values are kept.

| lattice | ρ100 | ρ110 | ρ111 | E100/Es | E110/Es | E111/Es | G | G/Gsolid | A from E110 | A from E111 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| gyroid | 0.3009 | 0.3038 | 0.2957 | 0.0450 | 0.0616 | 0.0572 | 0.0329 | 0.1270 | 1.796 | 1.472 |
| grid | 0.2969 | 0.2951 | 0.2976 | 0.1477 | 0.1152 | 0.0115 | 0.0133 | 0.0512 | 0.898 | -2.223 |

![Directional modulus](figures/anisotropy.png)

## Lamp assembly

The stand is `results/lamp_stand.npz`, shape [14, 14, 30], threshold 0.3 (992 solid elements, volume fraction 0.1687). Pitch is 160 mm / 30 = 5.3333 mm, the same scale the portfolio uses. The optimization code was not run again and was not edited. The stand mesh is watertight True and is 1110084 bytes (`examples/surfaces/lamp_stand_from_main.stl`).

The shade sits with z = 0 on the top of the stand, so the socket drops over the top puck. In that 9.0 mm overlap the stand's farthest element center is 11.31 mm from the axis and the bore is 15.5 mm, a clearance of 4.19 mm. Elements whose center falls outside the bore: 0. This is a geometric clearance on the voxel centers, not a fitted joint.

The two meshes are also written, unfused, as `examples/surfaces/lamp_assembly_two_parts.stl` (8579584 bytes, 2 bodies, watertight True). A concatenated file of two bodies is not a single printable solid. The joint is the socket.

![Assembled lamp](figures/lamp_assembly.png)

![Emissive-bulb shading](figures/lamp_glow.png)

The glow image adds a warm term on shade faces that point toward a point on the axis. It is a matplotlib shading approximation, not a path-traced render and not a photograph.

## Bridge density, mapped to a gyroid

results/bridge.npz on main at 4686d0dabf9585d4868ad6e7e9ea43a5fb272e9e (no newer bridge density had landed). The field is 80×16×24. This check averages it to 40×8×12 and maps local density through the n=64 gyroid sheet table, with one cell of 8 voxels and no sheet where the averaged density is below 0.15. A global scale on that thickness matches the voxel count of the density cut at 0.5.

Coarse solid cut: volume fraction 0.2271, E = 0.0056. Graded gyroid: volume fraction 0.2271 (872 voxels against a target of 872, thickness scale 1.931), E = 0.0103. Stiffer in this check: gyroid. Dropped disconnected fraction, gyroid 0.0241, solid 0.0115.

The load is vertical compression of the coarsened coupon, the same boundary condition as the lattice coupons. It is not the bridge's bearing-and-deck load case, and the coarsening throws away detail. A full-resolution solve of the 80×16×24 mesh was not run.

## Limitations

- Radial pass fraction is a geometric ray count on voxels. It is not illuminance.
- The loop can miss a target when the thickness and cell-size clamps, or the voxel staircase, leave no design that hits it. The table is the miss, not a rounded success.
- Overhang and wall checks use stated FDM and SLA thresholds. No part was printed.
- Directional moduli are finite coupons with the boundary conditions above. The two Zener estimates are a check on that, not a claim of a measured single crystal.
- The socket clearance is computed from element centers at the recorded pitch. It is not a tolerance stack-up.
- The bridge comparison uses the density file on main at the commit named above, averaged down by 2.

Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, scikit-image 0.26.0, trimesh 5.2.2.

