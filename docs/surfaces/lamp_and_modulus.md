# Shade shell and matched-density modulus

These numbers were produced by `examples/surfaces/measure_shade_and_modulus.py`. They are voxel simulations. Nothing here was printed or photometered.

## Thin gyroid shade

The shade is a gyroid sheet clipped to a band around the surface of revolution

```
r(z) = 20 + (40 - 20) (z / 60)^1.15
```

for z from 0 to 60 mm. The band is ±2.0 mm about that meridian, so the interior of the shade stays empty. Openness runs from 0 at the bulb to 1 at the rim. Wall thickness goes from 1.6 mm to 0.9 mm, and cell size from 8 mm to 15 mm. Voxel pitch 0.70 mm.

Fragments outside the largest 6-connected component were 0.0070 of the solid voxels on the analysis grid and were removed. The committed STL uses pitch 1.15 mm and has 24512 vertices and 51812 faces, surface area 18564.8 mm², enclosed volume 4638.1 mm³. It is watertight and has 1 connected piece. The file is 2590684 bytes (`examples/surfaces/gyroid_shade_shell.stl`).

### Light-transmission proxy

4000 rays on a Fibonacci sphere, from a bulb on the axis at 18% of the height. A ray that crosses the outer edge of the band without entering a solid voxel escapes through a pore. Rays out the open top or bottom are not called transmission through the shade.

- Hit solid: 0.5760
- Out the top: 0.1098
- Out the bottom: 0.2535
- Through a pore (side of the band): 0.0607
- Pore transmission, side / (side + hits): 0.0954
- Same ratio in the bottom 40% of the height (1884 rays): 0.0870
- Same ratio in the top 30% of the height (170 rays): 0.0765

### Printability checks

Wall thickness is twice the distance to the nearest void on the analysis grid (pitch 0.70 mm), sampled on the discrete medial voxels. The 5th percentile is the robust minimum. Overhang fractions are measured on the exported mesh (pitch 1.15 mm). The limits 0.8 mm (FDM) and 0.4 mm (SLA) are stated process thresholds, not measurements from a printer.

- Medial thickness min / 5th percentile / median / max: 1.40 / 1.40 / 1.40 / 1.98 mm
- FDM 0.8 mm threshold met by the 5th percentile: True
- SLA 0.4 mm threshold met by the 5th percentile: True
- Downward-facing area fraction: 0.5021
- Fraction of area failing a 45° FDM overhang rule: 0.0847
- Fraction of area failing a 30° SLA overhang rule: 0.0698

The overhang rules count a downward face whose angle with the horizontal build plate is below the cutoff. Upward faces are not counted. A flared shade has an inner surface that faces somewhat downward, so a nonzero failing fraction is expected.

![Gyroid sheet clipped to a thin flared band](figures/shade_shell.png)

The picture is the same design at pitch 1.25 mm, so the holes read on the page. Transmission and wall thickness use pitch 0.70 mm. The STL uses pitch 1.15 mm.

The upper band was not more transmissive than the lower band in this ray set (0.0765 versus 0.0870). The rim is drawn with a thinner wall and a larger cell; this proxy did not turn that into a higher escape fraction.

![Ray fractions from the bulb](figures/shade_transmission.png)

## Gyroid sheet versus a cubic strut grid

One cell, 24 voxels on a side, unit element size. Circular struts along x, y, and z. The grid radius is bisected to the gyroid's achieved volume fraction, because a voxel strut cannot hit every density. `fem3d.solve` supplies the displacements. Solid modulus Es under the same boundary conditions is 0.9907 (input modulus 1). On a fully solid 12³ coupon, that CG solve and a direct factorization of the same matrix differ by 2.711165e-13 (0.973469 versus 0.973469).

| target | gyroid ρ | gyroid E/Es | grid ρ | grid E/Es | stiffer |
| ---: | ---: | ---: | ---: | ---: | --- |
| 0.20 | 0.2014 | 0.0195 | 0.2153 | 0.0419 | cartesian_grid |
| 0.30 | 0.3009 | 0.0450 | 0.2969 | 0.0768 | cartesian_grid |
| 0.40 | 0.3981 | 0.0848 | 0.4086 | 0.1448 | cartesian_grid |

Gibson–Ashby fit `E/Es = C ρ^n`, three points, log least squares.

- Gyroid: C = 0.6081, n = 2.152, max |residual| = 0.0010
- Grid: C = 0.8156, n = 1.937, max |residual| = 0.0008

A three-point fit is not a material law. The residual is the miss at those three densities. Void elements use modulus 1e-6. Sides are free; the bottom face is fixed in z.

![E/Es against achieved density, with the power-law fits](figures/gibson_ashby.png)

## A first de-homogenization check

Synthetic beam, not the bridge mesh: dense flanges, a denser cross-shaped web, and a light infill. Local gyroid thickness is the inverse of the n=64 sheet table, scaled by the cell size, then floored at 2 voxels so the sheet can span a 16 cubed grid. The solid coupon keeps the highest-density voxels until the solid count matches.

On a 16³ coupon the graded gyroid has volume fraction 0.4570 and effective modulus 0.1220. The solid threshold was filled to the same solid count, then both coupons dropped voxels that do not connect the loaded faces. After that filter the solid fraction is 0.4517 and its modulus is 0.2089. Stiffer in this check: solid_threshold.

TODO(Dresden): run this map on the bridge or chair density field once that pipeline stops moving, and compare it with the solid optimized design on the same mesh.

Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, scikit-image 0.26.0, trimesh 5.2.2.

