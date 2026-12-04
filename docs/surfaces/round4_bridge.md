# Bridge, round 4: lattice infill of the members at equal mass

Driver: [`scripts/round4_bridge_infill.py`](../../scripts/round4_bridge_infill.py). Library: [`src/formfollowsforce/bridge_infill.py`](../../src/formfollowsforce/bridge_infill.py). Numbers: [`results/round4_bridge.json`](../../results/round4_bridge.json). Tests: [`tests/test_round4_bridge_infill.py`](../../tests/test_round4_bridge_infill.py).

Everything here is a linear-elastic simulation. Nothing was printed or load-tested.

## Result

**Solid members are the stiffest of the four infills under every load case.** The best lattice, a stress-graded gyroid, is 1.38 times as compliant as solid members of the same mass (summed over the three load cases). The uniform gyroid is 1.51 times as compliant and the stress-graded grid 1.65 times. Solid also wins in every coarser or finer setting of the sensitivity sweep below. On this bridge, at this mass, filling the members with a lattice costs stiffness.

| Variant (r = 4, 0.75 mm pitch, 9 mm cells) | Uniform deck | Half span | Midspan patch | Sum | Sum / solid |
| --- | ---: | ---: | ---: | ---: | ---: |
| Solid members | 3.0527 | 3.5692 | 6.3966 | **13.0185** | 1.000 |
| Uniform gyroid | 4.2684 | 4.9236 | 10.4116 | 19.6036 | 1.506 |
| Stress-graded gyroid | 4.0670 | 4.7210 | 9.2297 | 18.0178 | **1.384** |
| Stress-graded grid | 4.9490 | 5.8544 | 10.6939 | 21.4974 | 1.651 |

Compliance is f·u with E = 1, ν = 0.3, a total vertical force of 1 in each load case, and one coarse voxel (3 mm on the 240 mm scale model) as the length unit, the same units as `results/summary.json`. Lower is stiffer. Per load case, the lattices are 1.32 to 1.67 times as compliant as solid. The gap is largest under the midspan patch.

**Equal mass.** Every variant has exactly **357,632** solid fine voxels (5588 coarse voxels × 4³), which is **150,876 mm³** of voxel volume on the scale model. Ratios are only quoted between fields with that count. The smoothed meshes differ slightly (149,462 mm³ for the solid STL, 150,040 mm³ for the gyroid 3MF) because marching cubes rounds edges. The count, not the mesh volume, is what the solver saw.

![Sections](figures/round4_bridge_sections.png)

The section figure is matplotlib, drawn from the voxel fields that were solved (`results/round4_bridge_fields.npz`). It is a preview, not a render. The long section is the y plane through the side members; the two cross sections are at the quarter point and at midspan.

![Compliance per load case](figures/round4_bridge_compliance.png)

## What was compared

**Starting field.** `results/bridge.npz` (80×16×24, round 2) cut at **0.3**. That is the binary field the portfolio reports (`results/summary.json`, `designs.bridge.analysis.binary.threshold = 0.3`, 5588 solids, compliance 11.334). The 0.5 cut has 5574 solids. The solid-only solver here re-solves the 0.3 field at the design pitch to 11.3341, which matches the reported value.

**Loads and supports.** The three load cases of `problems.bridge` (uniform deck, half span, midspan patch), applied to the same deck regions in physical coordinates with the same total force, spread evenly over the fine nodes in each region. The bearings are fixed over the same footprints (pinned left, roller right). At r = 1 the load and support arrays are identical to `problems.bridge` (tested). This is not the vertical-compression coupon of round 3.

**What stays solid.** The deck layer and the two bearings (1408 coarse voxels) are solid in all four variants. Only the members (4180 coarse voxels) are replaced.

**Envelope.** The members dilated by one coarse voxel across faces, outside the deck and bearings: 7890 coarse voxels. At equal mass the lattice fills this envelope at a volume fraction of **0.530**. Members are about two voxels thick (median distance to the surface: one voxel), so the envelope is about four coarse voxels, 12 mm, across.

**Variants.**

- *Solid*: the reported binary bridge, each voxel split into 4³.
- *Uniform gyroid*: gyroid sheet (`surfaces.tpms`), period 12 fine voxels = 9 mm, one thickness everywhere.
- *Stress-graded gyroid*: the same sheet with thickness multiplied by clip(s^0.635, 0.3, 3). Here s is the largest of the three load cases' element von Mises stresses in the coarse solid design, divided by the member median (5th / 95th percentile of s: 0.48 / 1.65). Envelope voxels outside the members take the value of the nearest member voxel. The exponent 0.635 = 2/(n+1) with the gyroid's Gibson–Ashby n = 2.152 from [`lamp_and_modulus.md`](lamp_and_modulus.md), from the rule that local density goes as strain-energy density to the 1/(n+1). It is a rule, not an optimization.
- *Stress-graded grid*: a cubic grid of round struts on x, y and z, the same period, with radius multiplied by the square root of clip(s^0.681, 0.3, 3) (grid n = 1.937).

**Mass matching.** A global scale on the thickness or radius is bisected until the solid count, after dropping islands not face-connected to the deck or bearings, reaches the target. The last few voxels are then peeled from leaf voxels (one solid face neighbor), which cannot cut anything off. Dropped islands and peeled voxels were 51 and 114 for the uniform gyroid, 73 and 6 for the graded gyroid, and 48 and 33 for the grid. The lattice origin is offset by a fixed, generic fraction of the period. With a zero offset, voxel centers sit on symmetry positions of the lattice and the count jumps by thousands of voxels between neighboring thicknesses, so no thickness can meet the target.

**Solver.** Only solid voxels enter the stiffness matrix. There is no void modulus, so islands have to go, as above. CG uses the round-4 smoothed-aggregation AMG preconditioner (pyamg, rigid-body modes) at a relative residual of 10⁻⁸. Every case converged below 10⁻⁸ in 33 to 141 iterations. The systems have 1.29 to 1.73 million degrees of freedom. A test checks this solver against a direct solve of the full grid with a void modulus of 10⁻¹².

## The choice: resolve the lattice, not homogenize it

A prior agent had planned, but never ran, a one-voxel dilation with a periodic C* per element. This round evaluates that plan and does **not** use it for the reported numbers. The lattice is drawn and solved at four times the design pitch instead.

**Why it is doubtful on paper.** Homogenization assumes many cells across a member and a periodic neighborhood around each cell. Here the envelope is about 12 mm across and a well-resolved cell is 9 mm, so a member holds about 1.3 cells. Most cells are cut by the member surface and lose the neighbors that periodic C* assumes. A homogenized model also yields no geometry to print.

**How many voxels a cell needs.** Periodic C* of one gyroid cell at the envelope's volume fraction, against voxels per period (E₁₀₀ from the cubic C₁₁ and C₁₂, normalized by ρ^2.152):

| Voxels per period | ρ | E₁₀₀ | E₁₀₀ / ρ^2.152 |
| ---: | ---: | ---: | ---: |
| 8 | 0.531 | 0.3072 | 1.198 |
| 12 | 0.535 | 0.2689 | 1.034 |
| 16 | 0.527 | 0.2562 | 1.018 |
| 24 | 0.527 | 0.2568 | 1.017 |

An 8-voxel cell is about 18% too stiff. At 12 voxels the error is about 2%, and 16 and 24 agree. Hence the reported setting: 12 voxels per period at a 0.75 mm pitch (r = 4): 3 minutes for the solid and 7 to 10 minutes per lattice solve here. A finer pitch (r = 5 or more) was not tried. At the design pitch (3 mm), a 12-voxel cell would be 36 mm, three times the member envelope. That is why the lattice cannot be drawn on the design grid.

**How the shortcut compares with the resolved lattice.** The coarse 80×16×24 model with C* of the same 12-voxel gyroid cell (ρ = 0.529, C₁₁ = 0.342, C₁₂ = 0.134, C₄₄ = 0.119, Zener 1.15, smallest eigenvalue 0.118 > 0) in every envelope element:

| | Uniform deck | Half span | Midspan patch | Sum | Over solid at the same pitch |
| --- | ---: | ---: | ---: | ---: | ---: |
| Coarse solid (3 mm) | 2.5680 | 3.0121 | 5.7540 | 11.334 | |
| Coarse homogenized gyroid (3 mm) | 3.5223 | 4.0703 | 8.9558 | 16.548 | **1.460** |
| Resolved gyroid / resolved solid (0.75 mm) | | | | | **1.506** |

With a converged C*, the shortcut predicts the gyroid's penalty within about 3%, on the optimistic side (2 to 5% per load case), and ranks it correctly against solid. That is one data point on one bridge, for the uniform gyroid only. It depends on computing C* at 12 or more voxels per period, and it says nothing about the graded variants or about a printable shape. It is a usable check, not a replacement for the resolved solve.

## Sensitivity

The same four variants at other pitches and periods. Each row has its own exactly matched solid count.

| r (pitch) | Period | Solid | Uniform gyroid / solid | Graded gyroid / solid | Graded grid / solid |
| --- | --- | ---: | ---: | ---: | ---: |
| 4 (0.75 mm), reported | 12 voxels, 9 mm | 13.019 | 1.506 | 1.384 | 1.651 |
| 3 (1 mm) | 12 voxels, 12 mm | 12.817 | 1.546 | 1.423 | 2.061 |
| 3 (1 mm) | 8 voxels, 8 mm | 12.817 | 1.379 | 1.235 | 1.504 |
| 2 (1.5 mm) | 6 voxels, 9 mm | 12.417 | 1.294 | 1.171 | 1.631 |

Solid wins in every row. The lattices look better when the period has only 6 or 8 voxels. The C* table above shows such cells are too stiff by up to about 18%, so those rows flatter the lattice. The grid suffers most from 12 mm cells (2.06). A likely reason, not checked separately: with one cell across a 12 mm envelope, many members are left with a single line of struts.

The solid bridge itself softens as the mesh is refined: 11.334 at the design pitch, 12.417, 12.817, and 13.019 at r = 4. It moved 1.6% from r = 3 to r = 4, so the mesh is not fully converged. Ratios are only taken within one row.

## A hand check on the size of the penalty

A member that is mostly in tension or compression has stiffness per unit mass proportional to E/ρ. For the gyroid at the envelope density, E₁₀₀/E_s ≈ 0.257 at ρ ≈ 0.528, so (E/E_s)/ρ ≈ 0.49: half the axial stiffness per gram of solid PLA. Spreading the material over a member twice as wide buys bending stiffness, but not enough to make up that factor. The resolved gyroid penalties of 1.38 to 1.51 sit between "pure axial" (about 2) and "no penalty" (1), as expected for a truss that also bends. The grid is axis-aligned, and its periodic C* is stiff only along the cube axes (Zener ratio 0.13 to 0.35 at ρ = 0.2 to 0.4 in [`round3.md`](round3.md)). The bridge's inclined members load it along its weak directions, and it does worst.

## Files

- [`models/bridge_round4_solid_scale.stl`](../../models/bridge_round4_solid_scale.stl) and `.3mf`: **the best variant**, the solid bridge meshed from the 0.75 mm field that was solved (277,500 faces, watertight). It is the reported bridge. `models/bridge_scale.stl` meshes the same field at the 3 mm pitch, with more smoothing (128,135 mm³ against 149,462 mm³ here).
- [`models/bridge_round4_gyroid_graded_scale.3mf`](../../models/bridge_round4_gyroid_graded_scale.3mf): the best lattice, stress-graded gyroid (867,562 faces, watertight). The STL of this mesh is 43 MB and is not kept in the repository. The 3MF holds the same triangles, zipped. `python scripts/round4_bridge_infill.py` rewrites both.
- `results/round4_bridge_fields.npz`: the four solved voxel fields (bit-packed), from which `--figures-only` redraws both figures.

Rerunning `python scripts/round4_bridge_infill.py` takes about 46 minutes on a 10-core laptop (16 GB). Most of that is the four r = 4 solves.

## What this does not settle

- **Linear statics only.** Thin gyroid sheets (thickness parameter about 2 mm) and slender grid struts are more prone to local buckling than solid members. No buckling check was run on the lattices, and one would most likely widen the gap, not close it.
- **No solid skin.** Real lattice infill usually has a solid shell. A skin variant, or a lattice confined to member cores, was not tried.
- **The grading is a rule, not an optimization.** A de-homogenization that orients the lattice with principal stresses (rank-2 laminates, oriented TPMS) was not attempted. The cubic grid here is axis-aligned.
- **One envelope, one offset, one period at the reported pitch.** The sensitivity rows vary pitch and period, not the dilation or the lattice phase.
- **Mesh dependence.** The solid reference moved 1.6% between the two finest pitches. Ratios at r = 4 carry that discretization.
- **Documentation drift, not fixed here.** [`docs/DESIGN.md`](../DESIGN.md) §6 still describes a 48×10×14 bridge with two load cases (that is what `fff portfolio` builds). The reported `results/bridge.npz` is the 80×16×24, three-load-case field from `scripts/round2_structures.py`.

Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1, pyamg 5.4.1.
