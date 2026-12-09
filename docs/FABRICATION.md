# Round 5: a full-size chair that a laser cutter can make

Rounds 1–4 optimized shapes for a 3-D printer. The members were organic, the edges were voxel steps, and the full-size meshes were scaled copies that nobody re-solved. Round 5 asks a narrower and harder question:

> If the side frame of the chair has to be **cut from flat steel plate** by an ordinary laser cutter, out of straight bars with clean edges, at full size and under real seating loads, what does the optimizer's shape still buy, and what does manufacturability cost?

Everything below is a **linear-elastic simulation**. Nothing has been cut, bolted, sat on or tested. The renders are renders.

Code: `src/formfollowsforce/fabrication.py` (tested in `tests/test_fabrication.py`), `src/formfollowsforce/plate.py` (tested in `tests/test_plate.py`) and `scripts/fab_chair.py`. Numbers: `results/fab_chair.json`. Figures: `media/fab_chair/`. Cut files: `models/fab_chair/`.

## The object

<p align="center"><img src="../media/fab_chair/render.png" alt="Render of the steel chair designed for laser cutting (not a photograph)" width="60%"></p>

<sub>Cycles render of `models/fab_chair/assembly.stl` with an assumed satin powder-coat finish (`scripts/render_fab_chair.py`). Not a photograph. The panel flanges are not modeled in the mesh.</sub>

Five parts, four distinct:

- **Two side plates**, S235 steel, cut from the same DXF. They are the only optimized and analyzed parts.
- **A seat panel and a back panel**, 4 mm and 2.5 mm sheet, each folded into a shallow tray. Two side flanges bolt to the side plates with three M6 bolts each. Two return flanges stiffen the panel across the span.
- **A cross-brace**, one laser-cut 4 mm sheet: an X under the back of the seat, bolted to the rear feet and to the seat tray. It keeps the chair from swaying sideways (below).

There are no welds, so the chair would ship flat.

**Status.** The side plate is analyzed and its cut file is ready for a test piece. The cross-brace is designed and checked by hand. The panels pass a beam check and a plate check (lowest factor 2.78), but their flat patterns use an assumed bend table. **The chair as drawn is not released to be built and sat on.**

## The problem

| | Value | Source |
| --- | --- | --- |
| Side plate envelope | 500 mm deep × 820 mm high, seat at 450 mm, back reclined 8° | chosen here, typical dining-chair proportions |
| Seat load | 1300 N downward on a 200 mm pad centered 270 mm from the back | EN 12520 magnitude |
| Back load | 450 N rearward on a 100 mm pad 300 mm above the seat, applied with the seat load | EN 12520 magnitude |
| Front-edge load | 1300 N on the front 80 mm of the seat, alone | EN 12520 magnitude |
| Load per plate | half of each, two plates | assumption: the panels share load equally |
| Supports | both feet of the plate fixed, against sliding and against lifting | assumption: feet clamped to the floor. A free chair tips backwards at about 503 N of back load with the full seat load, and at about 38 N of back load alone (below) |
| Steel | E = 210 GPa, ν = 0.3, yield 235 MPa (S235), 7850 kg/m³ | nominal values (EN 1993-1-1, EN 10025-2), **not coupon tests** |

**On the loads.** The magnitudes are the EN 12520 (domestic seating) static-load values as recorded in two public laboratory test reports, read on 6 December 2026:

- TÜV SÜD (Shanghai) test report 70.404.25.11641.01, dated 2025-06-20, a dining chair tested to EN 12520:2024: seat and back static load with seat force 1300 N and back force 450 N, 10 cycles; seat front edge static load 1300 N, 10 cycles. [PDF](https://moebelix.a.bigcontent.io/v1/static/PIvwlMwxAv2A8-RMPd3VCkDg/ai-09090007-01-02-03.pdf)
- SGS test report SDHL1603002667FT, dated 18 March 2016, to BS EN 12520:2015. It quotes the EN 1728 clauses: the same forces, a minimum back force of 410 N (the back force is limited to what just prevents rearward overturning), and the front-edge load applied 100 mm in from the front edge. [PDF](https://rapidline.com.au/wp-content/uploads/cert_files_pu900m_sgs_in_2016_3_18_m2133_en12520_certificate_sdhl1603002667ft.pdf)

No purchased copy of the standard was read. Pad sizes and positions are simplifications chosen here; for example, the front-edge load is spread over the front 80 mm. Before anyone relies on these numbers, someone should check them against the standard itself. Meeting these loads in a simulation is not the EN 12520 test, which also includes durability, impact and stability tests.

**On the margins.** A straight-member plate was accepted only if its **yield factor** (S235 yield divided by the highest von Mises stress, excluding 10 mm bands at the load lines and the feet) was at least **2** and its **out-of-plane Euler buckling factor** for every compressed bar was at least **3**, with each bar taken as braced at both ends (K = 1). These margins were chosen here. EN 12520 does not set them. The braced assumption is not conservative for the legs; the sway check below is the one that governs the chair.

## The pipeline

1. **Optimize.** 2-D SIMP with robust projection (penalty 3, filter radius 4 elements, β 1 → 16) on 5 mm elements. Three material budgets (8%, 12%, 18% of the envelope). The rail under the seat, a 25 mm strip at the back post and the feet are forced solid. The sitter's space is forced empty.
2. **Binarize.** Cut the field at 0.5. This is the **organic** plate.
3. **Straighten.** Skeletonize the organic plate, split the skeleton into paths, and reduce each path to straight segments (Douglas–Peucker, 12 mm tolerance). Each segment becomes a **bar**, with its width from the distance transform. Bars are extended by half a width so that they meet in angular gussets.
4. **Make it cuttable.** Draw the bars, add the forced-solid regions, remove the forbidden ones, and round every inside corner with a nominal 8 mm fillet (a morphological closing; the radius rounds to whole elements, so it is 7.5 mm on the 2.5 and 1.25 mm meshes and 8 mm on the 1 mm mesh and in the cut file). Holes smaller than 900 mm² (about 30 × 30 mm) are filled: they are not worth a pierce and a cut.
5. **Match the material.** One common width scale for all bars is bisected until the plate has the organic plate's area. Nothing is trimmed: trimming is what perforated the round-4 baselines. This is the **straight** plate.
6. **Conventional twin.** Two legs, a stretcher, a seat rail and a back post, straight bars, matched to the same area the same way. Its axis-aligned bars all gain a pixel row at once, so one common scale jumps in steps of about 1000 elements. A second pass widens one member at a time (`match_area_per_member`), the back post first. At 12% and 18% that closes the gap exactly. At 8% it leaves the conventional plate with +1.9% more steel, which favors the conventional plate. At the production budget the result is legs and stretcher 17.5 mm wide and a back post 36.7 mm wide.
7. **Analyze** all three on a 2.5 mm mesh, as steel plate at 3, 4, 5 and 6 mm thickness.
8. **Choose.** The production design is the lightest straight plate that meets both margins, re-checked on finer meshes (below).

The unit conversion is checked in `tests/test_fabrication.py`. The model has unit modulus and unit thickness, with forces in N. Displacement is U_mm = U / (E t), with E in MPa and t in mm. Stress is σ = D₀ B U / (t h), where D₀ is the unit-modulus plane-stress matrix, B is the strain–displacement matrix of a unit square element, and h is the element size in mm; E cancels. A plane-stress element's stiffness does not depend on its size, which is why displacements need no h. A 400 × 40 × 6 mm cantilever lands within 2% of P L³ / 3EI and within 5% of the beam root stress. A compressed bar's buckling factor lands within 3% of Euler's formula.

## Results

### The three plates, at equal steel

<p align="center"><img src="../media/fab_chair/three_plates.png" alt="Von Mises maps of the organic, straight and conventional side plates" width="100%"></p>

Production budget (12%) at 5 mm, on the 2.5 mm analysis mesh. All three plates have the same area, 417.8 cm² (residuals: straight −0.03%, conventional 0.00%), so each weighs 1.64 kg.

| Side plate | Compliance, both cases (N·mm) | Max displacement, seat + back | Yield factor, 2.5 mm mesh | Bar buckling, braced (K = 1) | Sway buckling of the legs (K = 2) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Organic optimum | 254 | 1.50 mm | 4.00 | not computed (no bars) | not computed |
| **Straight, for laser cutting** | **328** | **1.88 mm** | **2.98** (2.31 after refinement) | **3.10** | **1.41** |
| Conventional frame | 755 | 3.59 mm | 2.38 (not refined) | 2.64 | 1.31 |

- **The cost of manufacturability.** Straightening raises compliance by 29% (328 / 254 = 1.29), which is a 22% loss of stiffness. The peak stress, on the same mesh, rises from 59 to 79 MPa. The organic optimum stays the better structure.
- **What the optimizer still buys.** With the same steel, the conventional frame is **2.30 times** as compliant as the straight plate and deflects 3.59 mm against 1.88 mm.
- **The conventional frame fails a margin either way.** As matched here, with the extra steel in the back post, it fails braced bar buckling (2.64 < 3) in its 17.5 mm legs. A reviewer's re-match with the extra steel in the legs passed buckling and failed yield instead (about 1.7). Which margin fails depends on that choice; the compliance ratio does not.
- **Not always a cost.** At the lowest budget (8%), the straight plate is *stiffer* than the organic one at every thickness (for example 734 against 821 N·mm at 5 mm). At that budget the organic plate is thin, and on the 2.5 mm analysis mesh it is still the stair-stepped 5 mm field. The straight version replaces those necks with full-width bars. That result belongs to this mesh and this budget only.

### Sideways buckling: the check that failed

The bar-buckling margin above treats every bar as held at both ends against moving out of the plate's plane. For the legs that is not true. Below the seat nothing joins the two side plates, so the whole chair can sway sideways, and each leg is then a column with an effective length of twice its own length (K = 2) at best. A review of this round caught the error: the code had called K = 1 "conservative".

`sway_check` in `fabrication.py` sums the K = 2 capacity of the legs of one plate and divides by their summed compression, per load case:

| | Straight plate | Conventional frame |
| --- | ---: | ---: |
| Sway buckling factor, seat + back case | **1.41** | 1.30 |
| Rear leg: length, width, compression | 430 mm, 16.1 mm, 605 N | 438 mm, 17.5 mm, 704 N |

Both are far below the margin of 3, and both are upper bounds: the check assumes the seat panel holds the leg tops against rotation. In both plates the rear leg carries almost all of the seat + back load. The straight plate's rear leg is narrower (16.1 mm against 17.5 mm) but slightly shorter along its load path (430 mm against 438 mm) and carries less (605 N against 704 N), so it scores slightly better. In the plate's own plane a narrow leg is efficient. Out of its plane it is slender, and the optimizer never saw that, because the model is 2-D.

The rear foot of the straight plate splits into two short branches. The column is one load path from the shaft down to the floor (`_leg_path`: the shortest chain of leg bars), so only one branch counts; the other is a tie in tension in this case. The first version of the check added both branches end to end, made the leg 476 mm long and reported 1.28. A second review caught it (test: `test_sway_leg_with_split_foot_counts_one_branch`).

Two more buckling numbers the first version did not report:

- **Joint-to-joint lengths.** A Douglas–Peucker kink is not a joint. Bars cut from one skeleton path are now also checked as one column over the whole path. The braced minimum is unchanged (3.10, the front leg, 420 mm long), but the back post drops from 5.23 to 3.84 and the rear leg from 6.21 to 4.19.
- **An imperfect bar.** Euler's load is for a perfectly straight bar. The front leg's slenderness is 291, far beyond the usual limit of 200 for a compression member. With the EN 1993-1-1 reduction for solid sections (buckling curve c, no partial factor), its resistance is 2.66 times its load, braced, against 3.10 by Euler.

So the plate chosen below passes the margins that were set only in the braced condition, and without a brace the chair fails. Thickness alone is a poor fix: capacity grows with t³, so 6 mm would only raise the sway factor to about 2.43. The fix is the cross-brace.

### The cross-brace

<p align="center"><img src="../media/fab_chair/cross_brace_drawing.png" alt="Flat pattern of the cross-brace with its bend lines and bolt holes" width="70%"></p>

The brace is one more laser-cut part, `models/fab_chair/cross_brace.dxf`: a 4 mm S235 sheet, 40 mm bars, an X between a top bar and a bottom bar, 2.39 kg. It stands in the frontal plane under the back of the seat, leaning 6.9° to follow the rear legs.

- **Bottom.** The ends of the bottom bar fold 90° into tabs. Each tab lies on the inside face of a side plate and bolts to the solid rear-foot pad with two M6 bolts, at (x, y) = (26.6, 17.8) and (29.0, 37.8) mm. The plate's outline does not change; it gains two holes, 19 mm or more from the nearest edge of the cut (EN 1993-1-8 asks for at least 7.9 mm).
- **Top.** A lip bends 6.9° back to vertical and bolts with two M6 bolts to the seat tray's rear return flange, 15 mm below the seat surface and 150 mm either side of the centre. The tray gets those two holes.
- **Why there.** The plates have almost no sideways strength, so the brace has to reach the floor itself. The rear foot is the only part of the plate near the floor with room for bolts: it is a solid pad more than 50 mm wide. The tray is stiff in its own plane, so it carries the sideways load from the seat to the brace (average shear 0.4 MPa).

**The load.** EN 1728's leg sideways static load test, as quoted in the SGS report above: 1000 N on the seat, then up to **300 N** horizontally at seat level towards stops at the feet on the far side, 10 cycles. The brace takes that force from the tray to the stopped rear foot. Hand checks (`_brace_checks` in `scripts/fab_chair.py`; a pin-jointed X, not FE):

| Check | Load | Factor | Margin |
| --- | --- | ---: | ---: |
| Diagonal in tension (compression diagonal ignored) | 446 N | 84 | 2 |
| Diagonal in compression, both diagonals acting, Euler over its full 514 mm | 223 N | 7.5 (EC3 curve c 6.8) | 3 |
| Bottom bar in compression, tension-only case, 432 mm | 300 N | 7.9 (EC3 curve c 7.0) | 3 |
| Tab bending, carrying the full sideways force from the web to its bolts | 70 MPa | **3.37** | 2 |
| Rear foot bending out of its plane, from the bolts to the floor | 37 MPa | 6.4 | 2 |
| Bolts: shear, tension and bearing (EN 1993-1-8, M6 8.8), lowest | 223 N per bolt at most | 35 | 2 |

The lowest factor is the bending of the tabs, **3.37**, against the margin of 2. Every buckling factor clears 3.

**As a stability brace.** AISC 360-16 Appendix 6 (panel bracing) asks a brace to have a stiffness of 2ΣP/(0.75 L) and a strength of 0.004ΣP, where ΣP is the total leg compression (1366 N in both plates) and L the storey height (425 mm). That is 8.6 N/mm and 5.5 N. The steel of one diagonal gives 30 kN/mm, and the 300 N test load is far above the required strength. The real stiffness is lower, because the bolts can slip in their 0.6 mm hole clearance, and that slip is not in the number. With the brace and the seat tray holding the leg tops, the legs are braced columns (K = 1), and the braced bar check governs: **3.10**, the front leg, as before. Its EN 1993-1-1 curve-c factor is 2.66, below 3. The margin of 3 is an Euler margin, and the imperfect bar has less.

Not checked: bolt slip and preload, the tray's shear buckling, fatigue under the 10 cycles, and the plates' own in-plane response to the leg sideways and leg forward tests (1000 N on the seat with 400 N forward at seat level). Those two in-plane load cases are not in the plate model.

### Choosing the plate

<p align="center"><img src="../media/fab_chair/sweep.png" alt="Yield factor against mass for every plate in the sweep" width="70%"></p>

Twelve straight plates (three budgets × four thicknesses). The lightest one that meets both margins is the **12% budget at 5 mm**:

- 8% fails on yield up to 5 mm (1.73 at 5 mm). At 6 mm it passes yield (2.07) but fails bar buckling (1.53).
- 12% at 4 mm passes yield (2.38) but fails bar buckling (1.59).
- 12% at 5 mm passes both (2.98 and 3.10), with the bars taken as braced. It weighs 1.64 kg per plate, against 2.13 kg for the 18% plate at 5 mm.

### Mesh refinement, and a mistake it caught

| Mesh | Area (cm²) | Compliance (N·mm) | Max displacement (mm) | Max von Mises away from loads (MPa) | Yield factor |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2.5 mm (analysis) | 417.7 | 327.9 | 1.881 | 79.0 | 2.98 |
| 1.25 mm (same bars) | 417.0 | 328.4 | 1.878 | 99.2 | 2.37 |
| 1 mm (same bars) | 416.7 | 326.1 | 1.865 | 101.9 | **2.31** |

Displacement and compliance agree within 1%. The peak stress does not: it rises 26% from 2.5 to 1.25 mm, then 3% to 1 mm. The peak sits at the inside corner where the back post meets the seat rail and the diagonal leg. A coarse mesh averages a stress concentration away, so the production check uses the **lowest yield factor over all three meshes, 2.31**. That still clears the margin of 2.

The first version of this check reported a 43% stress rise, partly for a reason that had nothing to do with physics. The bands that exclude the load lines and feet were defined as **three elements** wide, so they shrank as the mesh got finer and let load-point artifacts in. They are now a fixed 10 mm. With fixed bands, the peak sits at the same corner on every mesh and the rise is 27%, most of it a real stress concentration that the coarse mesh does not resolve. Without the refinement check, the 2.5 mm number (2.98) would have been reported as the margin.

### The cut file

<p align="center"><img src="../media/fab_chair/side_plate_drawing.png" alt="Cut path of the side plate with bar axes" width="45%"></p>

`models/fab_chair/side_plate.dxf`: millimeters, one closed polyline for the outline and one for each of eight Ø6.6 mm bolt holes (three for the seat tray, three for the back tray, two for the cross-brace), on layer `CUT`. The outline is traced from the same bars on a 0.5 mm raster, smoothed with a 1.5 mm Gaussian and simplified to 0.3 mm. Every bar edge is one straight segment, and inside corners are rounded to about 8 mm (short straight segments, not true arcs). The raster holds 415.5 cm² of steel, against 415.8 cm² for the same bars on the 1 mm mesh. The three back-post holes are spaced along the reclined post so that they meet the back panel's flange holes (checked in `tests/test_fabrication.py`).

`seat_panel.dxf` and `back_panel.dxf` are flat patterns for 4 mm and 2.5 mm sheet: the outline with square corner notches and its holes on layer `CUT` (six on the back panel; eight on the seat panel, two of them in the rear return flange for the cross-brace), and four bend lines on layer `BEND` (not cut). All four flanges fold the same way, 90°, to 30 mm outside height: down on the seat, rearward on the back. The flat size is the formed size minus a bend deduction per bend: 7.20 mm on the seat and 4.50 mm on the back. Those deductions assume an inside radius equal to the sheet thickness and a K-factor of 0.4, typical air-bending values that were not taken from any shop. **A shop must re-flatten the panels with its own bend table**, or the holes will miss by more than the 0.6 mm the clearance holes allow.

`cross_brace.dxf` is the brace's flat pattern for 4 mm sheet: outline, two inner cut-outs and six holes on `CUT`, and three bend lines on `BEND` (two 90° tab bends, and the 6.9° lip bend). Its bend deduction assumes an inside radius of 4 mm and the same K-factor, so the same caveat applies.

### Parts and cost proxies

No quote has been requested, so there are no prices. These are the quantities a quote is made from.

| Part | Qty | Material | Process | Cut length (m, each) | Pierces (each) | Bends (each) | Mass (kg, each) |
| --- | ---: | --- | --- | ---: | ---: | ---: | ---: |
| side plate | 2 | S235 sheet 5 mm | laser cut | 3.71 | 9 | 0 | 1.63 |
| seat panel | 1 | S235 sheet 4 mm | laser cut + press brake | 2.01 | 9 | 4 | 6.50 |
| back panel | 1 | S235 sheet 2.5 mm | laser cut + press brake | 1.87 | 7 | 4 | 3.59 |
| cross-brace | 1 | S235 sheet 4 mm | laser cut + press brake | 3.40 | 9 | 3 | 2.39 |

Totals: 5 parts (4 distinct), 14.7 m of cut, 43 pierces, 11 bends, **0 welds**, 18 M6 bolts, **15.7 kg** of steel.

The two side plates are 3.3 kg of that, the brace 2.4 kg and the two panels 10.1 kg. For the cut-cost comparison, the conventional side plate was matched again at the cut raster, to the straight plate's 416.5 cm² (its bars come out 15.5 mm wide and its back post 35.2 mm, slightly different from the 2.5 mm analysis mesh). With the same holes (the brace holes left out of both), it needs 4.33 m of cut and 8 pierces, against 3.67 m and 7 for the straight plate. Its closed frame adds an interior cut-out.

### The panels: a beam check and a plate check

<p align="center"><img src="../media/fab_chair/seat_web_plate.png" alt="Plate bending stress in the seat web under the seat pad, 2 mm against 4 mm" width="90%"></p>

<sub>Surface von Mises stress from plate bending alone, seat pad at the test position, edges simply supported, same color scale. Finite-difference results from `formfollowsforce.plate`, not measurements.</sub>

The first layout of round 5 had flat 2 mm panels with only the two bolting flanges. A reviewer's beam calculation showed the seat panel would yield: 424 MPa under the 1300 N seat load. The panels got return flanges along their other two edges, and a beam check (`_panel_beam_check`: a simply supported beam across the 439 mm span, load on a 200 mm pad, channel section) then passed on yield but left the 2 mm seat web at a buckling factor of 1.86.

That beam check sees the web only as the top flange of a channel. The web is also a thin plate held by four flanges, and the pad pushes it down between them. Round 5c checks that with a plate model (`src/formfollowsforce/plate.py`): Kirchhoff plate bending on a finite-difference grid, tested against the classical series solutions for simply supported and clamped plates (`tests/test_plate.py`). At 2 mm the seat web reaches **259 MPa** under the test pad, past the 235 MPa yield on its own. That is the case the beam check had listed as not checked, and it was the one that mattered.

**Options.** Plate bending alone, the worst over every pad position from front to back, simply supported edges, 5 mm grid (within 3% of a 2.5 mm and a 1.25 mm grid at the peak):

| Seat web | Rib | Test position | Worst position | Yield factor, worst |
| --- | --- | ---: | ---: | ---: |
| 2 mm | none | 259 MPa | 262 MPa | 0.90 |
| 3 mm | none | 115 MPa | 116 MPa | 2.02 |
| 4 mm | none | 65 MPa | 66 MPa | 3.59 |
| 2 mm | held | 64 MPa | 96 MPa | 2.45 |
| 2 mm | rolling | 88 MPa | 181 MPa | 1.30 |
| 3 mm | held | 28 MPa | 43 MPa | 5.52 |
| 3 mm | rolling | 39 MPa | 81 MPa | 2.92 |

The rib was a laser-cut U open upward, 80 x 40 mm outside, 3 mm sheet, under the web across the chair, its two legs bearing on the web and its end tabs on the middle seat bolts. Held still, it looks good: the 2 mm web passes. But one bolt at each end cannot stop the rib rolling about the line through the two bolts. When the pad sits to one side, the rib rolls until its far leg pushes the web up as hard as its near leg holds it, and the web is worse off than a 3 mm web with no rib. Modeled that way (moment balance, no friction), the 2 mm web reaches 181 MPa. A rib that cannot roll needs two bolts at each end, and so new holes in the side plates. A 4 mm seat panel with no rib is about as heavy as a 3 mm panel with the rib, and it depends on no contact or friction. **The seat panel is 4 mm.**

**The check.** Each web is solved twice, with its edges simply supported and with them clamped, because the real flanges hold it somewhere in between, and the worse case governs. The tray's own bending puts the web in compression; that compression (from the beam check, full load) is added, and the plate bending is amplified for it. The seat pad is a 200 mm disc of uniform pressure, at the test position and at every position from front to back in 10 mm steps:

| Web | Load | Worst stress | Edges | Yield factor |
| --- | --- | ---: | --- | ---: |
| Seat, 4 mm, test position | 1300 N | 75 MPa | simple | 3.13 |
| Seat, 4 mm, any position | 1300 N | 84 MPa | clamped | 2.78 |
| Back, 2.5 mm | 450 N | 71 MPa | clamped | 3.33 |

The back panel was 2 mm too. Its web passed with simply supported edges and fell just under 2 with clamped ones, so it is 2.5 mm now. The beam check of both trays, with the new thicknesses:

| Panel | Second moment (mm⁴) | Flange-tip tension | Yield factor | Web compression vs plate buckling stress | Web buckling factor | Midspan deflection |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Seat, 4 mm, 1300 N | 55091 | 52 MPa | 4.48 | 8 vs 80 MPa | 10.6 | 0.20 mm |
| Back, 2.5 mm, 450 N | 35613 | 28 MPa | 8.25 | 4 vs 44 MPa | 12.0 | 0.11 mm |

The lowest panel factor is **2.78** (seat web any position), against the margin of 2; the lowest buckling factor is 10.6. This is linear plate theory on a grid, not 3-D finite elements. Membrane action and plasticity, which both lower the stress, are left out. The bolted joints are not in it. The flat patterns still use an assumed bend table, so the panels are **not released for cutting** until a shop re-flattens them.

### What a physical test should read

The test plan is in `docs/LOAD_TEST_PROTOCOL.md` (section "Full-size steel chair"). For each load alone, at full magnitude, with all four feet clamped down:

| Dial gauge at | Direction | Seat 1300 N | Back 450 N | Front edge 1300 N |
| --- | --- | ---: | ---: | ---: |
| Seat rail top, middle (x = 270 mm) | vertical | −0.299 | 0.341 | −0.019 |
| Seat rail top, front (x = 480 mm) | vertical | 0.041 | −0.043 | −0.014 |
| Back post top (y = 800 mm) | horizontal | 0.971 | −2.739 | 0.033 |

mm; negative is down or rearward. These are predictions and must be compared with measurements, not quoted as results.

**Tipping.** The model's fixed feet can pull down. A real floor cannot. A free chair tips backwards about the rearmost point where its side plates touch the floor. Until round 5d that was the back edge of the rear foot pad, 20 mm in from the back of the plate, and the chair tipped at 467 N of back load with the full seat load: 17 N above the 450 N back load. Round 5d adds a **heel**: the rear foot is carried along the floor to the back edge of the plate, 10 mm high, as forced solid in every plate that is analyzed and cut (the optimized field is unchanged; the heel is added before the bars are analyzed). The tipping edge moves to x = 1.75 mm, the rearmost point of the cut outline on the floor after its corner is smoothed. By statics about that point (`production.rearward_tipping`), a free chair of 15.7 kg now tips backwards at **38 N** of back load when the back is loaded alone, and at **503 N** with the full 1300 N on the seat: 53 N (12%) above the 450 N back load and 23% above the 410 N minimum. The margin depends on where the seat load sits, and a sitter leaning back puts it further back than this model does. The heel adds 4 g per plate and changes the side plate's checks by under 1% (the governing yield factor stays 2.31). The chair cannot gain more this way: the back of the plate is the back of its 500 mm envelope, so a larger margin needs a deeper base or a lower back load point.

## What was not analyzed

These limits are as real as the numbers above:

- **The panels.** A beam check and a linear plate check (above), not 3-D finite elements. Their flanges as plates and their joints were not analyzed. The load was put on the plates as if the panels passed it on perfectly, half to each plate.
- **Joints.** Bolt bearing, slip and hole-edge stress were not analyzed. Bolt positions follow the panel flanges and were not optimized. The bolt holes are not in the finite-element model of the plate.
- **3-D behavior.** The side plate is analyzed in its own plane. Racking, sideways loads and plate buckling are not in a 2-D model. Out-of-plane buckling is a hand post-check per bar (braced) and per storey (sway), not a constraint and not a buckling analysis. Without the brace the sway check fails; the brace itself is a hand check. The in-plane loads of the leg sideways and leg forward tests are not in the plate model.
- **The supports.** The feet are fixed against sliding and lifting. The stresses near the feet depend on that clamping. A reviewer's rerun with feet free to slide changed the straight plate moderately (compliance 328 → 349 N·mm, yield factor 2.98 → 2.83 on the 2.5 mm mesh); those two numbers are from the review, not from `results/fab_chair.json`.
- **Cutting limits.** The narrowest bars are 8 mm wide (short stubs at the feet) and the legs about 16 mm, in 5 mm plate, and the Ø6.6 mm holes are larger than the thickness, both within what laser cutting usually allows. No shop has reviewed the files.
- **Fatigue and impact.** EN 12520 also has durability and impact tests. None were simulated.
- **The real steel.** Nominal S235 values, nominal thickness, and no residual stress or heat-affected edge from cutting.
- **Contact loads.** Forces sit on rows of nodes. The stress next to them is excluded from the yield factor because it is a modeling artifact. A real sitter is a soft, distributed load.

## Reproduce

```bash
python scripts/fab_chair.py            # about 20 min; optimizations cached in results/fab_chair/
python scripts/fab_chair.py --fresh    # rerun the three optimizations too
blender -b -P scripts/render_fab_chair.py -- --root .
pytest tests/test_fabrication.py tests/test_plate.py
```
