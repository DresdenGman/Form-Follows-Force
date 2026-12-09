<p align="center">
  <img src="media/readme/hero.jpg" alt="The bone chair, the bridge model and the lamp, rendered together at true relative size" width="100%">
</p>

<h1 align="center">Form Follows Force</h1>

<p align="center">
  <b>A chair, a lamp and a bridge model in which every gram of material was placed by a load,<br>
  and a ledger of where that idea won and where it lost.</b>
</p>

<p align="center">
  Solver matches the published MBB benchmark to the printed digit&nbsp;·&nbsp;
  every comparison at equal material&nbsp;·&nbsp;
  <b>simulation study: nothing has been printed or load-tested yet</b>
</p>

<p align="center"><sub>All object pictures on this page are Blender renders of the repository's STL files. There are no photographs, because there are no prints yet.</sub></p>

---

## The idea in one picture

Tell the computer what an object must carry and where it stands. Give it a fixed amount of material and let it decide where each voxel goes. The algorithm is **SIMP** topology optimization. Every voxel gets a density between 0 and 1, and stiffness grows with a power of that density, so half-full voxels are poor value. Each iteration solves the finite-element model and moves material toward the voxels that carry the most strain energy, until the shape stops changing.

<p align="center">
  <img src="media/readme/pipeline.png" alt="Load case, three density snapshots of the optimization, and the final meshed chair" width="100%">
</p>

Then comes the step that most demos skip. The gray density field is cut to solid or empty, re-solved, and **only that binary object is reported**. It is the thing you could print, so it is the thing that has to hold.

The answer depends on the question. The same chair problem with nine pairs of material budget and filter radius gives nine different chairs:

<p align="center">
  <img src="media/genome/chair_genome.png" alt="Nine side frames of the chair for three volume fractions and three filter radii" width="34%">
</p>

## Three objects, each against a conventional twin

Every design is solved next to a conventional version of itself: four legs and slabs, a straight column, a truss. Each twin is built with **exactly the same number of solid voxels**, on the same mesh, under the same loads. The ratio is how many times more the conventional twin deflects (its compliance over the optimized one's).

<table>
<tr>
<td width="50%"><img src="media/readme/pairs/chair_rib.jpg" alt="Rib chair, optimized and conventional"><br>
<b>Rib chair</b> (2-D side frame, extruded). Left optimized, right conventional.<br>
Conventional twin deflects <b>5.34×</b> as much.</td>
<td width="50%"><img src="media/readme/pairs/chair_bone.jpg" alt="Bone chair, optimized and conventional"><br>
<b>Bone chair</b> (3-D, 36×24×48 voxels, sit and lean loads).<br>
Conventional twin deflects <b>5.52×</b> as much; at least <b>4.11×</b> against an unperforated twin (see the ledger below).</td>
</tr>
<tr>
<td width="50%"><img src="media/readme/pairs/lamp.jpg" alt="Lamp, optimized stand with gyroid shade and conventional column"><br>
<b>Lamp</b>: optimized stand under a gyroid shade, against a straight column.<br>
Reported <b>4.93×</b>; between <b>1.60×</b> and <b>5.33×</b> against unperforated columns with more or less material.</td>
<td width="50%"><img src="media/readme/pairs/bridge.jpg" alt="Bridge model, optimized and Warren truss"><br>
<b>Bridge model</b>, 240 mm span, three pedestrian load cases, against a Warren truss.<br>
Conventional twin deflects <b>5.06×</b> as much; at least <b>4.43×</b> unperforated.</td>
</tr>
</table>

These are linear-elastic simulations, not measured weight savings. Full numbers: [`results/SUMMARY.md`](results/SUMMARY.md). The baseline brackets: [`results/chair_baseline_untrimmed_check.json`](results/chair_baseline_untrimmed_check.json), [`results/baseline_untrimmed_check_bridge_lamp.json`](results/baseline_untrimmed_check_bridge_lamp.json).

## The lamp: structure below, light through it

The stand is topology-optimized for the shade's weight. The shade is a **gyroid**, a triply periodic minimal surface: a single continuous wall that divides space into two interlocking channels, so light gets out without the shade falling apart. The shade's socket slides over the top of the binary stand. Mesh sections show where it actually stops: 4.07 mm down, on a shoulder of the stand. Above that shoulder there is about 2.1 mm of radial play, more than a finished design should have, and the write-up says so.

<table>
<tr>
<td width="38%"><img src="media/readme/lamp_glow.jpg" alt="Cycles render of the lamp with a bulb inside the gyroid shade"></td>
<td width="62%">
<img src="docs/surfaces/figures/tpms_gallery.png" alt="Five triply periodic minimal surface unit cells"><br>
<sub>The surface family the shade was chosen from: gyroid, Schwarz P and D, Neovius, Fischer–Koch S.</sub><br><br>
<img src="docs/surfaces/figures/lamp_fit_round4.png" alt="Socket fit sections and the seated lamp assembly"><br>
<sub>Left: the stand's radius against the shade's bore, from mesh sections. Right: the seated assembly.</sub>
</td>
</tr>
</table>

<sub>Left: Cycles path-traced render with an assumed bulb and opaque PLA. Not photometry, not a photograph. Real PLA is somewhat translucent, so a print would glow more evenly. Details: <a href="docs/surfaces/round4_lamp_fit.md"><code>docs/surfaces/round4_lamp_fit.md</code></a>.</sub>

## From printer to laser cutter: a full-size steel chair

The objects above are shaped for a 3-D printer. Round 5 asks what survives when the chair's side frame must be **cut from 5 mm steel plate** by an ordinary laser cutter: straight bars, clean edges, rounded inside corners, full size, under the EN 12520 seating-load magnitudes (1300 N seat with 450 N back; 1300 N front edge).

<table>
<tr>
<td width="42%"><img src="media/fab_chair/render.png" alt="Render of the steel chair designed for laser cutting (not a photograph)"><br><sub>Render of the assembly STL, assumed powder-coat finish. Not a photograph: nothing has been cut. The seat and back panels are drawn as flat plates; their flanges are not in the mesh. The X under the seat is the cross-brace.</sub></td>
<td><img src="media/fab_chair/three_plates.png" alt="Organic, straight and conventional side plates at equal steel"></td>
</tr>
</table>

The optimizer's plate is turned into straight members (skeleton → straight segments → bars of matched area, no trimming) and compared at **the same area of steel** with the organic optimum and a conventional frame:

| Side plate, 5 mm S235, 1.64 kg | Compliance, both cases | Max deflection, seat + back | Yield factor, 2.5 mm mesh | Bar buckling, braced | Sway buckling of the legs, no brace |
| --- | ---: | ---: | ---: | ---: | ---: |
| Organic optimum | 1.00× | 1.50 mm | 4.00 | n/a | n/a |
| **Straight, for laser cutting** | **1.29×** | **1.88 mm** | **2.98** (2.31 refined) | **3.10** | **1.41** |
| Conventional frame | 2.97× | 3.59 mm | 2.38 (not refined) | 2.64 | 1.31 |

This table is the comparison at equal steel, before round 5e. Loaded through its bolt holes (below, item 8), the straight plate needed reinforcing, and the production plate weighs 2.03 kg.

Making it cuttable costs 29% in compliance (about 22% in stiffness). With the same steel, the conventional frame is still 2.30× as compliant as the straight plate.

The last column was a failure. With nothing below the seat to brace the legs sideways, the chair can sway out of the plates' plane, and against that the legs have a factor of at most 1.41 (an upper bound). The conventional frame is no better (1.30). The 2-D optimizer could not see this problem at all: almost all of the load goes down one narrow rear leg, which is efficient in the plate's plane and slender out of it.

The fix is one more laser-cut part: a **cross-brace**, a 4 mm steel X (2.4 kg) under the back of the seat, bolted to the solid rear feet and to the seat tray. The side plates keep their outline and gain two holes each. Under the EN 1728 leg sideways test load (300 N at seat level), its hand checks give a lowest yield-type factor of **3.37** and a lowest buckling factor of 7.5. It holds the leg tops, so the legs work as braced columns again. It is a hand check, not FE. Its top bolts sit in vertical slots (round 5e), because bolted tight it would fight the seat tray's movement.

As drawn, the chair is two identical side plates, two folded panels (4 mm seat, 2.5 mm back) and the brace: 5 parts, 14.6 m of cut, 0 welds, 18 M6 bolts, 16.5 kg of steel. The DXF files are in [`models/fab_chair/`](models/fab_chair/): cut files for the side plate and the brace, and flat patterns for the two panels, which are not released for cutting. The load sources, the margins (chosen here, not taken from the standard), the panel checks and everything that was *not* analyzed are in [`docs/FABRICATION.md`](docs/FABRICATION.md).

## Where it lost

Optimization projects are usually shown at their best angle. This one keeps a ledger: every time a sensible-sounding idea did *worse*, the run stays in the repository with its numbers.

**1. A finer, bonier chair was not a stiffer chair.** Round 4 restarted the chair on a finer grid, from a uniform gray field, with no dilation. The members came out thinner and more skeletal. Then it was run again at exactly round 3's material volume (535.7 cm³), and it deflected **1.89×** as much under the sit load. Re-solving round 3 on the fine grid moves its number by only 1.5%, so the gap is real. At equal material, the thick round-3 frame is the stiffer chair.

<p align="center">
  <img src="media/renders/chair_bone_round3_vs_round4.png" alt="Round 3 chair, round 4 chair, round 4 method at round 3 volume, and round 4 baseline" width="100%">
</p>

**2. Lattices lost to solid in the bridge.** The bridge's members were filled with lattices of the same mass, resolved at 0.75 mm voxels and not homogenized. The lattices were a uniform gyroid, a stress-graded gyroid and a stress-graded grid. Solid won every load case and every resolution tried. The best lattice, the graded gyroid, deflects **1.38×** as much as solid; the others 1.51× and 1.65×. A lattice buys light, porosity and print economy, not stiffness per gram under these loads. [`docs/surfaces/round4_bridge.md`](docs/surfaces/round4_bridge.md)

<p align="center">
  <img src="docs/surfaces/figures/round4_bridge_sections.png" alt="Voxel sections of the solid and three lattice-filled bridges" width="70%">
</p>

**3. The gyroid coupon lost to a plain grid.** Compressed on the same grid, a Cartesian strut coupon was stiffer than a gyroid coupon, both in total and per solid element. The volumes were not matched tightly enough to call it a material result, so it is recorded as a miss.

**4. The baselines were too easy.** Every conventional twin is trimmed to the optimized design's exact voxel count. The trim removes voxels whose four or more face-neighbors are solid. Inside a one-voxel-thick plate, every voxel qualifies, so the plates were quietly **perforated** in a checkerboard: 17% of the round-4 chair frame and 21% of the lamp column. A perforated twin is weaker than an honest one, which flatters the optimizer. The brackets in the table above come from re-solving the twins untrimmed. Every 3-D design still wins, but the lamp's margin shrinks the most. The fix, a baseline that is thinned rather than perforated, is open.

**5. A refinement check that was wrong before it was right.** The steel plate's peak stress rose 43% when the mesh was halved. Part of that was not physics: the bands that exclude the load lines from the stress check were three *elements* wide, so they shrank with the mesh and let load artifacts in. With fixed 10 mm bands, the peak sits at the same corner on every mesh, but it still rises 26% from 2.5 to 1.25 mm and then only 3% at 1 mm (79, 99 and 102 MPa). Most of the rise was real: the stress concentration at that corner, which the coarse mesh did not resolve. The production margin now uses the lowest value over the three meshes (yield factor 2.31, not the coarse 2.98).

**6. A chair that passed in 2-D and fails sideways.** The steel side plate met both of its margins. Then a review asked what holds the legs sideways. Nothing does. Treated as a swaying frame, the legs' buckling factor is at most 1.41, where the bar-by-bar check had said 3.10; the conventional frame is no better (1.30). A second review then found that the first sway check had counted both branches of the split rear foot as one long column (476 mm instead of 430 mm) and reported 1.28; that is fixed. The first review also found that the flat 2 mm seat panel would yield (424 MPa by a beam hand check), that the back-panel holes missed the plate holes by 2.3 mm because the recline was ignored, and that a free chair is on the verge of tipping at the full seat + back load (454 N against 450 N). The holes and the panel layout are fixed, a laser-cut cross-brace now holds the legs (hand-checked, lowest factor 3.37), and a 10 mm heel at the back of each rear foot moved the tipping edge 18 mm rearward (503 N against 450 N).

**7. A rib that only worked while it was held still.** The beam check of the folded seat panel had passed on yield. A plate model of its 2 mm web then put the seat pad at 259 MPa, past yield. A laser-cut rib under the web fixed that, as long as the rib was assumed not to move: 96 MPa at worst. Held by one bolt at each end, it can roll, and with the pad off to one side the web then reached 181 MPa, worse than the 3 mm web with no rib. The rib was dropped and the seat panel is 4 mm (yield factor 2.78 at worst, with the edges simply supported or clamped, whichever is worse). The same check moved the back panel from 2 to 2.5 mm. [`docs/FABRICATION.md`](docs/FABRICATION.md)

**8. A plate that passed on its top edge and failed through its bolts.** Every earlier check loaded the side plate on its top edge and excluded 10 mm bands next to the load lines. In the chair the panels hang between the plates, and each load enters a plate through three M6 bolts. Round 5e modeled that, with the holes cut out of a 0.25 mm plane-stress mesh, and added the EN 1728 leg forward load (1000 N on the seat, 400 N forward at seat level), which the optimizer had never seen. The plate as cut from the optimizer reached 196 MPa in the sharp corner where the back post meets the seat rail (hidden inside the old exclusion band) and 259 MPa in the 16 mm front leg under the leg forward load, past the 235 MPa yield (yield factor 0.91). The bolts and holes were fine. A 30 mm corner fillet, 28 mm legs and 20 mm inside fillets bring the lowest yield factor to 2.34 and the braced buckling factor to 3.50, at 2.03 kg per plate instead of 1.64. The same model showed that the cross-brace, bolted tight, would carry up to 12 kN trying to hold the seat tray to the feet, seven times its buckling load: its top holes are now slots. [`docs/FABRICATION.md`](docs/FABRICATION.md)

## Is the solver right?

Before any chair, the code had to reproduce the textbook case. That is the half MBB beam, 60×20, volume fraction 0.5, penalty 3, filter radius 2.4, from Andreassen, Clausen, Schevenels, Lazarov and Sigmund (*Struct. Multidisc. Optim.* 43, 2011, Fig. 3):

<table>
<tr>
<td width="55%"><img src="media/benchmark/mbb_convergence.gif" alt="MBB beam topology optimization converging"></td>
<td>

| Filter | This code | Published |
| --- | ---: | ---: |
| Sensitivity | **216.81** | 216.81 |
| Density | **233.71** | 233.71 |

`tests/test_solver.py` fails if either value moves by more than 0.05.

A 48×4×4 solid cantilever lands within 4% of the beam formula P L³ / 3EI. Under mesh refinement the compliance converges: 163.5, 169.1, 170.8 at element sizes 0.1, 0.05, 0.025.

</td>
</tr>
</table>

## In real units

The scale models are scaled with the UltiMaker PLA **datasheet** modulus, 3250 MPa ([TDS v5.00](https://um-support-files.ultimaker.com/materials/2.85mm/tds/PLA/Ultimaker-PLA-TDS-v5.00.pdf)). That is a nominal coupon value, not a test of these parts. Deflection is δ = c F / (E h), with h the voxel size.

| Scale model | Test load | Deflection | p95 von Mises | Buckling factor |
| --- | --- | ---: | ---: | ---: |
| Bone chair, 135×90×180 mm | 2000 g on the seat | 0.00025 mm | 0.010 MPa | 22026 |
| Lamp stand, 160 mm | 300 g on the mount | 0.00031 mm | 0.008 MPa | 2494 |
| Bridge, 240 mm span | 5000 g uniform on the deck | 0.013 mm | 0.173 MPa | 235 |

All three stresses are far below the datasheet yield of 52.5 MPa. Buckling is checked after the design, not constrained during it. Worked numbers for every row are in [`docs/DESIGN.md`](docs/DESIGN.md) and [`results/SUMMARY.md`](results/SUMMARY.md).

## What is missing

- **Prints and load tests.** The protocol is written ([`docs/LOAD_TEST_PROTOCOL.md`](docs/LOAD_TEST_PROTOCOL.md)), and the data sheets in `testing/templates/` are empty on purpose. A measured load-deflection curve against the simulated slope is the next real result, including if it disagrees.
- **The steel chair is not cut, and not finished.** Its DXF files exist. The cross-brace is a hand check, the panels a beam and plate check, none of it 3-D finite elements. Cutting one side plate and testing it in its own plane is the first physical step in the protocol. A free chair tips backwards at about 506 N of back load with the full seat load, 12% above the 450 N test load, by statics; nobody has measured it. The bolts are checked by EN 1993-1-8 and the plate through its bolt holes in 2-D; racking in 3-D and fatigue were not analyzed.
- **Which chair is the reported one.** The tables describe round 3, the stiffer chair at equal material. Round 4 is the lighter, more skeletal option. Choosing between them is the author's design decision (`TODO(Dresden)` in [`docs/ROADMAP.md`](docs/ROADMAP.md)).
- **Buckling as a constraint**, an unperforated baseline, and an unstructured-mesh check of the voxel stair-step.

## Files

Scale meshes are in millimeters and are the files to print. Full-size files are the same triangles scaled up; they were not re-solved at full size. The exception is the round-5 steel chair, whose side plate was designed and analyzed at full size and which would be cut from its DXF files; its STL is only for rendering. Every other STL has a `.3mf` sibling.

| | Scale | Full-size concept | Conventional twin |
| --- | --- | --- | --- |
| Rib chair | [`chair_rib_scale.stl`](models/chair_rib_scale.stl) | [`chair_rib_full.stl`](models/chair_rib_full.stl) | [`chair_rib_baseline_scale.stl`](models/chair_rib_baseline_scale.stl) |
| Bone chair, round 3 | [`chair_bone_scale.stl`](models/chair_bone_scale.stl) | [`chair_bone_full.stl`](models/chair_bone_full.stl) | [`chair_bone_baseline_scale.stl`](models/chair_bone_baseline_scale.stl) |
| Bone chair, round 4 | [`chair_bone_round4_scale.stl`](models/chair_bone_round4_scale.stl) | [`chair_bone_round4_full.stl`](models/chair_bone_round4_full.stl) | [`chair_bone_round4_baseline_scale.stl`](models/chair_bone_round4_baseline_scale.stl) |
| Lamp | [`lamp_scale.stl`](models/lamp_scale.stl) | [`lamp_full.stl`](models/lamp_full.stl) | [`lamp_baseline_scale.stl`](models/lamp_baseline_scale.stl) |
| Lamp, round 4 assembly | [`lamp_round4_assembly.stl`](examples/surfaces/lamp_round4_assembly.stl) | | |
| Bridge model | [`bridge_scale.stl`](models/bridge_scale.stl) | [`bridge_full.stl`](models/bridge_full.stl) | [`bridge_baseline_scale.stl`](models/bridge_baseline_scale.stl) |
| Steel chair, round 5 | cut files: [`side_plate.dxf`](models/fab_chair/side_plate.dxf), [`cross_brace.dxf`](models/fab_chair/cross_brace.dxf); flat patterns, not released for cutting: [`seat_panel.dxf`](models/fab_chair/seat_panel.dxf), [`back_panel.dxf`](models/fab_chair/back_panel.dxf) | [`assembly.stl`](models/fab_chair/assembly.stl) (render mesh; panels drawn flat without flanges; side plate analyzed at full size, panels beam- and plate-checked) | [`side_plate_conventional.dxf`](models/fab_chair/side_plate_conventional.dxf) |

Also: a Voronoi-shade lamp, a graded-gyroid bridge, the round-4 bridge variants, and two compression coupons, all in [`models/`](models/). Stress renders, turntables and convergence animations are in [`media/`](media/). A poster and a one-page sheet are in [`media/promo/`](media/promo/), generated from the renders and the result tables.

## Reproduce

Python 3.10 or newer.

```bash
python -m pip install -e ".[dev]"
fff benchmark          # the MBB beam, about two seconds
pytest                 # benchmark digits, patch tests, watertight meshes
fff portfolio          # all simulations, meshes and stills; slow
```

`fff portfolio` writes `results/summary.json`, `results/SUMMARY.md` and `results/numbers.tex`. `fff portfolio --quick` is a smoke test only; never quote its numbers. Blender is optional: without it, the Matplotlib previews in `media/previews/` remain. The round-4 scripts in `scripts/round4_*.py` use the `pyamg` preconditioner, which `.[dev]` installs. This README's images come from `scripts/render_readme_hero.py` (Blender) and `scripts/readme_figures.py`.

<details>
<summary><b>How the code is arranged</b></summary>

| Path | Role |
| --- | --- |
| `src/formfollowsforce/fem2d.py`, `fem3d.py` | Quad and hex elements, assembly, CG with Jacobi or AMG |
| `src/formfollowsforce/topopt.py` | SIMP loop, multi-load, robust projection, reanalysis |
| `src/formfollowsforce/filters.py`, `optimizers.py` | Hat filter, Heaviside projection, OC, MMA |
| `src/formfollowsforce/problems.py` | MBB, chair, lamp, bridge, conventional baselines |
| `src/formfollowsforce/tpms.py`, `lattices.py`, `surfaces/` | Gyroid and other TPMS, Voronoi struts, homogenization |
| `src/formfollowsforce/bridge_infill.py` | Resolved lattice infill of the bridge members |
| `src/formfollowsforce/meshing.py` | Marching cubes, STL, 3MF |
| `src/formfollowsforce/portfolio.py` | The regeneration script |
| `docs/DESIGN.md` | The math and every decision that is easy to hide |
| `docs/PRIOR_ART.md` | What was read, what was not copied, and the licenses |
| `docs/ROADMAP.md` | What is open |
| `paper/main.tex` | A short note that reports simulations only |

</details>

The solver was written from the published formulations of Andreassen et al. (2011) and Sigmund (2001). Their MATLAB sources are all-rights-reserved and are not included. [`docs/PRIOR_ART.md`](docs/PRIOR_ART.md) lists what was read.

## License and citation

Code: [MIT](LICENSE). Meshes, figures, the poster and the prose in `docs/` and `paper/`: [CC BY 4.0](LICENSE-MODELS). Copyright 2026 [Dresden Goehner](https://github.com/DresdenGman). Cite with [`CITATION.cff`](CITATION.cff). Please do not cite the compliance numbers as laboratory measurements.
