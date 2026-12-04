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
  <img src="media/genome/chair_genome.png" alt="Nine side frames of the chair for three volume fractions and three filter radii" width="46%">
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
- **Which chair is the reported one.** The tables describe round 3, the stiffer chair at equal material. Round 4 is the lighter, more skeletal option. Choosing between them is the author's design decision (`TODO(Dresden)` in [`docs/ROADMAP.md`](docs/ROADMAP.md)).
- **Buckling as a constraint**, an unperforated baseline, and an unstructured-mesh check of the voxel stair-step.

## Files

Scale meshes are in millimeters and are the files to print. Full-size files are the same triangles scaled up; they were not re-solved at full size. Every STL has a `.3mf` sibling.

| | Scale | Full-size concept | Conventional twin |
| --- | --- | --- | --- |
| Rib chair | [`chair_rib_scale.stl`](models/chair_rib_scale.stl) | [`chair_rib_full.stl`](models/chair_rib_full.stl) | [`chair_rib_baseline_scale.stl`](models/chair_rib_baseline_scale.stl) |
| Bone chair, round 3 | [`chair_bone_scale.stl`](models/chair_bone_scale.stl) | [`chair_bone_full.stl`](models/chair_bone_full.stl) | [`chair_bone_baseline_scale.stl`](models/chair_bone_baseline_scale.stl) |
| Bone chair, round 4 | [`chair_bone_round4_scale.stl`](models/chair_bone_round4_scale.stl) | [`chair_bone_round4_full.stl`](models/chair_bone_round4_full.stl) | [`chair_bone_round4_baseline_scale.stl`](models/chair_bone_round4_baseline_scale.stl) |
| Lamp | [`lamp_scale.stl`](models/lamp_scale.stl) | [`lamp_full.stl`](models/lamp_full.stl) | [`lamp_baseline_scale.stl`](models/lamp_baseline_scale.stl) |
| Lamp, round 4 assembly | [`lamp_round4_assembly.stl`](examples/surfaces/lamp_round4_assembly.stl) | | |
| Bridge model | [`bridge_scale.stl`](models/bridge_scale.stl) | [`bridge_full.stl`](models/bridge_full.stl) | [`bridge_baseline_scale.stl`](models/bridge_baseline_scale.stl) |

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
