# Form Follows Force

Algorithmic structural design: a chair, a lamp, and a small bridge model that put material only where a stated load needs it.

The method is the standard one. **SIMP** (solid isotropic material with penalization) gives every finite element a density, stiffness scales with a power of that density, and an optimality-criteria update spends a fixed volume budget. A filter keeps the result from depending on the mesh in the usual checkerboard way. The density is then skinned as a printable triangle mesh, or, where a solid web would be wasteful, as a **gyroid** or a **Voronoi** lattice whose thickness follows the density. Each object is reanalyzed against a conventional baseline on the same mesh.

This is a simulation study. **No physical prototype has been printed or load-tested.** Compliances, volumes, and von Mises values in [`results/SUMMARY.md`](results/SUMMARY.md) come from the code in this repository. The protocol for the missing experiment is [`docs/LOAD_TEST_PROTOCOL.md`](docs/LOAD_TEST_PROTOCOL.md). The CSV templates are empty on purpose.

Author: [Dresden Goehner](https://github.com/DresdenGman). The solver was written from the published formulation of Andreassen et al. (2011) and Sigmund (2001). Their MATLAB sources are all-rights-reserved and are not included. What was read, what was not copied, and the license of each project is in [`docs/PRIOR_ART.md`](docs/PRIOR_ART.md).

## Benchmark

Half MBB beam, \(60 \times 20\), volume fraction \(0.5\), penalization \(3\), filter radius \(2.4\) (Andreassen, Clausen, Schevenels, Lazarov, and Sigmund, *Struct. Multidisc. Optim.* 43, 2011, Figure 3):

| Filter | This code, printed compliance | Published |
| --- | ---: | ---: |
| Sensitivity | 216.81 | 216.81 |
| Density | 233.71 | 233.71 |

`tests/test_solver.py` fails if either printed value moves by more than 0.05. The picture is [`media/benchmark/mbb_sensitivity.png`](media/benchmark/mbb_sensitivity.png). Convergence: [`media/benchmark/mbb_convergence.gif`](media/benchmark/mbb_convergence.gif).

Binary reanalysis against a conventional layout of matched solid volume, same mesh and loads. A ratio above 1 means the optimized design had lower compliance **in that linear model**. It is not a measured weight saving. Full table: [`results/SUMMARY.md`](results/SUMMARY.md).

| Design | Elements | Intermediate | Binary (reported) | Baseline | Ratio | Solids |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Chair side frame | 64×84 | 47.55 | 37.32 | 199.3 | 5.34 | 1159 = 1159 |
| Bone chair | 36×24×48 | 1.186 | 0.473 | 2.610 | 5.52 | 10158 = 10158 |
| Lamp stand | 14×14×30 | 10.11 | 5.94 | 29.27 | 4.93 | 904 = 904 |
| Bridge | 80×16×24 | 11.46 | 11.33 | 57.30 | 5.06 | 5588 = 5588 |

The reported design is the binary one. For the bone chair that field is a 0.4 threshold of the continued density, face-dilated by one element so a one-element neck becomes about three elements thick, then re-solved. Its binary compliance (0.473, both load cases) is below its intermediate compliance (1.186). Round 2's hard 0.5 cut of the thinner field was 4695. Nondimensional, \(E_0 = 1\).

Scale-model loads use UltiMaker PLA at the datasheet XY modulus, **3250 MPa**, a nominal printed-coupon value, not a measurement of these models ([TDS v5.00](https://um-support-files.ultimaker.com/materials/2.85mm/tds/PLA/Ultimaker-PLA-TDS-v5.00.pdf)). Nominal yield on that sheet is 52.5 MPa (XY); the Z break stress is 33.1 MPa.

| Scale model | Test load | Deflection | p95 von Mises | Buckling factor |
| --- | --- | ---: | ---: | ---: |
| Bone chair, 135×90×180 mm | 2000 g on the seat | 0.00025 mm | 0.010 MPa | 22026 |
| Lamp stand, 160 mm | 300 g on the mount | 0.00031 mm | 0.008 MPa | 2494 |
| Bridge, 240 mm span | 5000 g uniform on the deck | 0.013 mm | 0.173 MPa | 235 |

The deflection formula for the 3-D kernel is δ = c F / (E h), with h the element size and c the compliance of the load being scaled. A 48×4×4 solid cantilever in that kernel lands within 4% of P L³ / (3 E I); the test is `tests/test_round3_binary_units.py`.

The bone-chair row uses the sit case, c = 0.153834, h = 3.75 mm, F = 19.6133 N, E = 3250 MPa:

δ = 0.153834 × 19.6133 / (3.25×10⁹ × 0.00375) = 0.000248 mm.

The binary compliance 0.473 adds the sit case and the sit-and-lean case. The same formula with that sum and F = 19.6 N is about 0.00076 mm, which is not the deflection under a 2 kg sit. Lamp weight case: c = 1.814, h = 5.333 mm, F = 2.942 N, unit-load factor 0.07937 → physical factor 2494 (the summed binary compliance 5.938 is not this deflection). Bridge uniform case: c = 2.576, h = 3 mm, F = 49.033 N, unit-load factor 0.39397 → physical factor 235. The stand was not thickened. All three p95 stresses are far below both 52.5 MPa and 33.1 MPa. A solid cantilever of fixed size 1×0.4×0.4 still converges under refinement: compliance 163.5, 169.1, 170.8 at element sizes 0.1, 0.05, 0.025 (`results/convergence.json`).

A gyroid coupon and a Cartesian strut coupon were compressed on the same grid. The grid was stiffer (compliance \(7.43\times 10^5\) at volume fraction 0.62, versus \(1.71\times 10^6\) at volume fraction 0.36). Per solid element the grid was also stiffer (204 versus 821). At this resolution the gyroid did not win. The volumes were not matched tightly enough to call it a materials result; it is recorded so the miss is visible.

## The objects

Scale meshes are millimeters and are the files to print. Full-size files are the same triangles scaled up. They were not re-solved at full size, and they are not a chair you can sit in or a bridge you can cross.

| | Scale mesh | Full-size concept | Baseline | Picture |
| --- | --- | --- | --- | --- |
| Rib chair (2-D frame, extruded) | [`models/chair_rib_scale.stl`](models/chair_rib_scale.stl) | [`models/chair_rib_full.stl`](models/chair_rib_full.stl) | [`models/chair_rib_baseline_scale.stl`](models/chair_rib_baseline_scale.stl) | [`media/renders/chair_rib_scale.png`](media/renders/chair_rib_scale.png) |
| Bone chair (3-D) | [`models/chair_bone_scale.stl`](models/chair_bone_scale.stl) | [`models/chair_bone_full.stl`](models/chair_bone_full.stl) | [`models/chair_bone_baseline_scale.stl`](models/chair_bone_baseline_scale.stl) | [`media/renders/chair_bone_scale.png`](media/renders/chair_bone_scale.png) |
| Lamp (stand + gyroid shade) | [`models/lamp_scale.stl`](models/lamp_scale.stl) | [`models/lamp_full.stl`](models/lamp_full.stl) | [`models/lamp_baseline_scale.stl`](models/lamp_baseline_scale.stl) | [`media/renders/lamp_scale.png`](media/renders/lamp_scale.png) |
| Bridge model (span 240 mm; concept 5 m) | [`models/bridge_scale.stl`](models/bridge_scale.stl) | [`models/bridge_full.stl`](models/bridge_full.stl) | [`models/bridge_baseline_scale.stl`](models/bridge_baseline_scale.stl) | [`media/renders/bridge_scale.png`](media/renders/bridge_scale.png) |

Also: a Voronoi-shade lamp ([`models/lamp_voronoi_scale.stl`](models/lamp_voronoi_scale.stl)), a density-graded gyroid bridge ([`models/bridge_graded_gyroid_scale.stl`](models/bridge_graded_gyroid_scale.stl)), and two compression coupons ([`models/coupon_gyroid.stl`](models/coupon_gyroid.stl), [`models/coupon_cartesian_grid.stl`](models/coupon_cartesian_grid.stl)). Every STL has a `.3mf` sibling.

The chair-frame **design genome** — nine pairs of volume fraction and filter radius — is [`media/genome/chair_genome.png`](media/genome/chair_genome.png). Hero still: [`media/renders/hero.png`](media/renders/hero.png). Turntable: [`media/animations/turntable.mp4`](media/animations/turntable.mp4).

![Half MBB beam](media/benchmark/mbb_sensitivity.png)

## Poster and one-page sheet

Generated from the renders and the simulation table, not from a layout program by hand:

- [`media/promo/poster.png`](media/promo/poster.png)
- [`media/promo/infographic.png`](media/promo/infographic.png)
- [`media/promo/banner.png`](media/promo/banner.png)

A static gallery with a mesh viewer is [`docs/index.html`](docs/index.html). On GitHub, serve the `docs/` folder as Pages.

## Reproduce

Python 3.10 or newer.

```bash
python -m pip install -e ".[dev]"
fff benchmark          # the 60×20 MBB beam, printed to the console
fff portfolio          # simulations, meshes, Blender stills, poster
pytest                 # benchmark digits, patch tests, watertight meshes
```

`fff portfolio` writes `results/summary.json`, `results/SUMMARY.md`, and `results/numbers.tex` (pulled in by [`paper/main.tex`](paper/main.tex)). Headless Blender is optional; without it the Matplotlib previews in `media/previews/` remain. A faster smoke test, which must not be quoted as the result, is `fff portfolio --quick`.

The round-4 chair scripts (`scripts/round4_chair_*.py`) use an algebraic multigrid preconditioner from `pyamg`, which `.[dev]` installs (or `.[amg]` on its own). The rest of the code does not need it.

Expect a full portfolio run to spend a few minutes in the 3-D solves and longer in Blender. The MBB benchmark itself is about two seconds.

## How the code is arranged

| Path | Role |
| --- | --- |
| `src/formfollowsforce/fem2d.py`, `fem3d.py` | Quad and hex elements, assembly, solve |
| `src/formfollowsforce/topopt.py` | SIMP loop, multi-load, reanalysis |
| `src/formfollowsforce/filters.py`, `optimizers.py` | Hat filter, Heaviside, OC, MMA |
| `src/formfollowsforce/problems.py` | MBB, chair, lamp, bridge, baselines |
| `src/formfollowsforce/tpms.py`, `lattices.py` | Gyroid, Schwarz P/D, Voronoi struts |
| `src/formfollowsforce/meshing.py` | Marching cubes, STL, 3MF |
| `src/formfollowsforce/portfolio.py` | The regeneration script |
| `docs/DESIGN.md` | The math and the decisions |
| `docs/PRIOR_ART.md` | What was read, and the licenses |
| `docs/STORY.md` | An honest draft, with blanks left for Dresden |
| `docs/ROADMAP.md` | Later rounds |
| `docs/COMPETITIONS.md` | Venues. Deadlines say: verify on the official site |
| `docs/LOAD_TEST_PROTOCOL.md` | How to print and load the scale models |
| `paper/main.tex` | A short note that reports simulations only |
| `testing/templates/` | Empty data sheets |

## License

Code: [MIT](LICENSE), copyright 2026 Dresden Goehner.

Meshes, figures, the poster, and the prose in `docs/` and `paper/`: [CC BY 4.0](LICENSE-MODELS).

Cite the repository with [`CITATION.cff`](CITATION.cff). Please do not cite the compliance numbers as laboratory measurements.

## Status

Rounds 1–3 are merged: the solver and the MBB match, robust projection on the 3-D chair and bridge, the binary bone chair, datasheet units, buckling as a check after design, the rimmed gyroid shade, and periodic homogenization of gyroid and grid cells (see `docs/surfaces/`). The tables above are those results.

Round 4 adds a finer, thinner bone chair on a 48×32×64 grid ([`results/round4_chair.json`](results/round4_chair.json), [`docs/DESIGN.md`](docs/DESIGN.md) §7d, picture [`media/previews/chair_bone_round3_vs_round4.png`](media/previews/chair_bone_round3_vs_round4.png), convergence [`media/animations/chair_bone_round4.gif`](media/animations/chair_bone_round4.gif)). Its binary field needs no dilation and beats a conventional frame trimmed to the same 8277 solid elements by a compliance ratio of 5.37. That trim perforates the frame's one-element plates; against the untrimmed frame, which has 21% more solid, the ratio is 4.69 (the round-3 5.52 likewise becomes 4.11; [`results/chair_baseline_untrimmed_check.json`](results/chair_baseline_untrimmed_check.json)). Against the round-3 chair it uses about a third of the solid volume (184 against 536 cm³), its median member is 5.1 mm instead of 13.0 mm, and it deflects about 4.6 times as much under the 2000 g sit load (0.00114 against 0.000248 mm, simulation, datasheet modulus). The two chairs do not have the same volume, so that is not a clean price of the skeletal shape. The clean comparison is round 4's method run at round 3's solid volume ([`results/round4_chair_equalvol.json`](results/round4_chair_equalvol.json)): 535.7 cm³ either way, median member 9.8 mm, and it deflects 1.89 times as much as round 3 (0.000467 against 0.000248 mm). Re-solving round 3 on the finer grid moves its deflection by 1.5%, so the gap is not a mesh artifact. At equal volume the thick round-3 frame is the stiffer chair. Blender stills of all of them: [`media/renders/chair_bone_round3_vs_round4.png`](media/renders/chair_bone_round3_vs_round4.png). The tables above still describe the round-3 chair; which chair is the reported one is a design decision for the author. Files: [`models/chair_bone_round4_scale.stl`](models/chair_bone_round4_scale.stl) and its baseline [`models/chair_bone_round4_baseline_scale.stl`](models/chair_bone_round4_baseline_scale.stl).

Still true: buckling is a linear check after design, not a constraint in the optimizer. Nothing has been printed or load-tested. The lamp glow figure in `docs/surfaces/` is a Cycles render of the files with an assumed bulb, not a photograph and not photometry. `docs/ROADMAP.md` lists what is open.

Personal blanks — school, the sentence about why these three objects, the printer you actually own — are marked `TODO(Dresden)` in the docs. They are blank because inventing them would be a lie.
