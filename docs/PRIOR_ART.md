# Prior art

This file is a reading list, not a claim that Form Follows Force improves on these projects. Formulations below are used with citation. Source files are copied only where the license allows, and in this round **no third-party solver source is vendored**. The reasons are recorded under each entry.

Checked against the public web on 3 December 2026. Links rot; if one fails, search the title.

## Topology optimization codes

### Educational MATLAB from DTU

The field learned SIMP from two short programs. Both are still the right place to start.

- Ole Sigmund, “A 99 line topology optimization code written in Matlab,” *Structural and Multidisciplinary Optimization* 21 (2001), 120–127. https://doi.org/10.1007/s001580050176
  Download and teaching note: https://www.topopt.mek.dtu.dk/apps-and-software/a-99-line-topology-optimization-code-written-in-matlab
- Erik Andreassen, Anders Clausen, Mattias Schevenels, Boyan S. Lazarov, and Ole Sigmund, “Efficient topology optimization in MATLAB using 88 lines of code,” *Structural and Multidisciplinary Optimization* 43 (2011), 1–16. https://doi.org/10.1007/s00158-010-0594-7
  Download: https://www.topopt.mek.dtu.dk/apps-and-software/efficient-topology-optimization-in-matlab

The authors reserve all rights. The pages say the codes are for engineering education and may be used in courses. That is not a grant to relicense the MATLAB as MIT, so this repository does **not** include `top88.m` or `top.m`. The Python solver follows the published modified-SIMP statement, the hat filter, and the optimality-criteria update, and it is checked against Figure 3 of the 88-line paper (see `tests/test_solver.py` and `results/benchmarks.json`).

Related, also all-rights-reserved educational MATLAB, not included here:

- Kai Liu and Andrés Tovar, “An efficient 3D topology optimization code written in Matlab,” *Structural and Multidisciplinary Optimization* 50 (2014), 1175–1196. https://doi.org/10.1007/s00158-014-1107-x
- Federico Ferrari and Ole Sigmund, “A new generation 99 line Matlab code for compliance topology optimization and its extension to 3D,” *Structural and Multidisciplinary Optimization* 62 (2020), 2211–2228. https://doi.org/10.1007/s00158-020-02629-z

The textbook treatment is Martin P. Bendsøe and Ole Sigmund, *Topology Optimization: Theory, Methods and Applications*, Springer, 2003.

### Method of moving asymptotes

Krister Svanberg, “The method of moving asymptotes — a new method for structural optimization,” *International Journal for Numerical Methods in Engineering* 24 (1987), 359–373. https://doi.org/10.1002/nme.1620240207

Svanberg’s reference implementation is distributed from https://www.smoptit.se/ under his own academic terms, which are not the MIT license. This repository implements a separable convex approximation of compliance with an exact linear volume constraint and Svanberg’s oscillation rule for the asymptotes. It is not a line-by-line port, and it is not the optimizer used for the published MBB numbers (those use optimality criteria, as the 88-line code does).

### Permissive Python projects that shaped the scope

These were read as prior art. Their source is not copied into this tree. If a later round vendors a file, keep its license header and add it to the table.

| Project | License | What it contributed as an idea | URL |
| --- | --- | --- | --- |
| ToPy (William Hunter) | MIT | A Python topology-optimization framework, including 3-D, with an explicit note that the 2-D part rests on Sigmund’s 99-line code | https://github.com/williamhunter/topy |
| topopt (A.J.J. Lagerweij) | MIT | A Python compliance minimizer and an MMA-based variant, documented as an implementation of Sigmund’s formulation | https://github.com/AJJLagerweij/topopt |
| PyTopo3D (Jihoon Kim, Namwoo Kang) | MIT | 3-D SIMP in Python, obstacle regions, and a gyroid export that maps density to a level-set constant | https://github.com/jihoonkim888/PyTopo3D |
| scikit-fem (Tom Gustafsson and contributors) | BSD-3-Clause | A reminder that a general finite-element library can host the same physics. This round uses a regular-grid voxel solver instead, so the benchmark stays small and auditable | https://github.com/kinnala/scikit-fem |

FEniCSx (LGPL) would be a natural next host for unstructured meshes. It is not a dependency of round 1.

### Filters and projections named in the code

- Ole Sigmund, “On the design of compliant mechanisms using topology optimization,” *Mechanics of Structures and Machines* 25 (1997). Sensitivity filter.
- Blaise Bourdin, “Filters in topology optimization,” *IJNME* 50 (2001).
- Tyler E. Bruns and Daniel A. Tortorelli, “Topology optimization of non-linear elastic structures and compliant mechanisms,” *CMAME* 190 (2001). Density filter.
- James K. Guest, Jean H. Prévost, and Ted Belytschko, “Achieving minimum length scale in topology optimization using nodal design variables and projection functions,” *IJNME* 61 (2004). The smooth step used for the chair-frame continuation is the one written out in Andreassen et al. 2011, section 5.4, which cites Guest.
- Ole Sigmund, “Morphology-based black and white filters for topology optimization,” *SMO* 33 (2007). Modified SIMP, and why the physical density is the field you plot.

## Minimal surfaces and lattices

The level sets themselves are classical mathematics, not someone’s repository:

- Hermann A. Schwarz, *Gesammelte Mathematische Abhandlungen*, Springer, 1890. Primitive and diamond surfaces.
- Alan H. Schoen, “Infinite periodic minimal surfaces without self-intersections,” NASA Technical Note D-5541, 1970. The gyroid.

Open tools that generate the same surfaces, consulted but not vendored:

| Project | License | URL |
| --- | --- | --- |
| TPMSgen (Albert Forés) | MIT | https://github.com/albertforesg/TPMSgen |
| TPMS Designer (Alistair Jones) | MIT | https://github.com/Alistairj43/TPMS-Designer |

Marching cubes, used to turn a level set into a triangle mesh: William E. Lorensen and Harvey E. Cline, “Marching cubes: A high resolution 3D surface construction algorithm,” *SIGGRAPH* 1987. The implementation is scikit-image’s, under BSD.

Grading a gyroid’s wall thickness from a density field is a crude cousin of de-homogenization, not the method itself. The papers to read before claiming more are:

- Olivier Pantz and Karim Trabelsi, “A post-treatment of the homogenization method for shape optimization,” *SIAM Journal on Control and Optimization* 47 (2008).
- Jeroen P. Groen and Ole Sigmund, “Homogenization-based topology optimization for high-resolution manufacturable microstructures,” *IJNME* 113 (2018). https://doi.org/10.1002/nme.5575

`docs/DESIGN.md` says plainly that the bridge’s graded gyroid is a geometric map, not that projection.

## Designs this project is in conversation with

These are objects, not code. The point of listing them is to be honest about what “a topology-optimized chair” already means, and where a high-school project should not pretend to arrive first.

- **Bone Chair and Bone Chaise**, Joris Laarman, 2006. Aluminum furniture grown with topology-optimization software that Lothar Harzheim and Adam Opel had developed for an engine mount. The chaise is in the collections of MoMA and the Rijksmuseum, among others. https://www.jorislaarman.com/work/bone-chair/
- **MX3D Bridge**, Joris Laarman Lab with MX3D and Autodesk, printed in stainless steel and installed in Amsterdam. A process piece as much as a structural one: the robot, the permits, and the canal wall were part of the design. https://www.jorislaarman.com/work/mx3d-bridge/
- **Elbo chair**, Arthur Harsuvanakit and Brittany Presten, Autodesk, 2016. A production-looking chair from Autodesk’s generative-design tools (the Dreamcatcher / generative-design line), often described as the first chair designed that way inside that software. Search “Autodesk Elbo chair” if the campaign URL has moved; a contemporary report is Dezeen, 16 August 2016.
- **A.I. chair**, Philippe Starck with Kartell and Autodesk, 2019. Marketed as the first production chair designed with artificial intelligence. The interesting argument is not the slogan; it is that a manufacturer put a generated form into a mold. Search “Kartell A.I. Starck”; Dezeen covered the launch in April 2019.
- **Nervous System** (Jessica Rosenkrantz and Jesse Louis-Rosenberg). Hyphae, Kinematics, and Floraform are generative products with a public explanation of the algorithm, which is the standard this repository is trying to meet. https://n-e-r-v-o-u-s.com/projects/sets/hyphae/ and https://n-e-r-v-o-u-s.com/projects/albums/kinematics/
- **Zaha Hadid Architects**, and in particular the exoskeleton of the Morpheus Hotel at City of Dreams, Macau (with Buro Happold and others): a free-form structural lattice at architectural scale, not a SIMP benchmark, and not something a voxel solver on a laptop reproduces. https://www.zaha-hadid.com/architecture/city-of-dreams-hotel-tower-cotai-macau/

## What this repository is for, given that list

Laarman, Autodesk, Starck, Nervous System, and Zaha Hadid Architects already showed that a solver can propose a chair or a span. The gap this project can actually fill, as a student portfolio, is narrower and more checkable:

1. A solver whose MBB compliance matches a published figure, with the test in CI.
2. The same code path applied to three objects, each with a conventional baseline on the same mesh.
3. An explicit statement that the numbers are simulations, plus a protocol for the load test that has not been done.

That is the round-1 claim. It is not a claim of a new optimization method.
