# How the project maps onto the applications

A working note, assembled on 5 December 2026 from the official pages linked below. It is not an essay and not in Dresden's voice. Every policy line must be re-checked on the official page in the application year: pages change, and a summary here is not a rule.

The priority Dresden set: **MIT first**, the other applications kept in view, Stanford considered with the limit noted below.

## MIT: the Maker Portfolio

What the official pages say (consulted 5 December 2026):

- Creative portfolios are optional, and MIT says to submit one only for work that is significant to the applicant and relevant to the application. [Creative portfolios](https://mitadmissions.org/apply/firstyear/portfolios-additional-material/)
- The Maker Portfolio is submitted through SlideRoom and reviewed by a board of MIT faculty and alumni with maker experience. It is for engineering or crafting projects of the applicant's own design and making. MIT also asks for significant experience in the kind of project submitted. [Creative portfolios](https://mitadmissions.org/apply/firstyear/portfolios-additional-material/)
- The deadline is the same as the application round's. SlideRoom charges a fee per portfolio, with a waiver process. [Same page](https://mitadmissions.org/apply/firstyear/portfolios-additional-material/); [FAQ](https://mitadmissions.org/help/faq/supplemental-materials/)
- TODO(Dresden): open the SlideRoom form for the current year and copy its actual limits (video length, number of items, description length) into this file. An older MIT blog post gave a two-minute video limit; do not rely on it.

The board looks for work the applicant designed and made. What the repository can show it, and what it cannot:

| A reviewer might ask | Where the answer is | Status |
| --- | --- | --- |
| Is the solver right? | MBB benchmark to the printed digit, `tests/test_solver.py`; cantilever and Euler checks for the steel plate in `tests/test_fabrication.py` | Done, simulation |
| Are the comparisons fair? | Equal material everywhere, residuals reported, the perforated-baseline finding in the ledger | Done, simulation |
| Did anything go wrong? | "Where it lost" in the README; round 5's mesh-refinement correction in `docs/FABRICATION.md` | Done |
| Can it be made? | Round 5: laser-cuttable steel side plates, DXF cut files, a parts list, no welds (`docs/FABRICATION.md`) | Side-plate file ready for a test piece; a cross-brace is designed and hand-checked; panels pass a beam and plate check; **nothing has been cut** |
| Was it made and tested? | `docs/LOAD_TEST_PROTOCOL.md`, the full-size section included | **Not yet. This is the gap that matters most for a maker portfolio.** |

The single step that changes the MIT case most is physical. Have one side plate cut from `models/fab_chair/side_plate.dxf` and test it on its own, in its own plane, as the protocol's first step describes. Then plot the measured deflection against the simulated one, whether or not they agree. The whole chair comes after the side plate test (`docs/FABRICATION.md`). Online laser-cutting services quote from an uploaded DXF. Getting a quote, ordering, assembling and testing are Dresden's to do, not something to write about as done.

TODO(Dresden): photographs and video of the cutting, assembly and test, taken by you. A render is not a substitute, and every render in this repository is labeled as one.

## Stanford

What the official pages say (consulted 5 December 2026, page dated 3 December 2026):

- First-year applicants may submit an optional Arts Portfolio in one of four areas only: Art Practice, Dance, Music, or Theater and Performance Studies. Reviews are at the admission office's and arts faculty's discretion. [Stanford arts portfolio](https://admission.stanford.edu/apply/first-year/arts.html)
- The pages list no maker, engineering or research supplement. Arts portfolio materials are accepted only through the official arts portfolio upload in the Stanford portal, not by mail, email or another platform. [Same page](https://admission.stanford.edu/apply/first-year/arts.html)
- An applicant who submits an arts portfolio must file the Common Application by the earlier date listed. The listed dates are Restrictive Early Action: application 15 October, arts materials 20 October; Regular Decision: application 5 December, arts materials 10 December. [First-year applicants](https://admission.stanford.edu/apply/first-year/)

So for Stanford this project would enter through the application itself: activities, the short answers and essays, and recommendations. Dresden has noted that the arts portfolio may not be the right route. This repository cannot supply that text and does not try to.

TODO(Dresden): decide whether any Stanford answer mentions this project, and write it yourself.

## Design programs

`docs/STORY.md` already lists USC Iovine and Young and Cornell's design programs. For those, the design decision is the missing piece: which chair, and why (`TODO(Dresden)` in `docs/ROADMAP.md`). Round 5 adds a second decision. The steel chair's straight-member version was a choice to trade some stiffness for a part a laser cutter can make. Whether that trade looks right is a design judgment, not a solver output.

## What not to write anywhere

The list in `docs/STORY.md` ("What is not true") still holds. For round 5 add:

- The steel chair has not been cut, assembled, sat on or tested. As drawn it is not finished: its cross-brace and panels are hand and plate checks, not 3-D analysis, and its tipping margin (12% by statics) has not been measured.
- It has not been tested to EN 12520. The load magnitudes (seat 1300 N with back 450 N; seat front edge 1300 N) are EN 12520 values as quoted in two public laboratory test reports, TÜV SÜD (Shanghai) 70.404.25.11641.01 (2025) and SGS SDHL1603002667FT (2016), not read from a purchased copy of the standard. The margins (yield factor ≥ 2, bar buckling ≥ 3) were chosen in this repository, and the standard does not set them.
- The material values are nominal S235, not coupon tests.
- A free chair tips backwards under the full seat + back load at about 506 N of back force against 450 N, by statics (467 N before round 5d added a heel to the rear foot).
- The side plate in the cut file is not the optimizer's plate as it came out. Round 5e found that plate failing when loaded through its bolts and under the EN 1728 leg forward load, and reinforced it (thicker legs, larger fillets, 2.03 kg instead of 1.64 kg). Describe the reinforcement as a correction found by simulation, not as part of the optimized design.
- The parts list has no prices, because no quote has been requested.
