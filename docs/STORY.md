# Story — draft for Dresden to rewrite

This is a scaffold, not a personal essay. It is written so the facts stay true if sentences move. Anything that would require a memory, a feeling, a place, or a person is marked `TODO(Dresden)`. Do not file those blanks with invented detail. Admissions readers notice a polished paragraph that could not have happened.

## The sentence the project can already say

Form Follows Force is a small open-source solver that places material only where a stated load needs it, then turns that density into a mesh you could print: a chair frame, a lamp, and a scale model of a pedestrian bridge, each compared with a conventional shape on the same finite-element mesh. The comparisons are simulations. Nothing has been printed or stood on yet.

## Why this, as a subject — fill in the motive

TODO(Dresden): one paragraph in your own words on why a chair, a lamp, and a bridge, rather than another MBB-beam screenshot. Possible true ingredients, only if they are true for you: a math course where you liked optimization or linear algebra; a design program you are applying to (USC Iovine and Young, Cornell DEA, MIT’s maker portfolio) and what their prompts actually ask this year; something you have already built, drawn, or printed. If you have not printed anything, say that. The repository already does.

TODO(Dresden): school, city, and grade, if you want them in a public README. They are not required for the code to be honest, and you may prefer to leave them out of the GitHub repo and put them only in the application.

## What was actually hard

The hard part was not “using AI to design a chair.” People have done that, and the prior-art note names them: Laarman’s Bone Chair, the Autodesk Elbo chair, Starck and Kartell’s A.I. chair, the MX3D bridge. The hard part was making a solver that agrees with a published number, and then refusing to treat a pretty mesh as evidence.

The published number is the half MBB beam in Andreassen, Clausen, Schevenels, Lazarov, and Sigmund (2011), Figure 3. Sixty by twenty elements, half the volume, penalty 3, filter radius 2.4. Their sensitivity-filter compliance is 216.81. Their density-filter compliance is 233.71. This code’s printed compliances are in `results/benchmarks.json`, and `tests/test_solver.py` fails if they drift by more than 0.05. That test is the part worth telling a math department about. The picture of the beam is the part worth showing a design school, because the picture is the classical truss and not a tuned screenshot.

The chair, lamp, and bridge use the same loop. They add passive regions (a person-shaped void, a deck that is not allowed to disappear, a taper) and a second load case (leaning, a bump, a crowd standing off-center). A second load case is a small idea with a large effect: a structure optimized for one perfect load is a structure that fails the next load. The design-genome sheet is the same point drawn as a grid of volume fractions and filter radii. There is no single chair. There is a family, and the family is the design.

## What is not true, so it cannot go in the essay

- No physical prototype has been built in this round.
- No one has load-tested a print. The protocol in `docs/LOAD_TEST_PROTOCOL.md` is a plan, and the CSV files are headers.
- No user, teacher, or visitor has given a quote that can be attributed. TODO(Dresden): if a teacher does respond, quote them only with permission, and keep the date.
- The project has not won an award.
- The stiffness ratios in `results/SUMMARY.md` are not “percent saved in the real world.” They are baseline compliance divided by optimized compliance inside a specific linear model. `docs/DESIGN.md` says what would change them.
- The full-size STL files are scaled copies of the scale meshes. They were not optimized at full scale, and they are not safe to build as furniture or as a bridge.

## A paragraph you might start from

TODO(Dresden): rewrite this in the first person only after you have read `docs/DESIGN.md` far enough to defend one equation. A draft you can throw away:

> I wanted a project that a design school and a math department could both grade. The design part is three objects that use less material for a stated load than a rectangular frame, a straight column, and a simple truss, on the same mesh. The math part is a finite-element loop — SIMP, a density filter, an optimality-criteria update — checked against a beam whose compliance was published in 2011. I have not printed the models yet. The next step is the load test in the protocol: a luggage scale, a bucket, and a dial indicator, on the scale models only, with the simulation beside the measurements instead of instead of them.

## Credit

The solver was written for this repository from the published formulation. The DTU MATLAB sources are all-rights-reserved and are not included. Permissive projects that were read and not copied are listed in `docs/PRIOR_ART.md`. TODO(Dresden): if you change the code, say what you changed. If someone else helps, name them.

## Applications this draft is aimed at

TODO(Dresden): read the current prompts before you attach anything.

- USC Iovine and Young Academy. Confirm this year’s portfolio questions. A useful submission is probably the poster, three renders, and a short note on the simulation-versus-test gap, not the whole repository dumped into a PDF.
- Cornell Department of Design and Environmental Analysis, or whichever Cornell design path you are actually using. Confirm the name of the program and the portfolio rules.
- MIT maker portfolio. Confirm the current maker-portfolio instructions. Lead with the object and the decision, and put the MBB test in a caption so it does not look like a claim that the chair was load-tested.

Do not describe this repository as a completed product, a startup, or a structural design for a real bridge.
