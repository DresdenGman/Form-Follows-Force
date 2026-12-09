# Roadmap

Round 1 is a solver, three design studies, meshes, renders, a site, and a test plan. Rounds 2 and 3 (merged) raised the 3-D resolution, added robust projection, the binary bone chair, datasheet units, buckling as a post-check, the rimmed gyroid shade, and periodic homogenization. Round 4 (in progress) is the finer bone chair in `docs/DESIGN.md` §7d and the shade-on-stand mesh check (`docs/surfaces/round4_lamp_fit.md`, in its own pull request). The headings below were first written as “round 2–5”; they are now named by topic so they do not collide with the merged rounds. Later work should change one thing at a time and re-run `fff portfolio` so the numbers move in the open.

## Resolution and a print

- Done in rounds 2–4: the bone chair is 48×32×64 (round 4) and the bridge 80×16×24, with wall-clock time and degrees of freedom recorded in `results/`.
- Print the scale rib chair, the lamp, and the bridge in PLA. Fill `testing/templates/specimen_inventory.csv` with measured mass and caliper dimensions. Photograph the prints. Those photographs do not exist yet.
- Run the load protocol on at least the rib chair and the bridge model. Plot measured load-deflection against the simulated slope, and write the mismatch down. A mismatch is a result.
- TODO(Dresden): name the printer, the filament brand, and the layer height you actually use. Do not copy a datasheet modulus into the paper as if it were measured.

## Mechanics the linear model ignores

- Done as a post-check (rounds 2–4): linear buckling factors for the lamp stand, the bridge, and both bone chairs. Still open: buckling as a constraint inside the optimizer.
- A real contact load (a patch the width of a pelvis, a patch the width of a shoe) instead of forces on a layer of nodes.
- Self-weight as a design-dependent load, with the correct sensitivity, or an explicit statement that self-weight was only reanalyzed.
- One unstructured-mesh run, probably in scikit-fem or FEniCSx, of the rib-chair profile, to see how much of the compliance is the voxel stair-step.

## The skeletal chair (round 4)

Round 4 raised the resolution, kept the physical filter radius, and dropped the dilation; the binary compliance stays below the intermediate one with no dilation (`docs/DESIGN.md` §7d). Done since: the equal-volume run (round 4's method at round 3's volume is 1.89 times as compliant under the sit load, so at equal material the thick round-3 frame is stiffer) and Blender stills of all chairs (`media/renders/chair_bone_round3_vs_round4.png`). Open: the author's choice of which chair is the reported one; a baseline that is thinned rather than perforated by the trim, for all four designs (the current ratios are bracketed in `results/chair_baseline_untrimmed_check.json` and `results/baseline_untrimmed_check_bridge_lamp.json`; the lamp's bracket, 1.60 to 5.33, is the widest); and isolating the backrest panel and passive-void rounding, which make the two runs slightly different problems.

## The steel chair (round 5)

Done (`docs/FABRICATION.md`): a full-size side plate optimized under the EN 12520 load magnitudes (from two named public test reports), turned into straight laser-cuttable bars at equal area, analyzed as S235 plate, with mesh refinement, braced bar buckling along whole skeleton paths, a sway check, a tipping check, DXF cut files, folded tray panels with a beam hand check, a parts list and cost proxies. Without a brace the sway check fails (factor about 1.41 against 3); the cross-brace of round 5b fixes that on paper. The chair as drawn is still not finished (no shop bend table, nothing cut). Round 5e checked the joints and the plate loaded through them, and reinforced the plate. Open, in the order that matters:

- ~~Design the cross-brace.~~ Done in round 5b: a laser-cut 4 mm X under the back of the seat, bolted to the rear feet and the seat tray, hand-checked under the EN 1728 leg sideways load (lowest factor 3.37). Open: a test of its bolt slip, and an FE model of plates, tray and brace together.
- ~~The plates under the other EN 1728 static tests.~~ Done in round 5e: the leg forward load, with the plate loaded through its bolt holes, standing clamped or on a floor with one foot free. The plate as cut from the optimizer failed (yield factor 0.91 at the front leg, 1.20 at the post corner); the reinforced plate (30 mm post fillet, 28 mm legs, 20 mm fillets, 2.03 kg) scores 2.34. In the leg sideways test the plates see only the 1000 N seat load in their plane. Open: the stop positions in the real test, from a copy of EN 1728.
- ~~Bolted joints.~~ Done in round 5e: EN 1993-1-8 shear, bearing and slip of the M6 bolts (lowest factor 3.1, slip of the preloaded seat bolts), the preload torque, the brace's vertical compatibility (its top holes are now slots), and the bend-deduction tolerance (1 mm per bend). Open: measured preload and slip.
- **Cut one side plate and test it in its own plane** (first test in `docs/LOAD_TEST_PROTOCOL.md`). Compare the dial-gauge readings with `production.test_predictions`. This needs no brace and no panels, and it is the next real result for the whole project and the most important item for a maker portfolio (`docs/APPLICATION_FIT.md`). TODO(Dresden): this is physical work only you can do; record the supplier, date and photographs yourself.
- ~~Rear feet and tipping.~~ Done in round 5d: a 10 mm heel carries the rear foot to the back of the plate, and a free chair now tips at about 503 N of back load with the full seat load (was 467 N); 506 N at the round 5e mass of 16.5 kg. Open: the measured tipping force, and a sitter's real seat-load position.
- ~~The panels' webs.~~ Done in round 5c: a plate model showed the 2 mm seat web would yield under the seat pad; a rib was studied and dropped (it rolls on one bolt per end); the seat panel is 4 mm and the back 2.5 mm. Open: the flanges as plates and the bend deduction from the shop that bends them.
- A 3-D check of racking and sideways stability: two plates, two panels, the brace, the bolts as springs.
- Put the leg forward load and the bolt-hole load paths into the optimization itself, so the optimizer does not need the round 5e reinforcement afterwards.
- Optimize the plate *for* the cutter: straight members as a constraint inside the optimizer (or a member-based layout optimization), not as a post-processing step. Out-of-plane buckling belongs in that constraint, since the 2-D optimizer is what made the rear leg long and narrow.
- Replace the raster-traced outline with exact vector geometry (bar rectangles, unions, true arcs).
- Check the load magnitudes against a purchased copy of EN 12520.

## Lattices that carry a proven fraction of the load

- Done in round 4 for the bridge (`docs/surfaces/round4_bridge.md`): uniform gyroid, stress-graded gyroid and graded grid in the members, resolved at 0.75 mm, at equal solid voxel count, under the three bridge load cases. Solid members were stiffest; the best lattice was 1.38 times as compliant. `bridge_graded_gyroid_scale` from round 1 is still a geometric variant only. Still open: an oriented (stress-aligned) lattice, a solid skin, and a lattice buckling check.
- A Schwarz P and a diamond shade next to the gyroid, same envelope, same volume fraction, same coupon test.
- Minimum printable wall thickness as a constraint inside the optimizer, not only as a filter radius chosen by eye.

## The part that is design, not mechanics

- A design-genome page that is the portfolio, not an appendix: fifteen chairs, the load case that produced each, and a sentence on which one you would actually sit in and why.
- TODO(Dresden): a drawing or a physical model of the chair you prefer, even if the solver likes a different one. The preference is the design decision. Record it as yours.
- Color, assembly, and how two side frames join the seat web. The current meshes are single shells. A print may need a split.

## Deliberately not on the roadmap

- Claiming a new optimization algorithm.
- A full-scale bridge, a chair that is safe to sit in, or a medical device.
- Any sentence that sounds like a user quote, a prize, or a measured percentage until the corresponding file exists in `testing/` or `results/`.
