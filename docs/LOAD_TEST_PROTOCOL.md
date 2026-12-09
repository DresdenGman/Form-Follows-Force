# Load-test protocol

A plan for testing **scale models** after they are printed. No test in this file has been performed. The CSV files in `testing/templates/` are headers without measurements. Do not fill them with expected numbers from the simulation and call them data.

The simulation the measurements will be compared to is `results/summary.json`. Read `docs/DESIGN.md` section 7 before comparing a single Newton.

## What you are and are not testing

You are testing whether a small printed object, loaded in a way that resembles the finite-element supports, is stiffer than the conventional print of the same nominal volume, and where it breaks.

You are not testing a full-size chair, a lamp in a house, or a pedestrian bridge. The full-size STL files are scaled geometry. They have not been checked for buckling, fatigue, connections, or code loads. Do not sit on the chair print. Do not stand on the bridge print. Do not hang the lamp print from a ceiling. The one exception is the round-5 steel chair, which has its own full-size section below. It is a different object, not a scaled-up print.

## Models to print

Print the `*_scale.stl` files, not the `*_full.stl` files.

| File | What it is | Suggested first print |
| --- | --- | --- |
| `models/chair_rib_scale.stl` | Two side frames and webs from the 2-D optimization | Yes |
| `models/chair_rib_baseline_scale.stl` | Rectangular frame at matched solid volume | Yes, same settings |
| `models/chair_bone_scale.stl` | 3-D optimized chair | Second, if the first prints |
| `models/lamp_scale.stl` | Stand plus gyroid shade | Yes, shade may need support review |
| `models/lamp_baseline_scale.stl` | Straight stand, plain shell | Yes |
| `models/bridge_scale.stl` | Optimized bridge model, span on the order of 240 mm | Yes |
| `models/bridge_baseline_scale.stl` | Truss-like baseline | Yes |
| `models/bridge_graded_gyroid_scale.stl` | Graded lattice webs | Optional; thin walls may not print |

TODO(Dresden): record the printer, the material brand, the nozzle, the layer height, the number of perimeters, and the infill. The structural meshes are already solid shells. Do not add a slicer infill pattern inside a closed void and then compare the mass to the simulation, or you will be testing the slicer.

Use the same material and the same slicer settings for a design and its baseline. Weigh both. If the masses differ by more than a few percent, the volume match in the solver did not survive slicing and you must say so.

## Rig

Cheap and enough for a comparison, not for a material datasheet.

- A stiff table. A piece of plywood on the table if the table itself is soft.
- Supports that match the model: two pads under the chair feet, two pads under the bridge abutments, the lamp base flat on the table. A folded cloth changes the result; write it down if you use one.
- Weights: sealed water bottles, sand in a bucket, or gym plates. Know the mass. A kitchen scale is enough to check a bottle.
- A luggage scale or a hanging scale between the bucket and the model, if you want the force while you load, rather than only the dead weight.
- Deflection: a dial indicator on a magnetic base or a clamp, reading to 0.01 mm if you can borrow one. A ruler is acceptable for the first try if you record the resolution (1 mm is not a 0.2 mm claim).
- A square of plywood or a printed puck to spread the load on the seat or the deck, so you are not balancing a bucket on a single triangle.
- Phone camera on a clamp, aimed at the indicator. The video is the log.

Sketch the setup in the notes column the first time you build it. A photograph of the rig, with no one’s face required, belongs in `testing/photos/` once it exists. That directory is empty on purpose.

## Safety

Printed plastic fails suddenly. PLA can snap and throw a fragment.

- Safety glasses. Closed shoes. Keep your face off the line of the seat and the bridge deck.
- Load from the side, not by leaning over the model.
- Stop at the first crack, the first loud tick, or any deflection that is no longer roughly linear. Do not “see how much it can really hold” on the bridge model.
- A bucket of water is a spill and a slip. Cap the bottles.
- The bridge model is not a step. The chair model is not a seat. The lamp is not a hanging lamp until a separate connection is designed.
- Maximum planned load for the first session: enough to see a measurable elastic slope, not enough to target failure. TODO(Dresden): pick a number after you have held the print, and write it here before you start. A reasonable first ceiling for a ~170 mm PLA chair frame is often a few kilograms, but that sentence is not permission. If the print feels fragile, stop lower.
- Do the test where a dropped weight cannot land on a foot or a pet.
- Wash hands after sanding prints. Ventilate if you sand.

If a model breaks, keep the pieces. The fracture location is the observation worth comparing to the von Mises plot, and the plot is still only a linear simulation with a singular peak under the load.

## Procedure

Do this separately for each optimized model and its baseline.

1. Measure overall length, width, and height with a caliper or a ruler. Record mass. Enter a row in `testing/templates/specimen_inventory.csv`.
2. Seat the model on the supports. Zero the dial indicator on the point you will read: mid-span of the bridge deck, center of the chair seat, top of the lamp stand under the shade. Mark the point with a pencil so the next trial uses it.
3. Apply the load in steps. Example steps, to be edited once you know the print: 0, then small equal increments. Hold each step for 15 seconds. Record load and deflection in `testing/templates/load_test_log.csv`. Unload on the same steps and record the residual deflection.
4. Repeat three times in the elastic range, unloading fully between trials. The first trial often beds the supports in. Report trials 2 and 3, and say that you did.
5. Only if the elastic cycles were boring and the model is still intact, increase toward failure on a separate row, behind the safety glasses, and stop at the first crack. Photograph the crack.
6. Do not test a broken model again and average it in.

## Full-size steel chair (round 5)

Round 5 adds a chair that could be built from laser-cut steel ([`docs/FABRICATION.md`](FABRICATION.md)). If it is cut and assembled, it can be tested at full size with real loads. The scale-model rules above still apply, and so do these:

**Before any load.** Check that every M6 bolt is fitted and tightened, that the plates are flat (not bowed by the cut), and that the chair stands on all four feet without rocking. Write down the sheet supplier, the grade on the mill certificate if there is one, and the measured plate thickness (caliper, three places per plate). The simulation used nominal S235 and the nominal thickness. A thinner plate or a different grade changes the prediction, and that has to be stated.

**Loads.** The simulation used the EN 12520 magnitudes as static loads (sources in `docs/FABRICATION.md`). This protocol is not the EN 12520 test, and passing it is not a certification.

- Seat: up to 1300 N (about 133 kg) of sandbags on a 200 mm wide pad centered at x = 270 mm, measured from the back edge of the side plate (x = 0 in the drawings and the DXF), which is 250 mm forward of the back edge of the rear feet. Build up in steps of about 200 N.
- Back: up to 450 N horizontal, rearward, 300 mm above the seat. Use a strap over a pulley with a hanging weight. Do not push by hand.
- Front edge: up to 1300 N on the front 80 mm of the seat, alone. (The EN 1728 text quoted in the SGS report puts this load 100 mm in from the front edge; the model's 80 mm strip is a simplification.)

**Hold the chair the way the model holds it.** The simulation fixes both feet of each plate against sliding *and* lifting. A floor does neither: under the back load the front feet lift. By statics (`production.rearward_tipping` in the results), a free chair tips backwards at about 41 N of back load when the back is loaded alone, and at about 506 N with the full 1300 N on the seat. So:

1. **For the deflection readings in the table below, bolt or clamp all four feet to a stiff base board** (through the foot, or with a clamp over it). Stops alone prevent sliding, not lifting, and the "Back 450 N" column assumes the front feet are held down. By statics (moments about the rear feet, with the 450 N back load at 750 mm and the chair weight and centre of gravity in `production.rearward_tipping`), the back load alone lifts the front feet with about 640 to 870 N per chair, about 320 to 435 N per plate, depending on where along the rear and front feet the reactions sit (rear: from the heel at the back of the plate to the centre of the rear foot pad; front: anywhere on the front foot pad). Size each front clamp for at least 500 N.
2. **Tipping is a separate check, done without the clamps**, with stops behind the rear feet and the full seat load in place: raise the back load slowly and record the force at which the front feet lift. The prediction is about 506 N. The SGS report's quotation of EN 1728 applies the back force only up to the force that just prevents rearward overturning, with a minimum of 410 N, so this measurement matters. Record whether the chair pivots on the heel (the back edge of the plate) or further forward: a heel that is not flat on the floor moves the pivot forward and lowers the force (467 N with the pivot at the back edge of the foot pad, 20 mm in). A measured value below 410 N would mean the chair needs a longer base than its 500 mm envelope.

**First test: one side plate, in its own plane.** This needs no panels and no brace, and it checks the part that was actually analyzed. Clamp the plate's two feet to a stiff base with the plate standing upright, guided sideways at the seat rail and the top of the back post (two blocks either side, lightly greased, so it cannot fall over but can move in its plane). Hang half of each load on it: 650 N on the seat rail over the same 200 mm pad, then 225 N rearward at the back post. Read the same gauge points as in the table below; the predictions are the same numbers, because they are already per plate. The guides must not carry vertical or in-plane load. Because they hold the plate sideways, the braced buckling factor (3.84 on this load model) applies here, not the sway factor below.

**Fit the cross-brace before any load on the whole chair.** Check its six bolts with the others. Without it, the legs below the seat are not braced out of the plate's plane. As a swaying frame, the sideways buckling factor of the chair under the full seat + back load is only about 2.47 for the reinforced plate of round 5e (`reinforced.summary.sway_buckling` in the results, K = 2 legs; see `docs/FABRICATION.md`). That number is an upper bound, because it assumes the seat panel holds the leg tops against rotation. If the assembled chair has to be loaded without the brace, keep every load at or below 80% of its full value (82.3% would bring the computed factor up to exactly 3). Because 2.47 is an upper bound, this keeps only the computed factor at 3 or more, not necessarily the real one, so watch the legs even below this limit. Fit a temporary diagonal brace (a strap or a clamped bar) between the two plates for anything heavier. A leg bowing sideways is a stop.

**Sideways test (with the brace).** The EN 1728 leg sideways static load, as quoted in the SGS report: 1000 N on the seat, then a horizontal force at seat level, at the middle of one side, towards stops at the two feet on the other side, up to 300 N, in steps. The brace's hand checks put its lowest factor at 3.37 (the tab bending) at the full force. The model gives no sideways deflection to compare with, because bolt slip in the clearance holes will dominate it. Read the sideways movement of the seat with the dial gauge anyway, and record the force at which it starts to move. A tab lifting off its plate, or a bolt sliding, is a stop.

**What to read and what the simulation predicts.** Values from `results/fab_chair.json` → `production.test_predictions`, for each full load applied alone. Displacements of a linear model scale with the load, so at half the load expect half the number.

| Dial gauge at | Direction | Seat 1300 N | Back 450 N | Front edge 1300 N |
| --- | --- | ---: | ---: | ---: |
| Seat rail top, middle (270 mm from the back) | vertical | −0.299 | 0.341 | −0.019 |
| Seat rail top, front (480 mm) | vertical | 0.041 | −0.043 | −0.014 |
| Back post top (800 mm high) | horizontal | 0.971 | −2.739 | 0.033 |

Units are mm, and negative is down or rearward. Each value is the displacement of one plate when the chair carries the full load, so each plate takes half of it. The gauge reads the chair, so it sees both plates and the panels together. The numbers are small (tenths of a millimeter on the seat), so the gauge needs 0.01 mm resolution and a base that does not move with the chair. The bolted joints are not in the model. If the measured deflection is several times the prediction, joint slip is the first suspect, not the plate.

**Assembly: bolts and fit.** Before any load, per `production.joints` in the results:

- The six seat-tray and six back-tray bolts (M6 class 8.8) are preloaded: about 13.5 N·m with a nominal torque coefficient of 0.2. Use the bolt supplier's torque for the actual bolts and lubrication if it differs, and record the value used. Mark a line across each bolt head and the plate, so that slip or loosening shows.
- The cross-brace's two top bolts sit in vertical slots in the brace lip. Tighten them snug only, with locking nuts, and set the bolt in the middle of its slot with the chair unloaded. During the test, check that the lip can slide; a bolt that has run to the end of its slot is a stop. The four bolts at the feet are tightened normally.
- Before bending the panels and the brace, the shop should check its own bend deduction against the assumed one (7.20 mm for 4 mm sheet, 4.50 mm for 2.5 mm). The folded tray must fit between the plates with the 1 mm of clear gap the drawings leave, so the real deduction may exceed the assumed one by at most 1 mm per bend. Measure the formed width over the flanges; a tray that is narrower is shimmed with washers, never pulled in by the bolts.

**Leg forward test (with the brace).** The EN 1728 leg forward static load, as recorded from the SGS report: 1000 N on the seat, then a horizontal force at seat level, forward, at the middle of the seat, up to 400 N, in steps, with stops in front of the front feet (the stop position is an assumption of the model). Predicted: the side plates' lowest yield factor in this test is 2.54 with the rear feet free to slide (3.97 clamped), at the front leg just above the foot; by statics the chair does not tip forward (factor 1.18 before its own weight is counted). Read a dial gauge horizontally at the front of the seat rail if one is available; the model's largest displacement in this case is 0.84 mm per plate, at the top of the back post, so a single reading is a check of stiffness only and is not tabulated.

**Stop criteria.** Stop if you see any visible permanent set after unloading, a bolt slipping (a scratch mark beside the head shows it), a plate or leg bowing sideways, a foot lifting when it should not, or a sound. The side plates at these loads should stay elastic by the simulation's margin (governing yield factor 2.34, loaded through the bolt holes, 0.25 mm mesh; 2.76 on the top-edge model after mesh refinement). The bolts are checked separately (lowest factor 3.1, slip of the preloaded seat bolts). The panels have a beam and a plate check (lowest factor 2.78), not a 3-D analysis. The margin is a prediction, which is exactly what the test checks. Nobody sits on the chair until the static test is done and written up.

**Log.** Use the same `load_test_log.csv`, with `specimen_id` set to `fab_chair_v1` and `load_location` set to `seat`, `back`, `front_edge` or `seat+back`.

TODO(Dresden): the date, the place, who helped, and the photographs. None of these exist yet.

## How to compare with the simulation

The simulation reports nondimensional compliance \(c = \mathbf{F}^\mathsf{T}\mathbf{U}\) with \(E_0 = 1\). A measured stiffness is \(\Delta F / \Delta \delta\) in newtons per millimeter, on a specific print, with a specific modulus you have not measured.

Honest comparisons, in order:

1. **Ranking.** Did the optimized print deflect less than its baseline at the same load and the same mass? That is the claim the project is set up to test. It can fail. If it fails, write that.
2. **Slope shape.** Is the measured load-deflection roughly linear up to the load you stopped at? If it is not, the linear simulation is the wrong model in that range, which is a finding.
3. **Where it broke**, compared with the high-stress region in `media/fields/`. Agreement is interesting. Disagreement is also interesting (supports, layer lines, a void the slicer filled).
4. **A scaled number, only with a measured modulus.** If you later bend a coupon of the same filament and estimate \(E\), you can scale the simulated displacement by \(1/E\) and by the geometric scale. Until that coupon exists, do not publish a predicted millimeter. The formula, for a linear comparison at the same shape and a single load magnitude, is conceptually \(\delta_{\mathrm{real}} \approx \delta_{\mathrm{sim}} \cdot (F_{\mathrm{real}}/F_{\mathrm{sim}}) \cdot (E_{\mathrm{sim}}/E_{\mathrm{real}}) \cdot L_{\mathrm{factor}}\), and every symbol in it has to be defined for that specimen. `docs/DESIGN.md` is the place to check whether the simulated load was one load case or the sum of two.

What would make the comparison invalid, and must be written in the notes if it happens:

- Different slicer infill or wall counts.
- A support pad that does not match the fixed nodes (a chair rocking on two of four feet).
- A load applied far from the simulated patch.
- Large deflection, so the geometry changes while the solver assumed it did not.
- A crack that started at a layer line the continuum model cannot see.

## Afterward

Add the CSV files you filled — not the templates — under `testing/runs/YYYY-MM-DD/`. Add photographs of the rig and of any fracture. Update `results/SUMMARY.md` only by regenerating the simulations; put the measurements in a new `testing/runs/.../README.md` that quotes the simulation numbers and then the measured ones. Do not overwrite a simulated compliance with a measured one.

TODO(Dresden): the first commit that contains a real number from a scale belongs to you, with the date you did the test.
