# Load-test protocol

A plan for testing **scale models** after they are printed. No test in this file has been performed. The CSV files in `testing/templates/` are headers without measurements. Do not fill them with expected numbers from the simulation and call them data.

The simulation the measurements will be compared to is `results/summary.json`. Read `docs/DESIGN.md` section 7 before comparing a single Newton.

## What you are and are not testing

You are testing whether a small printed object, loaded in a way that resembles the finite-element supports, is stiffer than the conventional print of the same nominal volume, and where it breaks.

You are not testing a full-size chair, a lamp in a house, or a pedestrian bridge. The full-size STL files are scaled geometry. They have not been checked for buckling, fatigue, connections, or code loads. Do not sit on the chair print. Do not stand on the bridge print. Do not hang the lamp print from a ceiling.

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
