# Lamp, round 4: the shade on the binary stand

Script: [`examples/surfaces/lamp_round4_fit.py`](../../examples/surfaces/lamp_round4_fit.py). Numbers: [`round4_lamp_fit.json`](round4_lamp_fit.json). This is a geometry check of two STL files. Nothing was printed, fitted, or measured.

## What changed from round 3

Round 3 ([`round3.md`](round3.md), “Lamp assembly”) did two things this round replaces:

1. It used the stand density at threshold **0.3** (992 solid elements). The stand that the portfolio reports, with its compliance, its baseline ratio of 4.930, and its buckling factor of 2494, is the **0.5** binary field (904 solid elements). Its printable mesh is [`models/lamp_stand_only_scale.stl`](../../models/lamp_stand_only_scale.stl). That is the stand used here.
2. It measured the farthest **element center** in the socket and assumed the shade's z = 0 sits on the top of the stand. An element extends half a pitch (2.67 mm) past its center in x and y, and the socket is an open tube with no stop, so nothing holds the shade at that height.

Here both parts are the meshes that would be printed. Each is cut by horizontal planes every 0.05 mm. At each height, r_stand is the largest radius of the stand's section and r_bore is the smallest radius of the shade's section. Because the bore is a circle, the parts are clear of each other at a height exactly when r_stand < r_bore there. The shade is lowered along the axis in 0.05 mm steps until the first height where that fails.

## Result

| Quantity | Value |
| --- | ---: |
| Stand mesh height (base to top) | 159.51 mm |
| Bore radius on the shade mesh, min / median / max in the socket | 15.26 / 15.26 / 15.95 mm (nominal 15.5) |
| Round-3 placement (shade z = 0 on the stand top, 157.09 mm): smallest radial gap | 2.11 mm, no contact |
| Where the shade comes to rest: shade z = 0 at | 153.02 mm, **4.07 mm** below the stand top |
| First contact on the stand | z = 144.38 mm, the shoulder where the stand widens |
| Stand length inside the socket at rest | 12.95 mm |
| Radial play in the socket above the shoulder, min / median / max | 0.02 / 2.09 / 2.12 mm |

The shade does not rest on the top of the stand. It slides 4.07 mm down and the bottom edge of the socket lands on the shoulder at z ≈ 144.4 mm, where the stand's section first grows to the bore radius. Above that shoulder the stand's widest section is about 13.2 mm from the axis, so there is about 2.1 mm of radial play, and the shade can rock on the shoulder. The 0.02 mm minimum is the contact itself at the 0.05 mm drop step.

At rest there is no interference anywhere: the stand's section is inside the bore at every height in the overlap, and the stand top (157.09 mm) sits inside the shade above the socket, where the shade is open.

![Socket profile and seated assembly](figures/lamp_fit_round4.png)

The figure is matplotlib. The left panel is the two radius profiles from the mesh sections. The right panel is the seated assembly with the front quarter of the triangles removed. It is not a render and not a photograph.

## Files

- [`examples/surfaces/lamp_round4_stand.stl`](../../examples/surfaces/lamp_round4_stand.stl): the binary stand, moved so its axis is x = y = 0. Same triangles as `models/lamp_stand_only_scale.stl`.
- [`examples/surfaces/gyroid_shade_finished.stl`](../../examples/surfaces/gyroid_shade_finished.stl): the shade, unchanged. Translate it by z = 153.02 mm to seat it.
- [`examples/surfaces/lamp_round4_assembly.stl`](../../examples/surfaces/lamp_round4_assembly.stl): both parts at the rest position. Two separate bodies in one file, for viewing. It is not one printable solid.

## What this does not settle

- Tolerances. Printed bores usually come out smaller and printed pegs larger than the file. The 2.1 mm play and the shoulder seat are file geometry. TODO(Dresden): the printer and slicer settings, and a caliper check of a printed socket, once a part exists.
- Whether 2.1 mm of play is acceptable is a design decision. A bore near 13.5 mm would cut the play above the shoulder to about 0.3 mm; the shade would still come to rest on the shoulder. That would change the shade's socket and was not done here.
- The shade's weight, the bulb, and the cable are not modeled. Nothing here is a load on the stand.
- Light is only rendered, not measured; see the next section.

## Glow render (Cycles)

![Cycles render of the seated lamp](figures/lamp_glow.png)

A Cycles path-traced render of the two STL files above, with the shade at the rest height found here (z = 153.02 mm). Script: [`scripts/render_lamp_glow_cycles.py`](../../scripts/render_lamp_glow_cycles.py); settings: [`figures/lamp_glow.json`](figures/lamp_glow.json). It replaces the round-3 matplotlib schematic, now `figures/lamp_glow_schematic.png`.

What the picture assumes, so it is not read as more than it is:

- The bulb is a sphere of radius 4 mm on the axis at 18% of the shade height, the bulb position of the ray-count transmission study. Its size, color, and power are assumptions, and the exposure was chosen for a readable picture. Nothing here is in lumens or lux.
- Both parts are opaque, diffuse PLA-white. Light leaves the shade only through its openings, directly or after bouncing off the gyroid walls. Printed PLA is somewhat translucent, so a print would glow more evenly than this.
- A dark floor and a back wall catch the escaping light. Some light also leaks down through the 2.1 mm play in the socket and lights the top of the stand.

It is a render of files, not a photograph of a print. TODO(Dresden): a photograph of the printed lamp, lit, labeled as a photograph, once one exists.

