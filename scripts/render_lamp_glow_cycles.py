"""Cycles path-traced glow of the seated lamp. Invoked as:

    blender -b -P scripts/render_lamp_glow_cycles.py -- --root /path/to/repo [--samples 512]

Replaces the matplotlib schematic that used to be docs/surfaces/figures/lamp_glow.png.

Scene, every choice stated so the picture is not read as more than it is:

- Geometry: examples/surfaces/lamp_round4_stand.stl (the 0.5-threshold binary
  stand, axis at x = y = 0) and examples/surfaces/gyroid_shade_finished.stl,
  raised to the rest height measured in docs/surfaces/round4_lamp_fit.json.
- Light: one spherical emitter of radius 4 mm on the axis at 18% of the shade
  height above the shade's z = 0, the bulb position used by the ray-count
  transmission study (surfaces/lamp.py). The bulb size and power are
  assumptions; the exposure is set for a readable picture, not photometry.
- Materials: both parts opaque, diffuse-dominant warm white (no transmission,
  no subsurface). Light leaves the shade only through its openings, by
  direct paths or by bouncing off the gyroid walls. Real PLA is somewhat
  translucent, so a print would glow more evenly than this.
- A dark floor and a back wall catch the light that escapes. The world is
  nearly black.

Not a photograph, not a measurement, not a print.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import bpy
from mathutils import Vector

MM = 0.001  # Blender units are meters; the STL files are millimeters.


def _args() -> dict:
    argv = sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else []
    out = {"root": Path(".").resolve(), "samples": 512, "width": 1200, "height": 1600, "out": None, "device": "CPU"}
    for i, a in enumerate(argv):
        if a == "--root":
            out["root"] = Path(argv[i + 1]).resolve()
        elif a == "--samples":
            out["samples"] = int(argv[i + 1])
        elif a == "--width":
            out["width"] = int(argv[i + 1])
        elif a == "--height":
            out["height"] = int(argv[i + 1])
        elif a == "--device":
            out["device"] = argv[i + 1].upper()
        elif a == "--out":
            out["out"] = Path(argv[i + 1]).resolve()
    return out


def _clear() -> None:
    bpy.ops.wm.read_factory_settings(use_empty=True)


def _import(path: Path, name: str):
    before = set(bpy.data.objects)
    bpy.ops.wm.stl_import(filepath=str(path))
    obj = [o for o in bpy.data.objects if o not in before][0]
    obj.name = name
    obj.scale = (MM, MM, MM)
    for poly in obj.data.polygons:
        poly.use_smooth = True
    return obj


def _material(name: str, color, roughness=0.6):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes["Principled BSDF"]
    bsdf.inputs["Base Color"].default_value = color
    bsdf.inputs["Roughness"].default_value = roughness
    for key in ("Transmission Weight", "Transmission"):
        if key in bsdf.inputs:
            bsdf.inputs[key].default_value = 0.0
    for key in ("Subsurface Weight", "Subsurface"):
        if key in bsdf.inputs:
            bsdf.inputs[key].default_value = 0.0
    return mat


def _emitter(name: str, location: Vector, radius_m: float, strength: float):
    bpy.ops.mesh.primitive_uv_sphere_add(radius=radius_m, location=location, segments=48, ring_count=24)
    obj = bpy.context.active_object
    obj.name = name
    mat = bpy.data.materials.new(name + "Mat")
    mat.use_nodes = True
    nodes, links = mat.node_tree.nodes, mat.node_tree.links
    nodes.clear()
    out = nodes.new("ShaderNodeOutputMaterial")
    em = nodes.new("ShaderNodeEmission")
    em.inputs["Color"].default_value = (1.0, 0.78, 0.52, 1.0)  # warm, about 2700 K by eye
    em.inputs["Strength"].default_value = strength
    links.new(em.outputs["Emission"], out.inputs["Surface"])
    obj.data.materials.append(mat)
    return obj


def _plane(name: str, size: float, location, rotation, color):
    bpy.ops.mesh.primitive_plane_add(size=size, location=location, rotation=rotation)
    obj = bpy.context.active_object
    obj.name = name
    obj.data.materials.append(_material(name + "Mat", color, roughness=0.85))
    return obj


def main() -> None:
    a = _args()
    root = a["root"]
    fit = json.loads((root / "docs" / "surfaces" / "round4_lamp_fit.json").read_text())
    seat_z = float(fit["seated"]["shade_z0_at_stand_mm"])
    stand_bottom = float(fit["stand_top_mm"]) - float(fit["stand_height_mm"])
    shade_height = 60.0  # ShadeSpec.height in examples/surfaces/measure_round3.py
    bulb_z = seat_z + 0.18 * shade_height

    _clear()
    scene = bpy.context.scene
    scene.render.engine = "CYCLES"
    scene.cycles.device = "CPU"
    if a["device"] == "GPU":
        prefs = bpy.context.preferences.addons["cycles"].preferences
        prefs.compute_device_type = "METAL"
        prefs.get_devices()
        for dev in prefs.devices:
            dev.use = True
        scene.cycles.device = "GPU"
    print("device", scene.cycles.device, flush=True)
    scene.cycles.samples = a["samples"]
    scene.cycles.use_denoising = True
    scene.cycles.max_bounces = 12
    scene.cycles.diffuse_bounces = 6
    scene.render.resolution_x = a["width"]
    scene.render.resolution_y = a["height"]
    scene.view_settings.view_transform = "AgX" if "AgX" in [v.identifier for v in type(scene.view_settings).bl_rna.properties["view_transform"].enum_items] else "Filmic"
    scene.view_settings.exposure = 0.0

    world = bpy.data.worlds.new("World")
    scene.world = world
    world.use_nodes = True
    world.node_tree.nodes["Background"].inputs[0].default_value = (0.02, 0.02, 0.025, 1.0)
    world.node_tree.nodes["Background"].inputs[1].default_value = 0.15

    print("importing meshes", flush=True)
    stand = _import(root / "examples" / "surfaces" / "lamp_round4_stand.stl", "Stand")
    shade = _import(root / "examples" / "surfaces" / "gyroid_shade_finished.stl", "Shade")
    shade.location = (0.0, 0.0, seat_z * MM)
    pla = (0.86, 0.83, 0.78, 1.0)
    stand.data.materials.append(_material("StandPLA", pla))
    shade.data.materials.append(_material("ShadePLA", pla))

    _emitter("Bulb", Vector((0.0, 0.0, bulb_z * MM)), 4.0 * MM, strength=900.0)
    floor_z = stand_bottom * MM
    _plane("Floor", 2.0, (0, 0, floor_z), (0, 0, 0), (0.18, 0.17, 0.16, 1.0))
    _plane("Wall", 2.0, (0.0, 0.14, floor_z + 1.0), (math.radians(90), 0, 0), (0.20, 0.19, 0.18, 1.0))

    cam_data = bpy.data.cameras.new("Camera")
    cam_data.lens = 60
    cam = bpy.data.objects.new("Camera", cam_data)
    scene.collection.objects.link(cam)
    top = seat_z + shade_height
    target = Vector((0.0, 0.0, 0.5 * (stand_bottom + top) * MM))
    cam.location = Vector((-0.28, -0.62, (top + 40.0) * MM))
    direction = target - cam.location
    cam.rotation_euler = direction.to_track_quat("-Z", "Y").to_euler()
    scene.camera = cam

    out = a["out"] or (root / "docs" / "surfaces" / "figures" / "lamp_glow.png")
    out.parent.mkdir(parents=True, exist_ok=True)
    scene.render.filepath = str(out)
    print("rendering", flush=True)
    bpy.ops.render.render(write_still=True)
    meta = {
        "label": "Cycles path-traced render of the STL files; not a photograph, not photometric",
        "blender": bpy.app.version_string,
        "device": scene.cycles.device,
        "samples": scene.cycles.samples,
        "denoised": True,
        "resolution": [scene.render.resolution_x, scene.render.resolution_y],
        "shade_z0_mm": seat_z,
        "bulb": {"z_mm": bulb_z, "radius_mm": 4.0, "emission_strength": 900.0, "note": "assumed size and power"},
        "materials": "opaque diffuse-dominant PLA white, no transmission, no subsurface",
        "files": ["examples/surfaces/lamp_round4_stand.stl", "examples/surfaces/gyroid_shade_finished.stl"],
    }
    out.with_suffix(".json").write_text(json.dumps(meta, indent=2))
    print("wrote", out)


if __name__ == "__main__":
    main()
