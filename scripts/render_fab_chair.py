"""Round 5: still of the steel chair designed for laser cutting, Cycles path-traced.

    blender -b -P scripts/render_fab_chair.py -- --root /path/to/repo [--samples 128] [--out file.png]

Renders models/fab_chair/assembly.stl (written by scripts/fab_chair.py): two
side plates extruded from the 1 mm cut geometry, seat and back panels as flat
sheets (their bent flanges are not modeled). Units are millimeters.

A render of the STL in a studio set with an assumed satin powder-coat finish.
Not a photograph: nothing has been cut, bent or assembled.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import bpy
from mathutils import Vector

MM = 0.001


def _args() -> dict:
    argv = sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else []
    out = {"root": Path(".").resolve(), "samples": 128, "width": 1800, "height": 1500, "out": None}
    for i, a in enumerate(argv):
        if a == "--root":
            out["root"] = Path(argv[i + 1]).resolve()
        elif a == "--samples":
            out["samples"] = int(argv[i + 1])
        elif a == "--width":
            out["width"] = int(argv[i + 1])
        elif a == "--height":
            out["height"] = int(argv[i + 1])
        elif a == "--out":
            out["out"] = Path(argv[i + 1]).resolve()
    return out


def _material(name, color, roughness, metallic=0.0, coat=0.0):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes["Principled BSDF"]
    bsdf.inputs["Base Color"].default_value = color
    bsdf.inputs["Roughness"].default_value = roughness
    bsdf.inputs["Metallic"].default_value = metallic
    for key in ("Coat Weight", "Clearcoat"):
        if key in bsdf.inputs:
            bsdf.inputs[key].default_value = coat
            break
    return mat


def _area(name, loc, target, energy, size, color=(1.0, 0.95, 0.88)):
    data = bpy.data.lights.new(name, "AREA")
    data.energy = energy
    data.size = size
    data.color = color
    obj = bpy.data.objects.new(name, data)
    bpy.context.scene.collection.objects.link(obj)
    obj.location = loc
    obj.rotation_euler = (Vector(target) - Vector(loc)).to_track_quat("-Z", "Y").to_euler()


def _backdrop(color):
    import bmesh

    bpy.ops.mesh.primitive_plane_add(size=1)
    obj = bpy.context.active_object
    obj.name = "Sweep"
    bm = bmesh.new()
    width, depth, height, radius = 8.0, 4.0, 4.0, 1.2
    profile = [(-depth, 0.0)]
    for k in range(17):
        a = k / 16 * math.pi / 2
        profile.append((radius * math.sin(a), radius * (1 - math.cos(a))))
    profile.append((radius, height))
    rows = [[bm.verts.new((x, yz[0] + 0.9, yz[1])) for x in (-width / 2, width / 2)] for yz in profile]
    for r0, r1 in zip(rows[:-1], rows[1:]):
        bm.faces.new((r0[0], r0[1], r1[1], r1[0]))
    bm.to_mesh(obj.data)
    bm.free()
    for poly in obj.data.polygons:
        poly.use_smooth = True
    obj.data.materials.append(_material("Backdrop", color, 0.9))


def main() -> None:
    a = _args()
    root = a["root"]
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.render.engine = "CYCLES"
    scene.cycles.device = "CPU"
    scene.cycles.samples = a["samples"]
    scene.cycles.use_denoising = True
    scene.render.resolution_x = a["width"]
    scene.render.resolution_y = a["height"]
    names = [v.identifier for v in type(scene.view_settings).bl_rna.properties["view_transform"].enum_items]
    scene.view_settings.view_transform = "AgX" if "AgX" in names else "Filmic"
    scene.view_settings.exposure = -0.6

    world = bpy.data.worlds.new("World")
    scene.world = world
    world.use_nodes = True
    world.node_tree.nodes["Background"].inputs[0].default_value = (0.6, 0.6, 0.62, 1.0)
    world.node_tree.nodes["Background"].inputs[1].default_value = 0.02

    before = set(bpy.data.objects)
    bpy.ops.wm.stl_import(filepath=str(root / "models" / "fab_chair" / "assembly.stl"))
    chair = [o for o in bpy.data.objects if o not in before][0]
    chair.scale = (MM, MM, MM)
    chair.data.materials.append(_material("PowderCoat", (0.045, 0.05, 0.055, 1.0), 0.38, metallic=0.0, coat=0.25))
    bpy.context.view_layer.update()
    pts = [chair.matrix_world @ Vector(c) for c in chair.bound_box]
    cx = 0.5 * (min(p.x for p in pts) + max(p.x for p in pts))
    cy = 0.5 * (min(p.y for p in pts) + max(p.y for p in pts))
    chair.location -= Vector((cx, cy, min(p.z for p in pts)))
    # Side plate mostly toward the camera, so its optimized profile reads; front (+x) to the right.
    chair.rotation_euler = (0, 0, math.radians(-28))
    bpy.context.view_layer.update()

    _backdrop((0.34, 0.33, 0.31, 1.0))
    target = (0.0, 0.0, 0.39)
    _area("Key", (-1.4, -1.8, 2.0), target, 140, 1.4)
    _area("Fill", (1.8, -1.2, 0.9), target, 25, 2.0, color=(0.88, 0.93, 1.0))
    _area("Rim", (0.6, 1.6, 1.8), target, 120, 1.0)

    cam_data = bpy.data.cameras.new("Camera")
    cam_data.lens = 70
    cam = bpy.data.objects.new("Camera", cam_data)
    scene.collection.objects.link(cam)
    cam.location = Vector((0.25, -3.0, 0.95))
    cam.rotation_euler = (Vector(target) - cam.location).to_track_quat("-Z", "Y").to_euler()
    scene.camera = cam

    out = a["out"] or (root / "media" / "fab_chair" / "render.png")
    out.parent.mkdir(parents=True, exist_ok=True)
    scene.render.filepath = str(out)
    bpy.ops.render.render(write_still=True)
    print("wrote", out)


if __name__ == "__main__":
    main()
