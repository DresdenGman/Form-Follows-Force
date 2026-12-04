"""README hero: the three reported objects together, Cycles path-traced.

    blender -b -P scripts/render_readme_hero.py -- --root /path/to/repo [--samples 160] [--out file.png]

Objects (scale meshes, millimeters, placed side by side at true relative size):
the round-3 bone chair (models/chair_bone_scale.stl), the round-4 lamp assembly
(examples/surfaces/lamp_round4_assembly.stl: gyroid shade seated on the binary
stand) and the bridge model (models/bridge_scale.stl, 240 mm span).

A render of the STL files in a studio set: matte warm-white PLA, a seamless
backdrop, area lights. Not a photograph, not a print, no stress colors.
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
    out = {"root": Path(".").resolve(), "samples": 160, "width": 2400, "height": 1100, "out": None}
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


def _material(name, color, roughness=0.55):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes["Principled BSDF"]
    bsdf.inputs["Base Color"].default_value = color
    bsdf.inputs["Roughness"].default_value = roughness
    return mat


def _import(path: Path, name: str, mat):
    before = set(bpy.data.objects)
    bpy.ops.wm.stl_import(filepath=str(path))
    obj = [o for o in bpy.data.objects if o not in before][0]
    obj.name = name
    obj.scale = (MM, MM, MM)
    for poly in obj.data.polygons:
        poly.use_smooth = True
    obj.data.materials.append(mat)
    bpy.context.view_layer.update()
    return obj


def _place(obj, x_mm, y_mm, rot_deg):
    """Rotate about z, then put the footprint center at (x, y) and the bottom on z = 0."""
    obj.rotation_euler = (0, 0, math.radians(rot_deg))
    bpy.context.view_layer.update()
    pts = [obj.matrix_world @ Vector(c) for c in obj.bound_box]
    cx = 0.5 * (min(p.x for p in pts) + max(p.x for p in pts))
    cy = 0.5 * (min(p.y for p in pts) + max(p.y for p in pts))
    zmin = min(p.z for p in pts)
    obj.location += Vector((x_mm * MM - cx, y_mm * MM - cy, -zmin))
    bpy.context.view_layer.update()


def _area(name, loc, energy, size, color=(1.0, 0.94, 0.86)):
    data = bpy.data.lights.new(name, "AREA")
    data.energy = energy
    data.size = size
    data.color = color
    obj = bpy.data.objects.new(name, data)
    bpy.context.scene.collection.objects.link(obj)
    obj.location = loc
    direction = Vector((0.0, 0.0, 0.07)) - Vector(loc)
    obj.rotation_euler = direction.to_track_quat("-Z", "Y").to_euler()
    return obj


def _backdrop(color):
    """A seamless sweep: floor that curves up into a back wall."""
    bpy.ops.mesh.primitive_plane_add(size=1)
    obj = bpy.context.active_object
    obj.name = "Sweep"
    mesh = obj.data
    import bmesh

    bm = bmesh.new()
    width, depth, height, radius = 3.0, 1.2, 1.2, 0.35
    rows = []
    profile = [(-depth, 0.0)]
    for k in range(0, 17):
        a = k / 16 * math.pi / 2
        profile.append((radius * math.sin(a), radius * (1 - math.cos(a))))
    profile.append((radius, height))
    for yz in profile:
        rows.append([bm.verts.new((x, yz[0] + 0.25, yz[1])) for x in (-width / 2, width / 2)])
    for r0, r1 in zip(rows[:-1], rows[1:]):
        bm.faces.new((r0[0], r0[1], r1[1], r1[0]))
    bm.to_mesh(mesh)
    bm.free()
    for poly in mesh.polygons:
        poly.use_smooth = True
    obj.data.materials.append(_material("Backdrop", color, roughness=0.9))
    return obj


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
    scene.view_settings.exposure = -0.45
    looks = [v.identifier for v in type(scene.view_settings).bl_rna.properties["look"].enum_items]
    for look in ("AgX - Medium High Contrast", "Medium High Contrast"):
        if look in looks:
            scene.view_settings.look = look
            break

    world = bpy.data.worlds.new("World")
    scene.world = world
    world.use_nodes = True
    world.node_tree.nodes["Background"].inputs[0].default_value = (0.55, 0.55, 0.58, 1.0)
    world.node_tree.nodes["Background"].inputs[1].default_value = 0.03

    pla = _material("PLA", (0.86, 0.82, 0.75, 1.0))
    chair = _import(root / "models" / "chair_bone_scale.stl", "Chair", pla)
    lamp = _import(root / "examples" / "surfaces" / "lamp_round4_assembly.stl", "Lamp", pla)
    bridge = _import(root / "models" / "bridge_scale.stl", "Bridge", pla)
    # True relative size. Bridge behind, chair and lamp in front of it.
    _place(bridge, -10, 125, 0)
    _place(chair, -185, -50, 210)
    _place(lamp, 150, -20, 0)

    _backdrop((0.30, 0.29, 0.28, 1.0))
    _area("Key", (-0.55, -0.55, 0.65), 30, 0.45)
    _area("Fill", (0.65, -0.45, 0.35), 3, 0.9, color=(0.86, 0.92, 1.0))
    _area("Rim", (0.1, 0.55, 0.6), 24, 0.4)

    cam_data = bpy.data.cameras.new("Camera")
    cam_data.lens = 50
    cam = bpy.data.objects.new("Camera", cam_data)
    scene.collection.objects.link(cam)
    target = Vector((-0.02, 0.03, 0.075))
    cam.location = Vector((0.03, -1.15, 0.40))
    cam.rotation_euler = (target - cam.location).to_track_quat("-Z", "Y").to_euler()
    scene.camera = cam

    out = a["out"] or (root / "media" / "renders" / "hero_readme.png")  # README uses media/readme/hero.jpg, a JPEG of this
    out.parent.mkdir(parents=True, exist_ok=True)
    scene.render.filepath = str(out)
    bpy.ops.render.render(write_still=True)
    print("wrote", out)


if __name__ == "__main__":
    main()
