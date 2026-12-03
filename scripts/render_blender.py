"""Headless Blender renders. Invoked as:

    blender -b -P scripts/render_blender.py -- --root /path/to/repo

Blender 4.0 EEVEE. This script is not imported by the package.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import bpy
from mathutils import Vector


def _argv() -> list[str]:
    if "--" in sys.argv:
        return sys.argv[sys.argv.index("--") + 1 :]
    return []


def _parse(argv: list[str]) -> Path:
    root = Path(".").resolve()
    if "--root" in argv:
        root = Path(argv[argv.index("--root") + 1]).resolve()
    return root


def _clear() -> None:
    bpy.ops.object.select_all(action="SELECT")
    bpy.ops.object.delete()
    for block in (bpy.data.meshes, bpy.data.materials, bpy.data.lights, bpy.data.cameras):
        for item in list(block):
            if item.users == 0:
                block.remove(item)


def _import_stl(path: Path):
    before = set(bpy.data.objects)
    try:
        bpy.ops.wm.stl_import(filepath=str(path))
    except Exception:
        bpy.ops.import_mesh.stl(filepath=str(path))
    created = [obj for obj in bpy.data.objects if obj not in before]
    if not created:
        raise RuntimeError(f"STL import produced no object: {path}")
    return created[0]


def _bone_material(name: str, color=(0.78, 0.67, 0.52, 1.0)):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes.get("Principled BSDF")
    bsdf.inputs["Base Color"].default_value = color
    bsdf.inputs["Roughness"].default_value = 0.42
    if "Specular IOR Level" in bsdf.inputs:
        bsdf.inputs["Specular IOR Level"].default_value = 0.25
    elif "Specular" in bsdf.inputs:
        bsdf.inputs["Specular"].default_value = 0.25
    return mat


def _look_at(obj, target: Vector) -> None:
    direction = target - obj.location
    obj.rotation_euler = direction.to_track_quat("-Z", "Y").to_euler()


def _scene_basics(width: int, height: int):
    scene = bpy.context.scene
    scene.render.engine = "BLENDER_EEVEE"
    scene.render.resolution_x = width
    scene.render.resolution_y = height
    scene.render.film_transparent = False
    if hasattr(scene, "eevee") and hasattr(scene.eevee, "taa_render_samples"):
        scene.eevee.taa_render_samples = 32
    world = scene.world or bpy.data.worlds.new("World")
    scene.world = world
    world.use_nodes = True
    bg = world.node_tree.nodes.get("Background")
    bg.inputs[0].default_value = (0.055, 0.05, 0.045, 1.0)
    bg.inputs[1].default_value = 0.85
    scene.view_settings.view_transform = "Filmic"
    scene.view_settings.look = "Medium High Contrast"


def _add_lights(center: Vector, span: float) -> None:
    def area(name, location, energy, size):
        light_data = bpy.data.lights.new(name, "AREA")
        light_data.energy = energy
        light_data.size = size
        light_data.color = (1.0, 0.93, 0.84)
        obj = bpy.data.objects.new(name, light_data)
        bpy.context.collection.objects.link(obj)
        obj.location = location
        _look_at(obj, center)
        return obj

    area("Key", center + Vector((span, -span * 1.3, span * 1.4)), 1800 * span, span * 0.8)
    fill = area("Fill", center + Vector((-span * 1.2, -span * 0.4, span * 0.5)), 500 * span, span)
    fill.data.color = (0.75, 0.85, 0.95)
    area("Rim", center + Vector((-span * 0.2, span * 1.1, span * 0.9)), 900 * span, span * 0.4)


def _floor(center: Vector, z: float, span: float) -> None:
    bpy.ops.mesh.primitive_plane_add(size=1.0, location=(center.x, center.y, z))
    plane = bpy.context.active_object
    plane.scale = (span * 3, span * 3, 1)
    mat = bpy.data.materials.new("Floor")
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes.get("Principled BSDF")
    bsdf.inputs["Base Color"].default_value = (0.09, 0.08, 0.07, 1)
    bsdf.inputs["Roughness"].default_value = 0.85
    plane.data.materials.append(mat)


def _frame_object(obj, width, height, azimuth_deg, elevation_deg, margin=2.35):
    bpy.context.view_layer.update()
    corners = [obj.matrix_world @ Vector(corner) for corner in obj.bound_box]
    mins = Vector((min(c[i] for c in corners) for i in range(3)))
    maxs = Vector((max(c[i] for c in corners) for i in range(3)))
    center = (mins + maxs) * 0.5
    span = max((maxs - mins).length * 0.5, 1.0)
    _floor(center, mins.z - span * 0.01, span)
    _add_lights(center, span)
    cam_data = bpy.data.cameras.new("Camera")
    cam_data.lens = 48
    cam_data.clip_start = 0.1
    cam_data.clip_end = 100000.0
    cam = bpy.data.objects.new("Camera", cam_data)
    bpy.context.collection.objects.link(cam)
    bpy.context.view_layer.update()
    # Place the camera far enough that the bounding sphere fits the vertical FOV.
    radius = max((maxs - mins).length * 0.55, 1.0)
    half_fov = cam_data.angle_y / 2.0
    dist = radius / max(math.sin(half_fov), 0.2) * 1.18
    az = math.radians(azimuth_deg)
    el = math.radians(elevation_deg)
    cam.location = center + Vector(
        (
            dist * math.cos(el) * math.sin(az),
            -dist * math.cos(el) * math.cos(az),
            dist * math.sin(el) + span * 0.15,
        )
    )
    _look_at(cam, center)
    bpy.context.scene.camera = cam
    bpy.context.scene.render.resolution_x = width
    bpy.context.scene.render.resolution_y = height


def render_one(stl: Path, png: Path, azimuth=38, elevation=16, width=1600, height=1200) -> None:
    _clear()
    _scene_basics(width, height)
    obj = _import_stl(stl)
    mat = _bone_material("Bone")
    if obj.data.materials:
        obj.data.materials[0] = mat
    else:
        obj.data.materials.append(mat)
    for poly in obj.data.polygons:
        poly.use_smooth = True
    _frame_object(obj, width, height, azimuth, elevation)
    png.parent.mkdir(parents=True, exist_ok=True)
    bpy.context.scene.render.filepath = str(png)
    bpy.ops.render.render(write_still=True)


def render_hero(root: Path, jobs: list[dict], png: Path) -> None:
    _clear()
    _scene_basics(1920, 1080)
    colors = [
        (0.80, 0.70, 0.56, 1.0),
        (0.72, 0.78, 0.74, 1.0),
        (0.78, 0.62, 0.48, 1.0),
    ]
    objects = []
    cursor = 0.0
    for job, color in zip(jobs, colors):
        obj = _import_stl(root / job["stl"])
        mat = _bone_material(obj.name + "_mat", color)
        if obj.data.materials:
            obj.data.materials[0] = mat
        else:
            obj.data.materials.append(mat)
        for poly in obj.data.polygons:
            poly.use_smooth = True
        bpy.context.view_layer.update()
        corners = [obj.matrix_world @ Vector(c) for c in obj.bound_box]
        extent = max(max(c[i] for c in corners) - min(c[i] for c in corners) for i in range(3))
        # Match the longest side, so a long bridge does not dwarf the chair.
        target = 200.0
        if extent > 1e-6:
            obj.scale = (target / extent,) * 3
        bpy.context.view_layer.update()
        corners = [obj.matrix_world @ Vector(c) for c in obj.bound_box]
        minx = min(c.x for c in corners)
        minz = min(c.z for c in corners)
        obj.location.x += cursor - minx
        obj.location.z -= minz
        bpy.context.view_layer.update()
        corners = [obj.matrix_world @ Vector(c) for c in obj.bound_box]
        cursor = max(c.x for c in corners) + target * 0.28
        objects.append(obj)
    bpy.context.view_layer.update()
    all_corners = []
    for obj in objects:
        all_corners.extend(obj.matrix_world @ Vector(c) for c in obj.bound_box)
    mins = Vector((min(c[i] for c in all_corners) for i in range(3)))
    maxs = Vector((max(c[i] for c in all_corners) for i in range(3)))
    center = (mins + maxs) * 0.5
    span = max((maxs - mins).length * 0.45, 1.0)
    _floor(center, mins.z, span)
    _add_lights(center, span)
    cam_data = bpy.data.cameras.new("HeroCam")
    cam_data.lens = 42
    cam_data.clip_start = 0.1
    cam_data.clip_end = 100000.0
    cam = bpy.data.objects.new("HeroCam", cam_data)
    bpy.context.collection.objects.link(cam)
    bpy.context.view_layer.update()
    radius = max((maxs - mins).length * 0.58, 1.0)
    dist = radius / max(math.sin(cam_data.angle_y / 2.0), 0.2) * 0.92
    cam.location = center + Vector((dist * 0.22, -dist * 0.86, dist * 0.42))
    _look_at(cam, center + Vector((0, 0, span * 0.02)))
    bpy.context.scene.camera = cam
    png.parent.mkdir(parents=True, exist_ok=True)
    bpy.context.scene.render.filepath = str(png)
    bpy.ops.render.render(write_still=True)


def render_turntable(stl: Path, directory: Path, frames: int = 12) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    for i in range(frames):
        azimuth = -40 + i * (360 / frames)
        render_one(stl, directory / f"frame_{i:02d}.png", azimuth=azimuth, elevation=14, width=1280, height=720)


def main() -> None:
    root = _parse(_argv())
    manifest = json.loads((root / "results" / "render_manifest.json").read_text())
    out = root / "media" / "renders"
    for job in manifest["stills"]:
        print("render", job["stl"])
        render_one(root / job["stl"], out / job["png"], azimuth=job.get("azimuth", 38), elevation=job.get("elevation", 16))
    if manifest.get("hero"):
        print("render hero")
        render_hero(root, manifest["hero"], out / "hero.png")
    if manifest.get("turntable"):
        print("render turntable")
        frames = root / "media" / "animations" / "turntable_frames"
        render_turntable(root / manifest["turntable"], frames, frames=12)


if __name__ == "__main__":
    main()
