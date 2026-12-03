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
    bg.inputs[0].default_value = (0.45, 0.45, 0.47, 1.0)
    bg.inputs[1].default_value = 0.55
    # Vertical gradient: darker overhead, lighter toward the floor.
    nodes = world.node_tree.nodes
    links = world.node_tree.links
    coord = nodes.new("ShaderNodeTexCoord")
    gradient = nodes.new("ShaderNodeTexGradient")
    gradient.gradient_type = "LINEAR"
    ramp = nodes.new("ShaderNodeValToRGB")
    ramp.color_ramp.elements[0].position = 0.15
    ramp.color_ramp.elements[0].color = (0.28, 0.28, 0.30, 1.0)
    ramp.color_ramp.elements[1].position = 0.85
    ramp.color_ramp.elements[1].color = (0.58, 0.57, 0.55, 1.0)
    links.new(coord.outputs["Window"], gradient.inputs["Vector"])
    links.new(gradient.outputs["Fac"], ramp.inputs["Fac"])
    links.new(ramp.outputs["Color"], bg.inputs["Color"])
    scene.view_settings.view_transform = "Filmic"
    scene.view_settings.look = "Medium Contrast"
    scene.view_settings.exposure = -0.35
    eevee = getattr(scene, "eevee", None)
    if eevee is not None and hasattr(eevee, "use_gtao"):
        eevee.use_gtao = True
        eevee.gtao_distance = 0.4
        eevee.gtao_factor = 1.0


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

    key = area("Key", center + Vector((span * 0.8, -span * 1.5, span * 1.5)), 1400 * span, span * 1.6)
    key.data.use_shadow = True
    fill = area("Fill", center + Vector((-span * 1.4, -span * 0.4, span * 0.6)), 500 * span, span * 2.0)
    fill.data.color = (0.78, 0.84, 0.95)
    fill.data.use_shadow = False
    rim = area("Rim", center + Vector((-span * 0.2, span * 1.2, span * 1.0)), 700 * span, span * 0.8)
    rim.data.use_shadow = False


def _floor(center: Vector, z: float, span: float) -> None:
    bpy.ops.mesh.primitive_plane_add(size=1.0, location=(center.x, center.y, z))
    plane = bpy.context.active_object
    plane.scale = (span * 3, span * 3, 1)
    mat = bpy.data.materials.new("Floor")
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes.get("Principled BSDF")
    bsdf.inputs["Base Color"].default_value = (0.50, 0.49, 0.47, 1)
    bsdf.inputs["Roughness"].default_value = 0.85
    plane.data.materials.append(mat)


def _frame_object(obj, width, height, azimuth_deg, elevation_deg, margin=1.7):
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


def _magma(t: float) -> tuple[float, float, float, float]:
    """A short black–purple–copper ramp. t is in [0, 1], already capped at p95."""
    stops = (
        (0.0, (0.08, 0.05, 0.12)),
        (0.35, (0.45, 0.12, 0.35)),
        (0.7, (0.85, 0.35, 0.12)),
        (1.0, (0.98, 0.90, 0.55)),
    )
    for (a, ca), (b, cb) in zip(stops, stops[1:]):
        if t <= b:
            w = 0 if b == a else (t - a) / (b - a)
            return tuple((1 - w) * x + w * y for x, y in zip(ca, cb)) + (1.0,)
    return stops[-1][1] + (1.0,)


def _sample_stress(vm, xyz):
    """Trilinear sample that ignores void (zero) corners so the surface is not mottled."""
    import numpy as np

    x, y, z = (float(v) for v in xyz)
    x = min(max(x, 0.0), vm.shape[0] - 1.001)
    y = min(max(y, 0.0), vm.shape[1] - 1.001)
    z = min(max(z, 0.0), vm.shape[2] - 1.001)
    x0, y0, z0 = int(x), int(y), int(z)
    x1, y1, z1 = min(x0 + 1, vm.shape[0] - 1), min(y0 + 1, vm.shape[1] - 1), min(z0 + 1, vm.shape[2] - 1)
    xd, yd, zd = x - x0, y - y0, z - z0
    corners = (
        ((1 - xd) * (1 - yd) * (1 - zd), vm[x0, y0, z0]),
        (xd * (1 - yd) * (1 - zd), vm[x1, y0, z0]),
        ((1 - xd) * yd * (1 - zd), vm[x0, y1, z0]),
        (xd * yd * (1 - zd), vm[x1, y1, z0]),
        ((1 - xd) * (1 - yd) * zd, vm[x0, y0, z1]),
        (xd * (1 - yd) * zd, vm[x1, y0, z1]),
        ((1 - xd) * yd * zd, vm[x0, y1, z1]),
        (xd * yd * zd, vm[x1, y1, z1]),
    )
    num = den = 0.0
    for weight, value in corners:
        if value > 0 and weight > 0:
            num += weight * float(value)
            den += weight
    return num / den if den > 0 else 0.0


def paint_stress(obj, npz_path: Path) -> None:
    import numpy as np

    data = np.load(npz_path)
    vm = data["vm"]
    p95 = float(data["p95"]) or 1.0
    pitch = float(data["pitch"]) or 1.0
    mesh = obj.data
    n = len(mesh.vertices)
    colors = np.zeros((n, 4))
    for i, vertex in enumerate(mesh.vertices):
        value = _sample_stress(vm, np.array(vertex.co) / pitch)
        colors[i] = _magma(min(1.0, max(0.0, value / p95)))
    neighbors = [[] for _ in range(n)]
    for edge in mesh.edges:
        a, b = int(edge.vertices[0]), int(edge.vertices[1])
        neighbors[a].append(b)
        neighbors[b].append(a)
    for _ in range(8):
        nxt = colors.copy()
        for i, nbrs in enumerate(neighbors):
            if nbrs:
                nxt[i] = 0.45 * colors[i] + 0.55 * colors[nbrs].mean(axis=0)
        colors = nxt
    attr = mesh.color_attributes.new(name="Col", type="FLOAT_COLOR", domain="POINT")
    attr.data.foreach_set("color", colors.ravel())
    mat = obj.data.materials[0]
    nodes = mat.node_tree.nodes
    attr_node = nodes.new("ShaderNodeAttribute")
    attr_node.attribute_name = "Col"
    attr_node.attribute_type = "GEOMETRY"
    mat.node_tree.links.new(attr_node.outputs["Color"], nodes["Principled BSDF"].inputs["Base Color"])


def render_one(stl: Path, png: Path, azimuth=38, elevation=16, width=1600, height=1200, stress: Path | None = None) -> None:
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
    if stress is not None and Path(stress).exists():
        paint_stress(obj, Path(stress))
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
    dist = radius / max(math.sin(cam_data.angle_y / 2.0), 0.2) * 0.72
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
