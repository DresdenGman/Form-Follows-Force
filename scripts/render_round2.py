"""Bright studio stills and stress-colored renders for the round-2 meshes."""

import sys
from pathlib import Path

sys.path.insert(0, "/workspace/scripts")
# Importing the blender script only works under Blender, which provides bpy.
from render_blender import render_hero, render_one

ROOT = Path("/workspace")
OUT = ROOT / "media" / "renders"
STRESS = {
    "chair_bone_scale.stl": ROOT / "results" / "stress_chair_bone.npz",
    "bridge_scale.stl": ROOT / "results" / "stress_bridge.npz",
}

def main() -> None:
    jobs = [
        ("chair_bone_scale.stl", 36, 16),
        ("chair_bone_baseline_scale.stl", 36, 16),
        ("bridge_scale.stl", 62, 14),
        ("bridge_baseline_scale.stl", 62, 14),
        ("lamp_scale.stl", 28, 14),
    ]
    for name, az, el in jobs:
        print("render", name, flush=True)
        render_one(ROOT / "models" / name, OUT / name.replace(".stl", ".png"), azimuth=az, elevation=el)
    for name, npz in STRESS.items():
        print("stress", name, flush=True)
        render_one(
            ROOT / "models" / name,
            OUT / name.replace(".stl", "_stress.png"),
            azimuth=36 if "chair" in name else 62,
            elevation=16,
            stress=npz,
        )
    print("hero", flush=True)
    render_hero(
        ROOT,
        [
            {"stl": "models/chair_bone_scale.stl"},
            {"stl": "models/lamp_scale.stl"},
            {"stl": "models/bridge_scale.stl"},
        ],
        OUT / "hero.png",
    )

if __name__ == "__main__":
    main()
