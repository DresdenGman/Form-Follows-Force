"""Round-3 stills: mid-grey studio, stress colors, side-by-side pairs."""

import sys
from pathlib import Path

sys.path.insert(0, "/workspace/scripts")
from render_blender import render_hero, render_one

ROOT = Path("/workspace")
OUT = ROOT / "media" / "renders"
PAIRS = [
    ("chair_bone_scale.stl", "chair_bone_baseline_scale.stl", 32, 14),
    ("bridge_scale.stl", "bridge_baseline_scale.stl", 64, 12),
    ("lamp_scale.stl", "lamp_baseline_scale.stl", 24, 12),
    ("chair_rib_scale.stl", "chair_rib_baseline_scale.stl", 70, 8),
]
STRESS = [
    ("chair_bone_scale.stl", ROOT / "results" / "stress_chair_bone.npz", 32, 14),
    ("bridge_scale.stl", ROOT / "results" / "stress_bridge.npz", 64, 12),
    ("lamp_stand_only_scale.stl", ROOT / "results" / "stress_lamp_stand.npz", 24, 12),
]


def main() -> None:
    for opt, base, az, el in PAIRS:
        for name in (opt, base):
            print("render", name, flush=True)
            render_one(ROOT / "models" / name, OUT / name.replace(".stl", ".png"), azimuth=az, elevation=el)
    for name, npz, az, el in STRESS:
        print("stress", name, flush=True)
        render_one(
            ROOT / "models" / name,
            OUT / name.replace(".stl", "_stress.png"),
            azimuth=az,
            elevation=el,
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
