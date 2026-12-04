"""Round-4 chair stills in Blender, same studio and angle as the round-3 stills.

    blender -b -P scripts/render_round4_chairs.py -- --root /path/to/repo [names...]

Renders the round-3 chair, the round-4 chair and its matched baseline, and,
when present, the equal-volume round-4 chair and its baseline. EEVEE renders of
the STL files: not photographs, not prints.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from render_blender import _argv, _parse, render_one  # noqa: E402

STILLS = [
    "chair_bone_scale.stl",
    "chair_bone_round4_scale.stl",
    "chair_bone_round4_baseline_scale.stl",
    "chair_bone_round4_equalvol_scale.stl",
    "chair_bone_round4_equalvol_baseline_scale.stl",
]


def main() -> None:
    argv = _argv()
    root = _parse(argv)
    wanted = [a for a in argv if a.endswith(".stl")] or STILLS
    out = root / "media" / "renders"
    for name in wanted:
        stl = root / "models" / name
        if not stl.exists():
            print("skip, missing", name, flush=True)
            continue
        dest = out / name.replace(".stl", ".png")
        if name == "chair_bone_scale.stl":
            dest = out / "chair_bone_round3_studio.png"  # keep the committed round-3 still untouched
        print("render", name, "->", dest.name, flush=True)
        render_one(stl, dest, azimuth=32, elevation=14)


if __name__ == "__main__":
    main()
