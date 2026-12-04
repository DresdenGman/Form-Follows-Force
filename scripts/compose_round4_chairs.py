"""Side-by-side of the Blender chair stills, captions read from results/round4_chair.json.

    python scripts/compose_round4_chairs.py

Writes media/renders/chair_bone_round3_vs_round4.png. Run
scripts/render_round4_chairs.py in Blender first.
"""

from __future__ import annotations

import json
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
RENDERS = ROOT / "media" / "renders"
OUT = RENDERS / "chair_bone_round3_vs_round4.png"


def _font(size: int):
    for path in (
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ):
        if Path(path).exists():
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def _panel(path: Path, title: str, lines: list[str], width: int) -> Image.Image:
    im = Image.open(path).convert("RGB")
    # Crop the empty studio margin so the chairs fill the panel.
    w, h = im.size
    im = im.crop((int(0.22 * w), int(0.12 * h), int(0.78 * w), int(0.90 * h)))
    im = im.resize((width, int(im.height * width / im.width)))
    canvas = Image.new("RGB", (width, im.height + 180), (58, 58, 62))
    canvas.paste(im, (0, 60))
    d = ImageDraw.Draw(canvas)
    d.text((18, 16), title, fill=(240, 236, 226), font=_font(30))
    for i, line in enumerate(lines):
        d.text((18, im.height + 72 + 30 * i), line, fill=(205, 200, 190), font=_font(21))
    return canvas


def main() -> None:
    data = json.loads((ROOT / "results" / "round4_chair.json").read_text())
    cmp_ = data["round3_vs_round4"]
    r3, r4 = cmp_["round3"], cmp_["round4"]
    panels = [
        (
            RENDERS / "chair_bone_round3_studio.png",
            "Round 3",
            [
                f"{r3['solid_volume_cm3']:.0f} cm³ solid, median member {r3['thickness']['median_mm']:.1f} mm",
                f"sit deflection {r3['sit_deflection_mm']:.2e} mm",
            ],
        ),
        (
            RENDERS / "chair_bone_round4_scale.png",
            "Round 4",
            [
                f"{r4['solid_volume_cm3']:.0f} cm³ solid, median member {r4['thickness']['median_mm']:.1f} mm",
                f"sit deflection {r4['sit_deflection_mm']:.2e} mm",
            ],
        ),
    ]
    eq_path = ROOT / "results" / "round4_chair_equalvol.json"
    if eq_path.exists() and (RENDERS / "chair_bone_round4_equalvol_scale.png").exists():
        eq = json.loads(eq_path.read_text())
        e4 = eq["round3_vs_round4"]["round4"]
        panels.append(
            (
                RENDERS / "chair_bone_round4_equalvol_scale.png",
                "Round 4 method, round-3 volume",
                [
                    f"{e4['solid_volume_cm3']:.0f} cm³ solid, median member {e4['thickness']['median_mm']:.1f} mm",
                    f"sit deflection {e4['sit_deflection_mm']:.2e} mm",
                ],
            )
        )
    baseline_lines = [
        f"frame trimmed to the same {data['baseline']['solid_elements']} solids as round 4",
        f"compliance ratio baseline/optimized {data['stiffness_ratio_baseline_over_optimized_binary']:.2f}",
    ]
    check = ROOT / "results" / "chair_baseline_untrimmed_check.json"
    if check.exists():
        u = json.loads(check.read_text())["round4"]
        extra = u["untrimmed_frame_solids"] / u["optimized_solids"] - 1
        baseline_lines.append(
            f"{u['ratio_untrimmed_lower_bound']:.2f} against the untrimmed frame ({extra:.0%} more solid)"
        )
    panels.append(
        (
            RENDERS / "chair_bone_round4_baseline_scale.png",
            "Round 4 baseline",
            baseline_lines,
        )
    )
    width = 620
    tiles = [_panel(p, t, l, width) for p, t, l in panels]
    gap, head, foot = 16, 70, 44
    H = max(t.height for t in tiles)
    sheet = Image.new("RGB", (len(tiles) * width + (len(tiles) - 1) * gap, H + head + foot), (44, 44, 48))
    d = ImageDraw.Draw(sheet)
    d.text(
        (18, 20),
        "Bone chair scale model, 135 × 90 × 180 mm domain, 2000 g sit load. Blender EEVEE renders of the STL files.",
        fill=(240, 236, 226),
        font=_font(26),
    )
    for i, t in enumerate(tiles):
        sheet.paste(t, (i * (width + gap), head))
    d.text(
        (18, H + head + 10),
        "Deflections are linear-elastic simulations at the UltiMaker PLA datasheet modulus (3250 MPa), not measurements. Nothing was printed.",
        fill=(190, 186, 178),
        font=_font(20),
    )
    sheet.save(OUT)
    print(OUT)


if __name__ == "__main__":
    main()
