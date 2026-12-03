"""Colorbars and matched-volume side-by-side images. Numbers come from results/round3.json."""

from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path("/workspace")
RENDERS = ROOT / "media" / "renders"

PAIRS = [
    ("chair_bone_scale.png", "chair_bone_baseline_scale.png", "chair_bone_compare.png", "Bone chair", "FEA solids 10158 = 10158; baseline picture is smoothed"),
    ("bridge_scale.png", "bridge_baseline_scale.png", "bridge_compare.png", "Bridge", "5588 = 5588"),
    ("lamp_scale.png", "lamp_baseline_scale.png", "lamp_compare.png", "Lamp", "stand 904 = 904; shade unchanged"),
    ("chair_rib_scale.png", "chair_rib_baseline_scale.png", "chair_rib_compare.png", "Rib chair", "1159 = 1159"),
]
BARS = [
    ("chair_bone_scale_stress.png", "chair_bone_scale_stress.png", 0.01012, "Bone chair, von Mises"),
    ("bridge_scale_stress.png", "bridge_scale_stress.png", 0.1729, "Bridge, von Mises"),
    ("lamp_stand_only_scale_stress.png", "lamp_stand_stress.png", 0.00835, "Lamp stand, von Mises"),
]


def font(size: int):
    for path in ("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",):
        if Path(path).exists():
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def side_by_side(left: Path, right: Path, dest: Path, title: str, counts: str) -> None:
    a, b = Image.open(left).convert("RGB"), Image.open(right).convert("RGB")
    h = 900
    a = a.resize((int(a.width * h / a.height), h))
    b = b.resize((int(b.width * h / b.height), h))
    gap = 24
    canvas = Image.new("RGB", (a.width + b.width + gap, h + 70), (70, 70, 74))
    canvas.paste(a, (0, 70))
    canvas.paste(b, (a.width + gap, 70))
    draw = ImageDraw.Draw(canvas)
    f = font(28)
    draw.text((24, 18), f"{title}  ·  optimized", fill=(235, 230, 220), font=f)
    draw.text((a.width + gap + 24, 18), "baseline", fill=(235, 230, 220), font=f)
    draw.text((24, 48), f"matched solid elements {counts}", fill=(190, 188, 180), font=font(20))
    dest.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(dest)


def magma(t: float) -> tuple[int, int, int]:
    stops = ((0.0, (20, 13, 31)), (0.35, (115, 31, 89)), (0.7, (217, 89, 31)), (1.0, (250, 230, 140)))
    for (a, ca), (b, cb) in zip(stops, stops[1:]):
        if t <= b:
            w = 0 if b == a else (t - a) / (b - a)
            return tuple(int((1 - w) * x + w * y) for x, y in zip(ca, cb))
    return stops[-1][1]


def add_bar(src: Path, dest: Path, p95_mpa: float, title: str) -> None:
    im = Image.open(src).convert("RGB")
    bar_w = 90
    canvas = Image.new("RGB", (im.width + bar_w + 80, im.height), (48, 48, 52))
    canvas.paste(im, (0, 0))
    draw = ImageDraw.Draw(canvas)
    top, bot = 80, im.height - 80
    for y in range(top, bot):
        t = 1 - (y - top) / (bot - top)
        draw.line([(im.width + 24, y), (im.width + 24 + bar_w, y)], fill=magma(t))
    f = font(18)
    draw.text((im.width + 16, 36), "MPa", fill=(230, 226, 216), font=f)
    draw.text((im.width + 16, bot + 8), "0", fill=(230, 226, 216), font=f)
    draw.text((im.width + 16, top - 28), f"{p95_mpa:.3f}", fill=(230, 226, 216), font=f)
    draw.text((16, 16), title + "  ·  capped at the 95th percentile", fill=(230, 226, 216), font=font(22))
    canvas.save(dest)


def main() -> None:
    for left, right, name, title, counts in PAIRS:
        side_by_side(RENDERS / left, RENDERS / right, RENDERS / name, title, counts)
        print(name)
    for src, dest, p95, title in BARS:
        add_bar(RENDERS / src, RENDERS / dest, p95, title)
        print(dest)


if __name__ == "__main__":
    main()
