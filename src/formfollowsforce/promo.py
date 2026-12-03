"""Programmatic poster, infographic, and social banner.

These are layout compositions of the project's own renders and simulation
numbers. They do not depict people, quotes, awards, or measurements that were
not produced by the solver.
"""

from __future__ import annotations

import json
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

SANS = "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf"
SANS_BOLD = "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"
SERIF = "/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf"
SERIF_BOLD = "/usr/share/fonts/truetype/liberation/LiberationSerif-Bold.ttf"

INK = (18, 16, 14)
PAPER = (244, 239, 230)
BONE = (232, 216, 196)
COPPER = (196, 98, 45)
TEAL = (31, 110, 106)
MUTED = (176, 166, 152)


def _font(path: str, size: int) -> ImageFont.FreeTypeFont:
    return ImageFont.truetype(path, size)


def _wrap(draw: ImageDraw.ImageDraw, text: str, font: ImageFont.ImageFont, width: int) -> list[str]:
    lines: list[str] = []
    current = ""
    for word in text.split():
        trial = word if not current else f"{current} {word}"
        if draw.textlength(trial, font=font) <= width:
            current = trial
        else:
            if current:
                lines.append(current)
            current = word
    if current:
        lines.append(current)
    return lines


def _load(path: Path, box: tuple[int, int]) -> Image.Image | None:
    if not path.exists():
        return None
    im = Image.open(path).convert("RGB")
    im.thumbnail(box, Image.Resampling.LANCZOS)
    return im


def _paste_center(canvas: Image.Image, im: Image.Image | None, xy: tuple[int, int], fallback: str) -> None:
    if im is None:
        draw = ImageDraw.Draw(canvas)
        draw.text(xy, fallback, font=_font(SANS, 22), fill=MUTED)
        return
    canvas.paste(im, xy)


def _ratio(summary: dict, key: str) -> str:
    row = summary.get("designs", {}).get(key)
    if not row:
        return "—"
    return f"{row['stiffness_ratio_baseline_over_optimized_binary']:.2f}×"


def _compliance(summary: dict, mode: str) -> str:
    row = summary.get("benchmarks", {}).get(mode)
    if not row:
        return "—"
    return f"{row['compliance_printed']:.2f}"


def make_promo(root: Path) -> list[Path]:
    root = Path(root)
    summary_path = root / "results" / "summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
    media = root / "media"
    out_dir = media / "promo"
    out_dir.mkdir(parents=True, exist_ok=True)

    def pick(*names: str) -> Path:
        for name in names:
            path = media / "renders" / name
            if path.exists():
                return path
            path = media / "previews" / name
            if path.exists():
                return path
        return media / "previews" / names[-1]

    chair = pick("chair_bone.png", "chair_rib.png")
    lamp = pick("lamp.png")
    bridge = pick("bridge.png", "bridge_graded.png")
    paths = [
        _poster(out_dir / "poster.png", summary, chair, lamp, bridge, media),
        _infographic(out_dir / "infographic.png", summary, media),
        _banner(out_dir / "banner.png", summary, chair, lamp, bridge),
    ]
    return paths


def _poster(path, summary, chair, lamp, bridge, media) -> Path:
    W, H = 1800, 2700
    im = Image.new("RGB", (W, H), INK)
    draw = ImageDraw.Draw(im)
    draw.rectangle((0, 0, W, 18), fill=COPPER)
    draw.text((90, 70), "FORM FOLLOWS FORCE", font=_font(SERIF_BOLD, 92), fill=PAPER)
    draw.text(
        (94, 180),
        "Material only where the load asks for it.",
        font=_font(SERIF, 36),
        fill=BONE,
    )
    draw.text(
        (94, 240),
        "Topology optimization  ·  gyroid and Voronoi lattices  ·  scale-model studies",
        font=_font(SANS, 24),
        fill=MUTED,
    )
    images = [
        (_load(chair, (500, 620)), "Chair"),
        (_load(lamp, (500, 620)), "Lamp"),
        (_load(bridge, (500, 620)), "Bridge"),
    ]
    x0 = 90
    for image, label in images:
        card = Image.new("RGB", (520, 700), (28, 25, 22))
        if image is not None:
            ox = (520 - image.width) // 2
            oy = (620 - image.height) // 2
            card.paste(image, (ox, oy))
        im.paste(card, (x0, 330))
        draw.text((x0 + 24, 1048), label.upper(), font=_font(SANS_BOLD, 28), fill=PAPER)
        x0 += 560

    # Equation strip
    draw.rectangle((90, 1160, 1710, 1320), fill=(28, 25, 22))
    draw.text((120, 1188), "E(ρ)  =  Emin  +  ρᵖ (E₀ − Emin)", font=_font(SERIF, 42), fill=BONE)
    draw.text(
        (120, 1252),
        "Modified SIMP, compliance minimized at a fixed volume. Density filter, then an isosurface.",
        font=_font(SANS, 22),
        fill=MUTED,
    )

    sens = _compliance(summary, "sensitivity")
    dens = _compliance(summary, "density")
    stats = [
        ("MBB beam", f"c = {sens}", "published 216.81"),
        ("Density filter", f"c = {dens}", "published 233.71"),
        ("Chair frame", _ratio(summary, "chair_profile"), "baseline ÷ optimized"),
        ("Bridge", _ratio(summary, "bridge"), "baseline ÷ optimized"),
    ]
    for i, (title, value, note) in enumerate(stats):
        x = 90 + (i % 4) * 420
        y = 1380
        draw.text((x, y), title.upper(), font=_font(SANS, 18), fill=TEAL)
        draw.text((x, y + 36), value, font=_font(SERIF_BOLD, 48), fill=PAPER)
        draw.text((x, y + 110), note, font=_font(SANS, 20), fill=MUTED)

    mbb = _load(media / "benchmark" / "mbb_sensitivity.png", (760, 360))
    genome = _load(media / "genome" / "chair_genome.png", (760, 460))
    if mbb:
        im.paste(mbb, (90, 1580))
    if genome:
        im.paste(genome, (900, 1560))
    draw.text((90, 1960), "Half MBB beam, the standard benchmark.", font=_font(SANS, 20), fill=MUTED)
    draw.text((900, 2040), "Same chair problem, nine parameter pairs.", font=_font(SANS, 20), fill=MUTED)

    draw.text((90, 2140), "What this is", font=_font(SERIF_BOLD, 36), fill=PAPER)
    body = (
        "A chair, a lamp, and a small bridge model, each grown by a solver that spends a fixed\n"
        "budget of material against stated loads, then skinned as a smooth mesh or a graded lattice.\n"
        "Conventional frames are reanalyzed on the same mesh. Stiffer, in these simulations, means\n"
        "a lower compliance — the work the loads do on the displacements."
    )
    draw.text((90, 2200), body, font=_font(SANS, 24), fill=BONE)

    draw.rectangle((90, 2420, 1710, 2580), fill=(28, 25, 22))
    draw.text((120, 2448), "SIMULATION  ·  NOT A PHYSICAL TEST", font=_font(SANS_BOLD, 26), fill=COPPER)
    draw.text(
        (120, 2496),
        "No prototype has been printed or loaded yet. Nondimensional E₀ = 1 unless a mesh is labeled in millimeters.\n"
        "Dresden Goehner  ·  Form Follows Force  ·  code MIT  ·  models and figures CC BY 4.0",
        font=_font(SANS, 20),
        fill=MUTED,
    )
    im.save(path, quality=95)
    return path


def _infographic(path, summary, media) -> Path:
    W, H = 1500, 2100
    im = Image.new("RGB", (W, H), PAPER)
    draw = ImageDraw.Draw(im)
    draw.rectangle((0, 0, W, 220), fill=INK)
    draw.text((70, 48), "FROM LOAD TO LATTICE", font=_font(SERIF_BOLD, 54), fill=PAPER)
    draw.text((70, 130), "One page on the Form Follows Force pipeline.", font=_font(SANS, 26), fill=BONE)
    steps = [
        ("1  State the load", "Supports, sitting and leaning, a shade's weight, a crowd on a deck. Passive voids keep a seat, a taper, or a walking surface."),
        ("2  Spend a volume budget", "SIMP gives each element a density. Stiffness scales with density to the power p, so gray material is a bad bargain and the solver drives cells toward solid or void."),
        ("3  Filter, then update", "A hat filter of radius rmin stops checkerboards. Optimality criteria (or MMA) move the densities. The volume of designable cells stays on target."),
        ("4  Skin the field", "Marching cubes turns a threshold, or a gyroid whose wall thickness follows the density, into a closed triangle mesh. STL and 3MF, in millimeters."),
        ("5  Reanalyze against a baseline", "The same mesh, the same loads. A rectangular frame, a straight column, a Pratt-like truss. Compliance, volume, and a von Mises field. The peak stress at a point load is a singularity, so the 95th percentile is the number to read."),
        ("6  Print and load — not yet", "The protocol in docs/LOAD_TEST_PROTOCOL.md is a plan. The CSV templates are empty. Nothing in this sheet is a measurement from a weight, a scale, or a dial indicator."),
    ]
    y = 260
    body_font = _font(SANS, 22)
    for title, body in steps:
        lines = _wrap(draw, body, body_font, 1280)
        block = 56 + 30 * len(lines)
        draw.rectangle((60, y, 90, y + block), fill=COPPER)
        draw.text((120, y), title, font=_font(SANS_BOLD, 28), fill=INK)
        for i, line in enumerate(lines):
            draw.text((120, y + 48 + 30 * i), line, font=body_font, fill=(40, 36, 32))
        y += block + 28
    sens = _compliance(summary, "sensitivity")
    draw.rectangle((60, 1680, 1440, 1980), fill=INK)
    draw.text((90, 1710), "ANCHOR NUMBERS FROM THIS REPOSITORY", font=_font(SANS_BOLD, 22), fill=COPPER)
    draw.text((90, 1760), f"MBB sensitivity filter   c = {sens}    (Andreassen et al. 2011 published 216.81)", font=_font(SANS, 24), fill=PAPER)
    draw.text((90, 1810), f"Chair frame, baseline ÷ optimized    {_ratio(summary, 'chair_profile')}", font=_font(SANS, 24), fill=PAPER)
    draw.text((90, 1860), f"Bridge, baseline ÷ optimized    {_ratio(summary, 'bridge')}", font=_font(SANS, 24), fill=PAPER)
    draw.text((90, 1910), "Greater than 1 means the optimized binary design was stiffer in the simulation.", font=_font(SANS, 20), fill=MUTED)
    im.save(path, quality=95)
    return path


def _banner(path, summary, chair, lamp, bridge) -> Path:
    W, H = 1920, 640
    im = Image.new("RGB", (W, H), INK)
    draw = ImageDraw.Draw(im)
    draw.rectangle((0, 0, 14, H), fill=COPPER)
    draw.text((70, 70), "FORM FOLLOWS FORCE", font=_font(SERIF_BOLD, 64), fill=PAPER)
    draw.text((72, 160), "Algorithmic structure for a chair, a lamp, and a bridge model.", font=_font(SANS, 26), fill=BONE)
    draw.text(
        (72, 230),
        f"MBB benchmark  { _compliance(summary, 'sensitivity') }   ·   simulation only, no physical tests yet",
        font=_font(SANS, 22),
        fill=MUTED,
    )
    x = 980
    for image_path in (chair, lamp, bridge):
        image = _load(image_path, (280, 420))
        if image is None:
            continue
        card = Image.new("RGB", (300, 460), (28, 25, 22))
        card.paste(image, ((300 - image.width) // 2, (460 - image.height) // 2))
        im.paste(card, (x, 90))
        x += 310
    im.save(path, quality=95)
    return path
