"""Figures made for the README from files already in the repository.

    python scripts/readme_figures.py

Writes media/readme/:

- pipeline.png: one design, from the load case to the object, for the round-4
  bone-chair run (the only chair run that stored its density history). Panels:
  the load case drawn from problems.chair_bone, three density snapshots of the
  run (side view, mean density through the width), the binary field's Blender
  still, and its stress render is not used because round 4 has none.
- pairs/*.png: the optimized-vs-baseline Blender stills cropped to the object,
  so the README can show them large.

Nothing here is new simulation. The density pictures are projections of stored
fields; the stills are the committed EEVEE renders, cropped.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle
from PIL import Image

from formfollowsforce.problems import chair_bone

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "media" / "readme"
INK = "#2b2a28"
ACCENT = "#c8553d"
PAPER = "#f4f1ec"


def _node_xyz(nids, shape):
    nelx, nely, nelz = shape
    ny, nz = nely + 1, nelz + 1
    ix, rem = np.divmod(nids, ny * nz)
    iy, iz = np.divmod(rem, nz)
    return ix, iy, iz


def _load_panel(ax, shape):
    """Side view (x = depth, z = height) of the chair problem: loads, supports, forced solid."""
    problem = chair_bone(*shape, backrest_pad=True)
    nelx, nely, nelz = shape
    ax.add_patch(Rectangle((0, 0), nelx, nelz, fill=False, ec=INK, lw=1.0, ls=(0, (4, 3))))
    void = problem.passive_void.any(axis=1)
    solid = problem.passive_solid.any(axis=1)
    ax.contourf(np.arange(nelx) + 0.5, np.arange(nelz) + 0.5, void.T.astype(float), levels=[0.5, 1.5],
                colors="none", hatches=["////"])
    for c in ax.collections:
        c.set_edgecolor("#b9b2a8")
        c.set_linewidth(0.0)
    ax.imshow(np.where(solid.T, 1.0, np.nan), origin="lower", cmap="Greys", vmin=0, vmax=1,
              extent=(0, nelx, 0, nelz), interpolation="nearest")
    f = problem.forces
    sit = np.flatnonzero(np.abs(f[2::3, 0]) > 0)
    ix, _, iz = _node_xyz(sit, shape)
    xs = np.unique(ix)
    for x in xs[:: max(1, len(xs) // 6)]:
        z = iz[ix == x].max()
        ax.add_patch(FancyArrowPatch((x, z + 11), (x, z + 0.8), arrowstyle="-|>", mutation_scale=11, color=ACCENT, lw=1.4))
    ax.text(xs.max() + 2.5, iz.max() + 6, "sit", color=ACCENT, ha="left", fontsize=10.5)
    lean = np.flatnonzero(np.abs(f[0::3, 1]) > 0)
    lx, _, lz = _node_xyz(lean, shape)
    zs = np.unique(lz)
    for z in zs[:: max(1, len(zs) // 4)]:
        x = lx[lz == z].min()
        ax.add_patch(FancyArrowPatch((x + 10, z), (x + 0.8, z), arrowstyle="-|>", mutation_scale=11, color=ACCENT, lw=1.4))
    ax.text(lx.min() + 11, zs.max() + 1.5, "lean", color=ACCENT, fontsize=10.5)
    fixed = np.flatnonzero(problem.fixed[2::3])
    fx, _, fz = _node_xyz(fixed, shape)
    for x in np.unique(fx)[::3]:
        ax.add_patch(Polygon([(x - 1.2, -2.4), (x + 1.2, -2.4), (x, 0)], closed=True, color=INK))
    ax.text(nelx / 2, -7.5, "black: forced solid   hatched: kept empty   ▲ supports", ha="center", fontsize=8.5, color="#6b6660")
    ax.set_xlim(-3, nelx + 3)
    ax.set_ylim(-10, nelz + 15)
    ax.set_aspect("equal")
    ax.axis("off")


def _density_panel(ax, field):
    side = field.mean(axis=1)  # mean through the width
    ax.imshow(side.T, origin="lower", cmap="bone_r", vmin=0, vmax=0.55, interpolation="bilinear")
    ax.set_aspect("equal")
    ax.axis("off")


def _crop(path: Path, box=(0.2, 0.1, 0.8, 0.92)) -> Image.Image:
    im = Image.open(path).convert("RGB")
    w, h = im.size
    return im.crop((int(box[0] * w), int(box[1] * h), int(box[2] * w), int(box[3] * h)))


def pipeline() -> Path:
    opt = np.load(ROOT / "results" / "chair_bone_round4_opt.npz")
    frames = opt["frames"]
    meta = json.loads((ROOT / "results" / "chair_bone_round4_opt.json").read_text())
    store_every = int(meta["params"].get("store_every", 2))
    picks = [1, 8, len(frames) - 1]
    fig = plt.figure(figsize=(16, 4.6), facecolor=PAPER)
    titles = ["1  Load case", f"2  Iteration {picks[0] * store_every}",
              f"3  Iteration {picks[1] * store_every}", f"4  Iteration {meta['optimization'].get('iterations', 100)}",
              "5  Binary field, meshed"]
    subtitles = ["what the chair must carry", "uniform gray start: density 0..1", "material moves to the load paths",
                 "near 0/1 after projection", "threshold, reanalyze, STL"]
    axes = [fig.add_axes([0.005 + i * 0.199, 0.04, 0.19, 0.74]) for i in range(5)]
    _load_panel(axes[0], frames.shape[1:])
    for ax, k in zip(axes[1:4], picks):
        _density_panel(ax, frames[k])
    axes[4].imshow(_crop(ROOT / "media" / "renders" / "chair_bone_round4_scale.png", (0.28, 0.14, 0.74, 0.9)))
    axes[4].axis("off")
    for i, (t, s) in enumerate(zip(titles, subtitles)):
        x = 0.005 + i * 0.199 + 0.095
        fig.text(x, 0.93, t, ha="center", fontsize=13, color=INK, weight="bold")
        fig.text(x, 0.865, s, ha="center", fontsize=10.5, color="#6b6660")
        if i < 4:
            fig.text(0.005 + (i + 1) * 0.199 - 0.006, 0.42, "→", fontsize=22, color="#a39d94", ha="center")
    fig.text(0.995, 0.012, "Round-4 bone-chair run, 48×32×64 voxels. Panels 2–4: mean density through the width. Panel 5: Blender render of the STL. Simulation, not a print.",
             ha="right", fontsize=8.5, color="#8a847b")
    out = OUT / "pipeline.png"
    fig.savefig(out, dpi=130, facecolor=PAPER)
    plt.close(fig)
    return out


# Crop boxes as fractions of the 1600 x 1200 stills (render_blender.render_one frames
# every object the same way, so one box per object fits both of its stills).
PAIRS = {
    "chair_rib": ("chair_rib_scale.png", "chair_rib_baseline_scale.png", (0.27, 0.12, 0.73, 0.84)),
    "chair_bone": ("chair_bone_scale.png", "chair_bone_baseline_scale.png", (0.25, 0.12, 0.75, 0.84)),
    "lamp": ("lamp_scale.png", "lamp_baseline_scale.png", (0.33, 0.12, 0.67, 0.84)),
    "bridge": ("bridge_scale.png", "bridge_baseline_scale.png", (0.14, 0.28, 0.86, 0.72)),
}


def pairs() -> list[Path]:
    """Optimized and baseline stills side by side, cropped to the object, same crop for both."""
    out_dir = OUT / "pairs"
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for name, (opt, base, box) in PAIRS.items():
        a = _crop(ROOT / "media" / "renders" / opt, box)
        b = _crop(ROOT / "media" / "renders" / base, box)
        gap = 10
        sheet = Image.new("RGB", (a.width * 2 + gap, a.height), (244, 241, 236))
        sheet.paste(a, (0, 0))
        sheet.paste(b, (a.width + gap, 0))
        sheet.thumbnail((1400, 1400))
        path = out_dir / f"{name}.jpg"
        sheet.save(path, quality=88, optimize=True)
        written.append(path)
    return written


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    print(pipeline())
    for p in pairs():
        print(p)


if __name__ == "__main__":
    main()
