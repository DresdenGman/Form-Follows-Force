"""Round 4 chair figures: round 3 vs round 4 vs the matched baseline.

Matplotlib shaded mesh previews of the STL files, not Blender renders (no
Blender was available on the machine that ran round 4). Numbers in the
captions are read from results/round4_chair.json, never typed in.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import trimesh
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "media" / "previews" / "chair_bone_round3_vs_round4.png"


def _draw(ax, path: Path, title: str, caption: str, span: float, azim: float = -58, elev: float = 16) -> None:
    mesh = trimesh.load_mesh(path)
    verts = np.asarray(mesh.vertices)
    verts = verts - np.array([verts[:, 0].mean(), verts[:, 1].mean(), verts[:, 2].min()])
    tri = verts[np.asarray(mesh.faces)]
    normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    normals /= np.linalg.norm(normals, axis=1, keepdims=True) + 1e-12
    light = np.array([0.35, -0.55, 0.76])
    light /= np.linalg.norm(light)
    shade = np.clip(normals @ light, 0, 1)
    color = np.array([0.90, 0.82, 0.70])
    rgba = np.clip(0.22 + 0.78 * shade[:, None] * color, 0, 1)
    ax.add_collection3d(Poly3DCollection(tri, facecolors=rgba, edgecolors="none", linewidths=0))
    ax.set_xlim(-span, span)
    ax.set_ylim(-span, span)
    ax.set_zlim(0, 2 * span)
    ax.view_init(elev=elev, azim=azim)
    ax.set_axis_off()
    ax.set_facecolor("#f4efe6")
    ax.set_title(title, color="#1c1a17", fontsize=13, pad=2)
    ax.text2D(0.5, -0.02, caption, transform=ax.transAxes, ha="center", va="top", fontsize=9.5, color="#3a3630")


def main() -> None:
    data = json.loads((ROOT / "results" / "round4_chair.json").read_text())
    cmp_ = data["round3_vs_round4"]
    r3, r4 = cmp_["round3"], cmp_["round4"]
    base = data["baseline"]
    fig = plt.figure(figsize=(16, 7.4), dpi=130)
    fig.patch.set_facecolor("#f4efe6")
    span = 100.0
    panels = [
        (
            ROOT / "models" / "chair_bone_scale.stl",
            "Round 3 (reported until now)",
            f"36×24×48, {r3['solid_elements']} solids, {r3['solid_volume_cm3']:.1f} cm³\n"
            f"median member {r3['thickness']['median_mm']:.1f} mm · sit deflection {r3['sit_deflection_mm']:.2e} mm",
        ),
        (
            ROOT / "models" / "chair_bone_round4_scale.stl",
            "Round 4",
            f"{'×'.join(str(n) for n in data['grid'])}, {r4['solid_elements']} solids, {r4['solid_volume_cm3']:.1f} cm³\n"
            f"median member {r4['thickness']['median_mm']:.1f} mm · sit deflection {r4['sit_deflection_mm']:.2e} mm",
        ),
        (
            ROOT / "models" / "chair_bone_round4_baseline_scale.stl",
            "Round 4 baseline (same solid count)",
            f"{base['solid_elements']} solids (delta {base['delta_elements']})\n"
            f"baseline / optimized compliance = {data['stiffness_ratio_baseline_over_optimized_binary']:.2f}",
        ),
    ]
    for i, (path, title, caption) in enumerate(panels):
        ax = fig.add_subplot(1, 3, i + 1, projection="3d")
        _draw(ax, path, title, caption, span)
    fig.suptitle(
        "Bone chair scale model, 135 × 90 × 180 mm domain, 2000 g sit case. Linear-elastic simulation, "
        "PLA datasheet modulus 3250 MPa (not measured). Matplotlib mesh preview, not a Blender render.",
        fontsize=10.5,
        color="#1c1a17",
        y=0.98,
    )
    fig.subplots_adjust(left=0.01, right=0.99, top=0.9, bottom=0.1, wspace=0.02)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(OUT)


if __name__ == "__main__":
    main()
