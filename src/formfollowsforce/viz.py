"""Plots and animations. Science figures use a light ground; nothing here is a photo."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image


INK = "#141311"
BONE = "#e6d3b8"
COPPER = "#c4622d"
TEAL = "#1f6e6a"


def save_density(path: Path, density: np.ndarray, title: str, vmin: float = 0.0, vmax: float = 1.0) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(7.2, 4.2), dpi=140)
    if density.ndim == 2:
        ax.imshow(density, origin="lower", cmap="bone_r", vmin=vmin, vmax=vmax, interpolation="nearest")
        ax.set_xlabel("x (elements)")
        ax.set_ylabel("y (elements)")
    else:
        # Three orthogonal slices through the centroid of the mass.
        weights = np.clip(density, 0, None)
        if weights.sum() <= 0:
            ix = iy = iz = [s // 2 for s in density.shape]
        else:
            axes = [weights.sum(axis=tuple(a for a in range(3) if a != i)) for i in range(3)]
            ix, iy, iz = [int(np.argmax(a)) for a in axes]
        slices = [density[ix, :, :].T, density[:, iy, :].T, density[:, :, iz].T]
        labels = [f"x = {ix}", f"y = {iy}", f"z = {iz}"]
        fig.clf()
        fig, axes_m = plt.subplots(1, 3, figsize=(10.5, 3.6), dpi=140)
        for ax, sl, lab in zip(axes_m, slices, labels):
            ax.imshow(sl, origin="lower", cmap="bone_r", vmin=vmin, vmax=vmax, interpolation="nearest")
            ax.set_title(lab, fontsize=10)
            ax.set_xticks([])
            ax.set_yticks([])
        fig.suptitle(title, fontsize=12)
        fig.tight_layout()
        fig.savefig(path, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        return
    ax.set_title(title)
    ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def save_stress(path: Path, stress: np.ndarray, mask: np.ndarray, title: str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    show = np.ma.array(stress, mask=~mask)
    fig, ax = plt.subplots(figsize=(7.2, 4.2), dpi=140)
    if stress.ndim != 2:
        # mid z slice of 3-D, masked
        iz = stress.shape[2] // 2
        show = np.ma.array(stress[:, :, iz].T, mask=~mask[:, :, iz].T)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    im = ax.imshow(show, origin="lower", cmap="magma")
    fig.colorbar(im, ax=ax, fraction=0.046, label="von Mises (simulation, nondimensional)")
    ax.set_title(title)
    ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def save_history(path: Path, history: list[dict], title: str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    it = [h["iteration"] for h in history]
    c = [h["compliance"] for h in history]
    v = [h["volume_fraction_designable"] for h in history]
    fig, ax1 = plt.subplots(figsize=(6.4, 3.6), dpi=140)
    ax1.plot(it, c, color=COPPER, lw=2.0, label="compliance")
    ax1.set_xlabel("iteration")
    ax1.set_ylabel("compliance", color=COPPER)
    ax2 = ax1.twinx()
    ax2.plot(it, v, color=TEAL, lw=1.6, label="volume fraction")
    ax2.set_ylabel("designable volume fraction", color=TEAL)
    ax1.set_title(title)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def save_bars(path: Path, labels: list[str], series: dict[str, list[float]], title: str, ylabel: str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(7.4, 4.0), dpi=140)
    x = np.arange(len(labels))
    width = 0.8 / max(1, len(series))
    colors = [COPPER, TEAL, "#3d4c5c", "#d4a017"]
    for i, (name, values) in enumerate(series.items()):
        ax.bar(x + i * width, values, width=width, label=name, color=colors[i % len(colors)])
    ax.set_xticks(x + width * (len(series) - 1) / 2, labels, rotation=15, ha="right")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def density_frame(density: np.ndarray, size=(640, 360)) -> Image.Image:
    """One animation frame. 2-D field, or a max-projection of a 3-D field."""
    field = density if density.ndim == 2 else density.max(axis=1)
    # field is (nely, nelx) or (nelx, nelz) for a y-projection. Orient long side horizontally.
    img = np.clip(field, 0, 1)
    if img.shape[0] > img.shape[1]:
        img = img.T
    # bone on ink
    cmap = plt.get_cmap("magma")
    rgba = (cmap(img) * 255).astype(np.uint8)
    image = Image.fromarray(rgba, mode="RGBA").convert("RGB")
    image = image.resize(size, Image.Resampling.NEAREST)
    return image


def render_mesh_preview(mesh, path: Path, title: str = "", azimuth: float = -58, elevation: float = 18) -> None:
    """Shaded matplotlib preview. Blender replaces these when it is available."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    faces = np.asarray(mesh.faces)
    verts = np.asarray(mesh.vertices)
    if len(faces) > 18000:
        step = int(np.ceil(len(faces) / 18000))
        faces = faces[::step]
    tri = verts[faces]
    normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    normals /= np.linalg.norm(normals, axis=1, keepdims=True) + 1e-12
    light = np.array([0.35, -0.55, 0.76])
    light /= np.linalg.norm(light)
    shade = np.clip(normals @ light, 0, 1)
    color = np.array([0.90, 0.82, 0.70])
    rgba = np.clip(0.22 + 0.78 * shade[:, None] * color, 0, 1)
    fig = plt.figure(figsize=(7.2, 6.4), dpi=140)
    ax = fig.add_subplot(111, projection="3d")
    coll = Poly3DCollection(tri, facecolors=rgba, edgecolors="none", linewidths=0)
    ax.add_collection3d(coll)
    mins, maxs = verts.min(0), verts.max(0)
    center = 0.5 * (mins + maxs)
    span = float((maxs - mins).max()) * 0.55
    ax.set_xlim(center[0] - span, center[0] + span)
    ax.set_ylim(center[1] - span, center[1] + span)
    ax.set_zlim(center[2] - span, center[2] + span)
    ax.view_init(elev=elevation, azim=azimuth)
    ax.set_axis_off()
    ax.set_title(title, color="#1c1a17", fontsize=12, pad=8)
    fig.patch.set_facecolor("#f4efe6")
    fig.tight_layout()
    fig.savefig(path, dpi=140, facecolor=fig.get_facecolor())
    plt.close(fig)


def write_animation(frames: list[np.ndarray], gif_path: Path, mp4_path: Path | None = None, fps: int = 12) -> None:
    gif_path = Path(gif_path)
    gif_path.parent.mkdir(parents=True, exist_ok=True)
    images = [density_frame(f) for f in frames]
    images[0].save(gif_path, save_all=True, append_images=images[1:], duration=int(1000 / fps), loop=0)
    if mp4_path is not None:
        import shutil
        import subprocess
        import tempfile

        if shutil.which("ffmpeg") is None:
            return
        mp4_path = Path(mp4_path)
        with tempfile.TemporaryDirectory() as tmp:
            for i, im in enumerate(images):
                im.save(Path(tmp) / f"f{i:04d}.png")
            subprocess.run(
                [
                    "ffmpeg", "-y", "-framerate", str(fps),
                    "-i", str(Path(tmp) / "f%04d.png"),
                    "-pix_fmt", "yuv420p", "-movflags", "+faststart",
                    str(mp4_path),
                ],
                check=True, capture_output=True,
            )
