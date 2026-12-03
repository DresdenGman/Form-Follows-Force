"""Command line for Form Follows Force."""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

from formfollowsforce.portfolio import build_portfolio
from formfollowsforce.problems import mbb_beam
from formfollowsforce.promo import make_promo
from formfollowsforce.topopt import optimize


def _cmd_benchmark(args: argparse.Namespace) -> int:
    problem = mbb_beam(60, 20)
    print("Half MBB, 60×20, volfrac 0.5, penal 3, rmin 2.4, sensitivity filter")
    res = optimize(
        problem.forces, problem.fixed,
        nelx=60, nely=20, volfrac=0.5, penal=3.0, rmin=2.4,
        filter_mode="sensitivity", maxiter=400, change_tol=0.01,
        store_every=0, verbose=True,
    )
    published = 216.81
    print(
        f"printed compliance {res.compliance_printed:.4f}  "
        f"(Andreassen et al. 2011 Fig. 3: {published})  "
        f"error {res.compliance_printed - published:+.4f}"
    )
    print(json.dumps(res.summary(), indent=2))
    return 0


def _write_manifest(root: Path) -> None:
    stills = []
    for name, az, el in (
        ("chair_rib_scale.stl", 48, 12),
        ("chair_rib_baseline_scale.stl", 48, 12),
        ("chair_bone_scale.stl", 36, 16),
        ("chair_bone_baseline_scale.stl", 36, 16),
        ("lamp_scale.stl", 28, 14),
        ("lamp_baseline_scale.stl", 28, 14),
        ("lamp_voronoi_scale.stl", 28, 14),
        ("bridge_scale.stl", 62, 16),
        ("bridge_baseline_scale.stl", 62, 16),
        ("bridge_graded_gyroid_scale.stl", 62, 16),
        ("coupon_gyroid.stl", 40, 22),
        ("coupon_cartesian_grid.stl", 40, 22),
    ):
        if (root / "models" / name).exists():
            stills.append({"stl": f"models/{name}", "png": name.replace(".stl", ".png"), "azimuth": az, "elevation": el})
    hero = []
    for name in ("chair_bone_scale.stl", "lamp_scale.stl", "bridge_graded_gyroid_scale.stl"):
        if (root / "models" / name).exists():
            hero.append({"stl": f"models/{name}"})
    if len(hero) < 3:
        hero = []
        for name in ("chair_rib_scale.stl", "lamp_scale.stl", "bridge_scale.stl"):
            if (root / "models" / name).exists():
                hero.append({"stl": f"models/{name}"})
    turntable = None
    for name in ("chair_bone_scale.stl", "chair_rib_scale.stl"):
        if (root / "models" / name).exists():
            turntable = f"models/{name}"
            break
    manifest = {"stills": stills, "hero": hero, "turntable": turntable}
    path = root / "results" / "render_manifest.json"
    path.write_text(json.dumps(manifest, indent=2) + "\n")


def _cmd_render(args: argparse.Namespace) -> int:
    root = Path(args.root).resolve()
    _write_manifest(root)
    blender = shutil.which("blender")
    if blender is None:
        print("blender is not installed; matplotlib previews in media/previews are the renders")
        return 0
    script = root / "scripts" / "render_blender.py"
    subprocess.run([blender, "-b", "-P", str(script), "--", "--root", str(root)], check=True)
    frames = root / "media" / "animations" / "turntable_frames"
    mp4 = root / "media" / "animations" / "turntable.mp4"
    if frames.exists() and shutil.which("ffmpeg"):
        subprocess.run(
            [
                "ffmpeg", "-y", "-framerate", "8",
                "-i", str(frames / "frame_%02d.png"),
                "-pix_fmt", "yuv420p", "-movflags", "+faststart",
                str(mp4),
            ],
            check=True,
        )
    return 0


def _cmd_promo(args: argparse.Namespace) -> int:
    paths = make_promo(Path(args.root).resolve())
    for path in paths:
        print(path)
    return 0


def _cmd_portfolio(args: argparse.Namespace) -> int:
    root = Path(args.root).resolve()
    build_portfolio(root, quick=args.quick)
    if not args.skip_render:
        try:
            _cmd_render(argparse.Namespace(root=str(root)))
        except subprocess.CalledProcessError as exc:
            print(f"Blender render failed ({exc.returncode}). Matplotlib previews were kept.")
    if not args.skip_promo:
        _cmd_promo(argparse.Namespace(root=str(root)))
    _stage_site(root)
    return 0


def _stage_site(root: Path) -> None:
    """Copy gallery images and a few meshes into docs/ so GitHub Pages can serve them."""
    docs = root / "docs" / "assets"
    gallery = docs / "gallery"
    gallery.mkdir(parents=True, exist_ok=True)
    wanted = [
        "media/renders/hero.png",
        "media/renders/chair_bone_scale.png",
        "media/renders/chair_rib_scale.png",
        "media/renders/lamp_scale.png",
        "media/renders/bridge_scale.png",
        "media/renders/bridge_graded_gyroid_scale.png",
        "media/previews/chair_bone.png",
        "media/previews/chair_rib.png",
        "media/previews/lamp.png",
        "media/previews/bridge.png",
        "media/previews/bridge_graded.png",
        "media/benchmark/mbb_sensitivity.png",
        "media/benchmark/mbb_convergence.gif",
        "media/genome/chair_genome.png",
        "media/fields/chair_profile.png",
        "media/fields/bridge_stress.png",
        "media/promo/poster.png",
        "media/promo/infographic.png",
        "media/promo/banner.png",
        "media/animations/chair_profile.gif",
        "media/animations/turntable.mp4",
    ]
    for rel in wanted:
        src = root / rel
        if src.exists():
            target = gallery / src.name
            shutil.copyfile(src, target)
    model_dir = docs / "models"
    model_dir.mkdir(parents=True, exist_ok=True)
    for name in (
        "chair_rib_scale.stl",
        "chair_bone_scale.stl",
        "lamp_scale.stl",
        "bridge_scale.stl",
        "bridge_graded_gyroid_scale.stl",
    ):
        src = root / "models" / name
        if src.exists() and src.stat().st_size < 25_000_000:
            shutil.copyfile(src, model_dir / name)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="fff", description="Form Follows Force")
    sub = parser.add_subparsers(dest="cmd", required=True)

    bench = sub.add_parser("benchmark", help="Reproduce the 60×20 MBB benchmark")
    bench.set_defaults(func=_cmd_benchmark)

    port = sub.add_parser("portfolio", help="Regenerate simulations, meshes, renders, and promo")
    port.add_argument("--root", default=".")
    port.add_argument("--quick", action="store_true", help="Small meshes, for a smoke test")
    port.add_argument("--skip-render", action="store_true")
    port.add_argument("--skip-promo", action="store_true")
    port.set_defaults(func=_cmd_portfolio)

    render = sub.add_parser("render", help="Blender stills, hero, and turntable from models/")
    render.add_argument("--root", default=".")
    render.set_defaults(func=_cmd_render)

    promo = sub.add_parser("promo", help="Poster, infographic, and banner")
    promo.add_argument("--root", default=".")
    promo.set_defaults(func=_cmd_promo)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
