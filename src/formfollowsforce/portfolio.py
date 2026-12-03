"""Regenerate every simulation, mesh, plot, and machine-readable result.

Run ``fff portfolio`` from the repository root. ``--quick`` is a short path
through the same code, used to smoke-test the pipeline; the numbers in
``results/`` that the paper quotes come from a full run.
"""

from __future__ import annotations

import csv
import json
import platform
import time
from pathlib import Path

import numpy as np
from scipy import ndimage

from formfollowsforce import __version__
from formfollowsforce.geometry import (
    extrude_chair_profile,
    graded_gyroid_in_density,
    lamp_fields,
    mesh_from_density,
    mesh_lamp_piece,
)
from formfollowsforce.meshing import field_to_mesh, save_mesh, scale_mesh, smooth_binary
from formfollowsforce.problems import (
    bridge,
    cantilever,
    chair_bone,
    chair_profile,
    conventional_bridge,
    conventional_chair_3d,
    conventional_chair_profile,
    conventional_lamp,
    lamp_stand,
    mbb_beam,
)
from formfollowsforce.topopt import optimize, reanalyze
from formfollowsforce.tpms import gyroid, sample_grid
from formfollowsforce.viz import render_mesh_preview, save_bars, save_density, save_history, save_stress, write_animation


def _json_default(obj):
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    if isinstance(obj, Path):
        return str(obj)
    raise TypeError(type(obj))


def _write(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, default=_json_default) + "\n")


def _scalars(report: dict) -> dict:
    skip = {"von_mises", "displacement", "field"}
    return {k: v for k, v in report.items() if k not in skip}


def _analyze_pair(problem, density, label: str) -> dict:
    """Gray SIMP reanalysis plus a binary threshold that stays connected."""
    gray = reanalyze(density, problem.forces, problem.fixed, threshold=None, penal=3.0)
    chosen = None
    trials = []
    for threshold in (0.30, 0.40, 0.50, 0.60):
        trial = reanalyze(density, problem.forces, problem.fixed, threshold=threshold, penal=1.0)
        row = _scalars(trial)
        trials.append(row)
        if trial["compliance"] > 30.0 * max(gray["compliance"], 1e-9):
            continue
        if chosen is None or trial["compliance"] < chosen["compliance"]:
            chosen = trial
    if chosen is None:
        chosen = reanalyze(density, problem.forces, problem.fixed, threshold=0.30, penal=1.0)
    return {
        "label": label,
        "kind": "simulation",
        "gray_simp": _scalars(gray),
        "binary": _scalars(chosen),
        "threshold_trials": trials,
        "von_mises": chosen["von_mises"],
        "binary_field": chosen["field"],
    }


def _baseline_report(problem, field) -> dict:
    report = reanalyze(field, problem.forces, problem.fixed, threshold=None, penal=1.0)
    return {**_scalars(report), "von_mises": report["von_mises"], "field": report["field"]}


def _history_csv(path: Path, history: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(history[0].keys()))
        writer.writeheader()
        writer.writerows(history)


def _environment() -> dict:
    import scipy
    import matplotlib
    import skimage
    import trimesh

    return {
        "formfollowsforce": __version__,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "matplotlib": matplotlib.__version__,
        "scikit_image": skimage.__version__,
        "trimesh": trimesh.__version__,
        "platform": platform.platform(),
    }


def build_portfolio(root: Path, quick: bool = False) -> dict:
    root = Path(root)
    results = root / "results"
    media = root / "media"
    models = root / "models"
    for path in (results, media, models):
        path.mkdir(parents=True, exist_ok=True)
    started = time.time()
    summary: dict = {
        "kind": "simulation",
        "quick": quick,
        "disclaimer": (
            "Every number in this file is a linear-elastic finite-element simulation. "
            "No physical prototype has been built or load-tested."
        ),
        "environment": _environment(),
        "designs": {},
        "meshes": {},
    }

    print("== MBB benchmark ==")
    summary["benchmarks"] = _benchmarks(results, media, quick=quick)
    print("== cantilever ==")
    _cantilever(results, media, quick=quick)
    print("== chair profile and genome ==")
    profile = _chair_profile(results, media, models, summary, quick=quick)
    print("== bone chair ==")
    _chair_bone(results, media, models, summary, quick=quick)
    print("== lamp ==")
    _lamp(results, media, models, summary, quick=quick)
    print("== bridge ==")
    _bridge(results, media, models, summary, quick=quick)
    print("== lattice coupon ==")
    summary["coupon"] = _coupon(results, media, models, quick=quick)
    summary["profile_note"] = profile
    summary["runtime_seconds"] = round(time.time() - started, 3)
    _write(results / "summary.json", _public_summary(summary))
    _write_numbers_tex(results / "numbers.tex", summary)
    (results / "SUMMARY.md").write_text(_markdown(summary))
    print(f"portfolio data written in {summary['runtime_seconds']} s")
    return summary


def _public_summary(summary: dict) -> dict:
    """Drop volumetric arrays before writing JSON."""
    def scrub(obj):
        if isinstance(obj, dict):
            return {
                k: scrub(v)
                for k, v in obj.items()
                if k not in {"von_mises", "binary_field", "field", "frames"}
            }
        if isinstance(obj, list):
            return [scrub(v) for v in obj]
        return obj

    return scrub(summary)


def _benchmarks(results: Path, media: Path, quick: bool) -> dict:
    out = {}
    cases = [("sensitivity", 2.4, 216.81), ("density", 2.4, 233.71)]
    if quick:
        cases = [("sensitivity", 2.4, 216.81)]
    for mode, rmin, published in cases:
        problem = mbb_beam(60, 20)
        t0 = time.time()
        res = optimize(
            problem.forces, problem.fixed,
            nelx=60, nely=20, volfrac=0.5, penal=3.0, rmin=rmin,
            filter_mode=mode, optimizer="oc", maxiter=400, change_tol=0.01,
            store_every=1, verbose=False,
        )
        record = res.summary()
        record["published_compliance_andreassen_2011_fig3"] = published
        record["abs_error_vs_published_printed"] = abs(res.compliance_printed - published)
        record["seconds"] = round(time.time() - t0, 3)
        record["kind"] = "simulation"
        record["rmin_note"] = "rmin = 0.04 * nelx = 2.4, the Figure 3 setting, not the rmin=1.5 illustration call."
        out[mode] = record
        save_density(media / "benchmark" / f"mbb_{mode}.png", res.xphys, f"MBB half-beam, {mode} filter, c = {res.compliance_printed:.2f}")
        save_history(media / "benchmark" / f"mbb_{mode}_history.png", res.history, f"MBB {mode} filter")
        _history_csv(results / f"mbb_{mode}_history.csv", res.history)
        if mode == "sensitivity":
            write_animation(
                res.frames[::2],
                media / "benchmark" / "mbb_convergence.gif",
                media / "benchmark" / "mbb_convergence.mp4",
                fps=10,
            )
            np.savez_compressed(results / "mbb_sensitivity.npz", xphys=res.xphys)
        print(f"  {mode}: printed {res.compliance_printed:.4f} (published {published}) in {record['seconds']} s")
    _write(results / "benchmarks.json", out)
    return out


def _cantilever(results: Path, media: Path, quick: bool) -> None:
    problem = cantilever(80 if not quick else 40, 40 if not quick else 20)
    res = optimize(
        problem.forces, problem.fixed,
        nelx=problem.nelx, nely=problem.nely, volfrac=0.4, penal=3.0, rmin=2.0,
        filter_mode="density", maxiter=40 if not quick else 12, store_every=2,
    )
    save_density(media / "benchmark" / "cantilever.png", res.xphys, f"Cantilever, density filter, c = {res.compliance:.2f}")
    save_history(media / "benchmark" / "cantilever_history.png", res.history, "Cantilever")


def _chair_profile(results, media, models, summary, quick: bool) -> dict:
    if quick:
        nelx, nely, iters = 36, 48, 18
    else:
        nelx, nely, iters = 64, 84, 80
    problem = chair_profile(nelx, nely)
    res = optimize(
        problem.forces, problem.fixed,
        nelx=nelx, nely=nely, volfrac=0.32, penal=3.0, rmin=2.2,
        filter_mode="heaviside" if not quick else "density",
        maxiter=iters, beta_max=16.0, store_every=2, verbose=False,
        passive_solid=problem.passive_solid, passive_void=problem.passive_void,
    )
    pair = _analyze_pair(problem, res.xphys, "chair_profile")
    binary = pair["binary_field"]
    target = int(binary.sum())
    baseline = conventional_chair_profile(nelx, nely, target, problem)
    base = _baseline_report(problem, baseline)
    ratio = base["compliance"] / pair["binary"]["compliance"]
    record = {
        "optimization": res.summary(),
        "analysis": {k: v for k, v in pair.items() if k not in {"von_mises", "binary_field"}},
        "baseline": {k: v for k, v in base.items() if k not in {"von_mises", "field"}},
        "stiffness_ratio_baseline_over_optimized_binary": ratio,
        "uniform_compliance": res.history[0]["compliance"],
        "note": (
            "Plane-stress simulation of one side frame, unit thickness, E0 = 1, loads summed "
            "over sit and sit-and-lean. The printed chair is this frame extruded twice."
        ),
    }
    summary["designs"]["chair_profile"] = record
    save_density(media / "fields" / "chair_profile.png", res.xphys, "Chair side frame, physical density")
    save_density(media / "fields" / "chair_profile_baseline.png", baseline, "Conventional side frame")
    save_stress(media / "fields" / "chair_profile_stress.png", pair["von_mises"], pair["binary_field"] > 0.5, "Chair frame von Mises, first load case, binary reanalysis")
    save_history(media / "fields" / "chair_profile_history.png", res.history, "Chair side frame")
    _history_csv(results / "chair_profile_history.csv", res.history)
    write_animation(res.frames, media / "animations" / "chair_profile.gif", media / "animations" / "chair_profile.mp4")
    np.savez_compressed(results / "chair_profile.npz", xphys=res.xphys, baseline=baseline)

    pitch = (170.0 if not quick else 120.0) / nely
    volume = extrude_chair_profile(
        res.xphys, pitch, threshold=float(pair["binary"]["threshold"] or 0.5),
        void=problem.passive_void, frame_mm=7.0, gap_mm=96.0,
    )
    base_volume = extrude_chair_profile(
        baseline, pitch, threshold=0.5, void=problem.passive_void, frame_mm=7.0, gap_mm=96.0,
    )
    _emit_extrusion(models, media, summary, "chair_rib", volume, base_volume, pitch, full_height_mm=800.0, title="Rib chair")
    _genome(results, media, quick=quick)
    return {"pitch_mm": pitch, "iterations": res.iterations}


def _genome(results: Path, media: Path, quick: bool) -> None:
    import matplotlib.pyplot as plt

    volfracs = (0.22, 0.32, 0.45) if not quick else (0.25, 0.40)
    rmins = (1.6, 2.4, 3.4) if not quick else (2.0, 3.0)
    nelx, nely = (48, 64) if not quick else (28, 36)
    problem = chair_profile(nelx, nely)
    fig, axes = plt.subplots(len(rmins), len(volfracs), figsize=(3.1 * len(volfracs), 3.4 * len(rmins)), dpi=130)
    axes = np.atleast_2d(axes)
    rows = []
    for i, rmin in enumerate(rmins):
        for j, volfrac in enumerate(volfracs):
            res = optimize(
                problem.forces, problem.fixed,
                nelx=nelx, nely=nely, volfrac=volfrac, penal=3.0, rmin=rmin,
                filter_mode="density", maxiter=28 if not quick else 10, store_every=0,
                passive_solid=problem.passive_solid, passive_void=problem.passive_void,
            )
            ax = axes[i, j]
            ax.imshow(res.xphys, origin="lower", cmap="bone_r", vmin=0, vmax=1, interpolation="nearest")
            ax.set_title(f"f={volfrac:.2f}   rmin={rmin}", fontsize=9)
            ax.set_xticks([])
            ax.set_yticks([])
            rows.append({"volfrac": volfrac, "rmin": rmin, "compliance_final": res.compliance, "iterations": res.iterations})
    fig.suptitle("Chair-frame design genome (density filter, simulation)", fontsize=13)
    fig.tight_layout()
    out = media / "genome" / "chair_genome.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    _write(results / "chair_genome.json", rows)


def _emit_extrusion(models, media, summary, name, volume, baseline, pitch, full_height_mm, title):
    field = smooth_binary(volume, sigma=0.75)
    mesh = field_to_mesh(field, 0.5, pitch, outside=-0.1)
    height = float(mesh.bounds[1, 2] - mesh.bounds[0, 2])
    factor = full_height_mm / height if height else 1.0
    report = save_mesh(mesh, models / f"{name}_scale")
    full = save_mesh(scale_mesh(mesh, factor), models / f"{name}_full")
    base_mesh = field_to_mesh(smooth_binary(baseline, 0.75), 0.5, pitch, outside=-0.1)
    base_report = save_mesh(base_mesh, models / f"{name}_baseline_scale")
    render_mesh_preview(mesh, media / "previews" / f"{name}.png", title=title)
    render_mesh_preview(base_mesh, media / "previews" / f"{name}_baseline.png", title=f"{title}, conventional")
    summary["meshes"][name] = {
        "scale": report,
        "full": full,
        "baseline_scale": base_report,
        "scale_to_full": factor,
        "full_height_target_mm": full_height_mm,
        "units": "millimeter",
    }
    print(f"  mesh {name}: watertight={report['watertight']} faces={report['faces']} extents={report['extents_mm']}")


def _chair_bone(results, media, models, summary, quick: bool) -> None:
    if quick:
        nelx, nely, nelz, iters = 12, 8, 14, 6
    else:
        nelx, nely, nelz, iters = 22, 16, 28, 26
    problem = chair_bone(nelx, nely, nelz)
    t0 = time.time()
    res = optimize(
        problem.forces, problem.fixed,
        nelx=nelx, nely=nely, nelz=nelz, volfrac=0.18, penal=3.0, rmin=1.5,
        filter_mode="density", maxiter=iters, change_tol=0.03, store_every=2,
        passive_solid=problem.passive_solid, passive_void=problem.passive_void,
        mirror="y", verbose=False,
    )
    print(f"  bone chair opt {res.iterations} iters in {time.time()-t0:.1f}s, c={res.compliance:.4g}")
    pair = _analyze_pair(problem, res.xphys, "chair_bone")
    designable = ~(problem.passive_solid | problem.passive_void)
    target = int(pair["binary_field"][designable].sum())
    baseline = conventional_chair_3d(nelx, nely, nelz, target, problem)
    base = _baseline_report(problem, baseline)
    record = {
        "optimization": res.summary(),
        "analysis": {k: v for k, v in pair.items() if k not in {"von_mises", "binary_field"}},
        "baseline": {k: v for k, v in base.items() if k not in {"von_mises", "field"}},
        "stiffness_ratio_baseline_over_optimized_binary": base["compliance"] / pair["binary"]["compliance"],
        "uniform_compliance": res.history[0]["compliance"],
        "seconds": round(time.time() - t0, 3),
        "note": "3-D linear elasticity, two load cases summed, E0 = 1. Mirror symmetry across the width.",
    }
    summary["designs"]["chair_bone"] = record
    save_density(media / "fields" / "chair_bone_slices.png", res.xphys, "Bone chair density slices")
    save_history(media / "fields" / "chair_bone_history.png", res.history, "Bone chair")
    _history_csv(results / "chair_bone_history.csv", res.history)
    write_animation(res.frames, media / "animations" / "chair_bone.gif", media / "animations" / "chair_bone.mp4", fps=8)
    np.savez_compressed(results / "chair_bone.npz", xphys=res.xphys, baseline=baseline)
    pitch = 180.0 / nelz
    zoom = 2 if quick else 3
    fine = ndimage.zoom(res.xphys, zoom, order=1)
    void = ndimage.zoom(problem.passive_void.astype(float), zoom, order=0) > 0.4
    fine_base = ndimage.zoom(baseline, zoom, order=0)
    _emit_density_mesh(
        models, media, summary, "chair_bone", fine, fine_base, pitch / zoom, void,
        full_height_mm=820.0, title="Bone chair", threshold=float(pair["binary"]["threshold"] or 0.5),
    )


def _emit_density_mesh(models, media, summary, name, density, baseline, pitch, void, full_height_mm, title, threshold):
    mesh = mesh_from_density(density, pitch, threshold=threshold, void=void, sigma=0.8)
    height = float(mesh.bounds[1, 2] - mesh.bounds[0, 2])
    factor = full_height_mm / max(height, 1e-9)
    report = save_mesh(mesh, models / f"{name}_scale")
    full = save_mesh(scale_mesh(mesh, factor), models / f"{name}_full")
    base_mesh = mesh_from_density(baseline, pitch, threshold=0.5, void=void, sigma=0.6)
    base_report = save_mesh(base_mesh, models / f"{name}_baseline_scale")
    render_mesh_preview(mesh, media / "previews" / f"{name}.png", title=title)
    render_mesh_preview(base_mesh, media / "previews" / f"{name}_baseline.png", title=f"{title}, conventional")
    summary["meshes"][name] = {
        "scale": report, "full": full, "baseline_scale": base_report,
        "scale_to_full": factor, "full_height_target_mm": full_height_mm, "units": "millimeter",
    }
    print(f"  mesh {name}: watertight={report['watertight']} faces={report['faces']}")


def _lamp(results, media, models, summary, quick: bool) -> None:
    if quick:
        nelx, nely, nelz, iters = 8, 8, 12, 5
    else:
        nelx, nely, nelz, iters = 14, 14, 30, 24
    problem = lamp_stand(nelx, nely, nelz)
    t0 = time.time()
    res = optimize(
        problem.forces, problem.fixed,
        nelx=nelx, nely=nely, nelz=nelz, volfrac=0.28, penal=3.0, rmin=1.5,
        filter_mode="density", maxiter=iters, change_tol=0.03, store_every=2,
        passive_solid=problem.passive_solid, passive_void=problem.passive_void,
        mirror="xy", verbose=False,
    )
    print(f"  lamp opt {res.iterations} iters in {time.time()-t0:.1f}s c={res.compliance:.4g}")
    pair = _analyze_pair(problem, res.xphys, "lamp_stand")
    designable = ~(problem.passive_solid | problem.passive_void)
    target = int(pair["binary_field"][designable].sum())
    baseline = conventional_lamp(nelx, nely, nelz, max(target, 1), problem)
    base = _baseline_report(problem, baseline)
    summary["designs"]["lamp_stand"] = {
        "optimization": res.summary(),
        "analysis": {k: v for k, v in pair.items() if k not in {"von_mises", "binary_field"}},
        "baseline": {k: v for k, v in base.items() if k not in {"von_mises", "field"}},
        "stiffness_ratio_baseline_over_optimized_binary": base["compliance"] / pair["binary"]["compliance"],
        "uniform_compliance": res.history[0]["compliance"],
        "seconds": round(time.time() - t0, 3),
        "note": "Stand only. Shade weight is load case 1; load case 2 adds a lateral bump. E0 = 1.",
    }
    save_density(media / "fields" / "lamp_stand_slices.png", res.xphys, "Lamp stand density slices")
    save_history(media / "fields" / "lamp_stand_history.png", res.history, "Lamp stand")
    _history_csv(results / "lamp_stand_history.csv", res.history)
    np.savez_compressed(results / "lamp_stand.npz", xphys=res.xphys, baseline=baseline)
    pitch = 160.0 / nelz
    fields = lamp_fields(
        (res.xphys >= (pair["binary"]["threshold"] or 0.5)).astype(float),
        pitch,
        shade_height_mm=95.0 if not quick else 40.0,
        shade_radius_mm=58.0 if not quick else 28.0,
        shade_pitch=1.8 if not quick else 2.6,
        period_mm=14.0,
        shell_t=0.62,
    )
    base_fields = lamp_fields(
        (baseline >= 0.5).astype(float),
        pitch,
        shade_height_mm=95.0 if not quick else 40.0,
        shade_radius_mm=58.0 if not quick else 28.0,
        shade_pitch=fields["pitch"],
        period_mm=14.0,
        shell_t=0.62,
    )
    shade_pitch = fields["pitch"]
    lamp_mesh = mesh_lamp_piece(fields["lamp"], shade_pitch, sigma=0.55)
    base_mesh = mesh_lamp_piece(np.maximum(base_fields["stand"] >= 0.5, base_fields["plain_shade"]), shade_pitch, sigma=0.45)
    vor_mesh = mesh_lamp_piece(np.maximum(fields["stand"] >= 0.5, fields["voronoi_shade"]), shade_pitch, sigma=0.4)
    height = float(lamp_mesh.bounds[1, 2] - lamp_mesh.bounds[0, 2])
    factor = 430.0 / max(height, 1e-9)
    summary["meshes"]["lamp"] = {
        "scale": save_mesh(lamp_mesh, models / "lamp_scale"),
        "full": save_mesh(scale_mesh(lamp_mesh, factor), models / "lamp_full"),
        "baseline_scale": save_mesh(base_mesh, models / "lamp_baseline_scale"),
        "voronoi_scale": save_mesh(vor_mesh, models / "lamp_voronoi_scale"),
        "scale_to_full": factor,
        "full_height_target_mm": 430.0,
        "units": "millimeter",
        "shade_note": "Gyroid sheet clipped to a flared drum. Voronoi file swaps the shade lattice.",
    }
    render_mesh_preview(lamp_mesh, media / "previews" / "lamp.png", title="Lamp, gyroid shade")
    render_mesh_preview(base_mesh, media / "previews" / "lamp_baseline.png", title="Lamp, conventional")
    render_mesh_preview(vor_mesh, media / "previews" / "lamp_voronoi.png", title="Lamp, Voronoi shade")
    print(f"  lamp watertight={summary['meshes']['lamp']['scale']['watertight']}")


def _bridge(results, media, models, summary, quick: bool) -> None:
    if quick:
        nelx, nely, nelz, iters = 20, 6, 8, 6
    else:
        nelx, nely, nelz, iters = 48, 10, 14, 28
    problem = bridge(nelx, nely, nelz)
    t0 = time.time()
    res = optimize(
        problem.forces, problem.fixed,
        nelx=nelx, nely=nely, nelz=nelz, volfrac=0.32, penal=3.0, rmin=1.8,
        filter_mode="density", maxiter=iters, change_tol=0.03, store_every=2,
        passive_solid=problem.passive_solid, mirror="y", verbose=False,
    )
    print(f"  bridge opt {res.iterations} iters in {time.time()-t0:.1f}s c={res.compliance:.4g}")
    pair = _analyze_pair(problem, res.xphys, "bridge")
    deck = problem.passive_solid
    target = int(((pair["binary_field"] >= 0.5) & ~deck).sum())
    baseline = conventional_bridge(nelx, nely, nelz, max(target, 1), deck)
    base = _baseline_report(problem, baseline)
    summary["designs"]["bridge"] = {
        "optimization": res.summary(),
        "analysis": {k: v for k, v in pair.items() if k not in {"von_mises", "binary_field"}},
        "baseline": {k: v for k, v in base.items() if k not in {"von_mises", "field"}},
        "stiffness_ratio_baseline_over_optimized_binary": base["compliance"] / pair["binary"]["compliance"],
        "uniform_compliance": res.history[0]["compliance"],
        "seconds": round(time.time() - t0, 3),
        "note": (
            "3-D simulation. Passive deck stays. Load cases: uniform crowd and quarter-span crowd. "
            "This is a scale-model study, not an engineered footbridge."
        ),
    }
    save_density(media / "fields" / "bridge_slices.png", res.xphys, "Bridge density slices")
    save_stress(
        media / "fields" / "bridge_stress.png",
        pair["von_mises"],
        pair["binary_field"] > 0.5,
        "Bridge von Mises, uniform crowd, binary reanalysis",
    )
    save_history(media / "fields" / "bridge_history.png", res.history, "Bridge")
    _history_csv(results / "bridge_history.csv", res.history)
    write_animation(res.frames, media / "animations" / "bridge.gif", media / "animations" / "bridge.mp4", fps=8)
    np.savez_compressed(results / "bridge.npz", xphys=res.xphys, baseline=baseline)
    pitch = 240.0 / nelx
    _emit_density_mesh(
        models, media, summary, "bridge", res.xphys, baseline, pitch, None,
        full_height_mm=pitch * nelz * (5000.0 / 240.0),
        title="Bridge",
        threshold=float(pair["binary"]["threshold"] or 0.5),
    )
    summary["meshes"]["bridge"]["scale_span_mm"] = 240.0
    summary["meshes"]["bridge"]["concept_span_mm"] = 5000.0
    summary["meshes"]["bridge"]["scale_to_full_span"] = 5000.0 / 240.0
    # The shared emitter scaled by structural depth. A bridge is known by its span,
    # so the full-size file is rewritten from that ratio.
    span_factor = 5000.0 / 240.0
    import trimesh
    scale_mesh_obj = trimesh.load(models / "bridge_scale.stl")
    summary["meshes"]["bridge"]["full"] = save_mesh(scale_mesh(scale_mesh_obj, span_factor), models / "bridge_full")
    summary["meshes"]["bridge"]["scale_to_full"] = span_factor

    solid, fine_pitch = graded_gyroid_in_density(
        res.xphys, pitch, zoom=2 if quick else 3, period_mm=12.0,
        deck_layers=2,
    )
    graded = field_to_mesh(smooth_binary(solid, 0.6), 0.5, fine_pitch, outside=-0.1)
    summary["meshes"]["bridge_graded_gyroid"] = {
        "scale": save_mesh(graded, models / "bridge_graded_gyroid_scale"),
        "units": "millimeter",
        "note": "Mid-density webs become a gyroid sheet. The deck stays solid. Geometric grading, not de-homogenization.",
    }
    render_mesh_preview(graded, media / "previews" / "bridge_graded.png", title="Bridge, stress-graded gyroid")
    print(f"  graded watertight={summary['meshes']['bridge_graded_gyroid']['scale']['watertight']}")


def _coupon(results, media, models, quick: bool) -> dict:
    n = 14 if quick else 18
    x, y, z = sample_grid((n, n, n), 1.0)
    phi = gyroid(x, y, z, period=n / 2)
    gyroid_solid = np.abs(phi) <= 0.55
    skel = np.zeros((n, n, n), dtype=bool)
    skel[::4, :, :] = True
    skel[:, ::4, :] = True
    skel[:, :, ::4] = True
    dist = ndimage.distance_transform_edt(~skel)
    grid = dist <= 0.9
    # Nudge the grid radius so the two coupons have closer volume fractions.
    target = float(gyroid_solid.mean())
    for radius in np.linspace(0.6, 1.6, 8):
        trial = dist <= radius
        if trial.mean() >= target:
            grid = trial
            break
    reports = {}
    for name, solid in ("gyroid", gyroid_solid), ("cartesian_grid", grid):
        reports[name] = _compression(solid)
        field = smooth_binary(solid, 0.55)
        mesh = field_to_mesh(field, 0.5, pitch=4.0, outside=-0.1)  # 4 mm cells → a small coupon
        reports[name]["mesh"] = save_mesh(mesh, models / f"coupon_{name}")
        render_mesh_preview(mesh, media / "previews" / f"coupon_{name}.png", title=f"Coupon: {name}")
    g, c = reports["gyroid"], reports["cartesian_grid"]
    out = {
        "kind": "simulation",
        "gyroid": {k: v for k, v in g.items() if k != "mesh"} | {"mesh": g["mesh"]},
        "cartesian_grid": {k: v for k, v in c.items() if k != "mesh"} | {"mesh": c["mesh"]},
        "note": (
            "Same outer cube, bottom face fixed, top face loaded by a unit compressive force. "
            "E0 = 1. A lower compliance is a stiffer coupon. Volume fractions are close but not identical; "
            "compare compliance per unit solid volume as well."
        ),
    }
    out["gyroid"]["compliance_per_solid_volume"] = g["compliance"] / max(g["volume_elements"], 1e-9)
    out["cartesian_grid"]["compliance_per_solid_volume"] = c["compliance"] / max(c["volume_elements"], 1e-9)
    save_bars(
        media / "fields" / "coupon_compliance.png",
        ["gyroid", "grid"],
        {"compliance / solid volume": [
            out["gyroid"]["compliance_per_solid_volume"],
            out["cartesian_grid"]["compliance_per_solid_volume"],
        ]},
        "Lattice coupon, compression (simulation)",
        "compliance per solid element",
    )
    return out


def _compression(solid: np.ndarray) -> dict:
    from formfollowsforce.fem3d import ndof

    nel = solid.shape[0]
    assert solid.shape == (nel, nel, nel)
    n = ndof(nel, nel, nel)
    ny = nz = nel + 1
    fixed = np.zeros(n, dtype=bool)
    forces = np.zeros(n)
    top_nodes = []
    for ix in range(nel + 1):
        for iy in range(nel + 1):
            nid0 = ix * ny * nz + iy * nz + 0
            fixed[3 * nid0 : 3 * nid0 + 3] = True
            nid1 = ix * ny * nz + iy * nz + nel
            top_nodes.append(nid1)
    share = -1.0 / len(top_nodes)
    for nid in top_nodes:
        forces[3 * nid + 2] += share
    report = reanalyze(solid.astype(float), forces, fixed, threshold=None, penal=1.0)
    return _scalars(report)


def _markdown(summary: dict) -> str:
    lines = [
        "# Simulation summary",
        "",
        summary["disclaimer"],
        "",
        "Regenerated by `fff portfolio`. Do not edit by hand.",
        "",
        "## MBB benchmark",
        "",
        "Published targets are Andreassen et al. 2011, Figure 3, 60×20, volume fraction 0.5, penal 3, rmin 2.4.",
        "",
    ]
    for mode, row in summary.get("benchmarks", {}).items():
        lines.append(
            f"- **{mode} filter:** printed compliance {row['compliance_printed']:.4f}, "
            f"final reanalysis {row['compliance_final']:.4f}, "
            f"published {row['published_compliance_andreassen_2011_fig3']}, "
            f"absolute error {row['abs_error_vs_published_printed']:.4f}, "
            f"{row['iterations']} iterations."
        )
    lines += ["", "## Designs", ""]
    for name, row in summary.get("designs", {}).items():
        binary = row["analysis"]["binary"]["compliance"]
        base = row["baseline"]["compliance"]
        ratio = row["stiffness_ratio_baseline_over_optimized_binary"]
        match = row.get("volume_match") or {}
        match_txt = ""
        if match:
            match_txt = (
                f" Solid elements {match.get('optimized_solid_elements')} optimized vs "
                f"{match.get('baseline_solid_elements')} baseline"
                f" (delta {match.get('delta_elements')}, matched={match.get('matched')})."
            )
        lines.append(
            f"- **{name}:** optimized binary compliance {binary:.4g}, "
            f"conventional baseline {base:.4g}, "
            f"baseline/optimized = {ratio:.3f}, "
            f"uniform-start compliance {row['uniform_compliance']:.4g}, "
            f"binary volume fraction {row['analysis']['binary']['volume_fraction']:.3f}, "
            f"p95 von Mises (first load, solid) {row['analysis']['binary']['p95_von_mises_solid']:.4g}."
            f"{match_txt}"
        )
    if "coupon" in summary:
        g = summary["coupon"]["gyroid"]
        c = summary["coupon"]["cartesian_grid"]
        lines += [
            "",
            "## Lattice coupon",
            "",
            f"- Gyroid compliance {g['compliance']:.4g} at volume fraction {g['volume_fraction']:.3f}.",
            f"- Cartesian grid compliance {c['compliance']:.4g} at volume fraction {c['volume_fraction']:.3f}.",
        ]
    lines += ["", "All values are nondimensional (E0 = 1) unless a mesh report says millimeters.", ""]
    return "\n".join(lines) + "\n"


def _write_numbers_tex(path: Path, summary: dict) -> None:
    def num(value: float, digits: int = 2) -> str:
        return f"{value:.{digits}f}"

    benches = summary.get("benchmarks", {})
    sens = benches.get("sensitivity", {})
    dens = benches.get("density", {})
    lines = [
        "% Auto-generated by fff portfolio. Simulation numbers only.",
        f"\\newcommand{{\\MBBSens}}{{{num(sens.get('compliance_printed', float('nan')))}}}",
        f"\\newcommand{{\\MBBDens}}{{{num(dens.get('compliance_printed', float('nan')))}}}",
        f"\\newcommand{{\\MBBSensPublished}}{{216.81}}",
        f"\\newcommand{{\\MBBDensPublished}}{{233.71}}",
    ]
    for key, macro in (
        ("chair_profile", "ChairFrame"),
        ("chair_bone", "ChairBone"),
        ("lamp_stand", "LampStand"),
        ("bridge", "Bridge"),
    ):
        row = summary.get("designs", {}).get(key)
        if not row:
            continue
        lines.append(f"\\newcommand{{\\{macro}Opt}}{{{row['analysis']['binary']['compliance']:.4g}}}")
        lines.append(f"\\newcommand{{\\{macro}Base}}{{{row['baseline']['compliance']:.4g}}}")
        lines.append(f"\\newcommand{{\\{macro}Ratio}}{{{row['stiffness_ratio_baseline_over_optimized_binary']:.3f}}}")
    path.write_text("\n".join(lines) + "\n")
